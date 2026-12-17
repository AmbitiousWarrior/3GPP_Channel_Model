"""TR 38.901 第 7.5 节 Step 5～12。角度为度，时延为秒，阵元坐标为米。

源自原工程 Fast_fading_model_with_addtional_modeling_components.py。
保留 τ_n、P_n、a_m 等命名。用 [簇, 射线] 两维代替原先 i*M+j 的扁平索引。
"""
import math
import numpy as np

# 表 7.5-2～4。第 3、4 条射线为 ±0.1413，原表录为 ±0.01413。
C_φ_NLOS_A = {10: 1.090, 11: 1.123, 12: 1.146, 15: 1.211, 19: 1.273, 20: 1.289}
C_θ_NLOS_Z = {10: .957, 11: 1.031, 12: 1.104, 15: 1.1088, 19: 1.184, 20: 1.178}
a_m = np.array([.0447, -.0447, .1413, -.1413, .2492, -.2492, .3715, -.3715,
                .5129, -.5129, .6797, -.6797, .8844, -.8844, 1.1481, -1.1481,
                1.5195, -1.5195, 2.1551, -2.1551])

# 表 7.5-5，转换为 Python 从 0 开始的下标。两强簇分别使用相同分组。
SUB_CLUSTERS = [(np.array([0,1,2,3,4,5,6,7,18,19]), 0.0),
                (np.array([8,9,10,11,16,17]), 1.28),
                (np.array([12,13,14,15]), 2.56)]


def τ_n(lsp, rng):
    """Step 5。返回未缩放时延（只用于簇功率）和实际簇时延。"""
    X_n = rng.uniform(size=lsp["N"])
    X_n = np.maximum(X_n, np.finfo(float).tiny)
    delays = -lsp["r_τ"] * lsp["DS"] * np.log(X_n)
    delays = np.sort(delays - delays.min())
    C_τ = 1.0
    K = lsp["K"]
    if K is not None:
        C_τ = .7705 - .0433*K + .0002*K**2 + .000017*K**3
        if C_τ <= 0:
            raise ValueError("K 超出时延缩放多项式的可用范围")
    return delays, delays/C_τ


def P_n(lsp, τ_n_raw, rng):
    """Step 6。式 (7.5-6) 给散射功率，式 (7.5-8) 的含直射功率仅用于角度等。"""
    r_τ = lsp["r_τ"]
    Z_n = rng.normal(0.0, lsp["ζ"], lsp["N"])  # NumPy 的 scale 是标准差
    P_n_2 = np.exp(-τ_n_raw*(r_τ-1)/(r_τ*lsp["DS"])) * 10**(-Z_n/10)
    diffuse = P_n_2 / P_n_2.sum()
    K_R = lsp["K_R"]
    for_angles = diffuse / (K_R+1)
    for_angles[0] += K_R / (K_R+1)
    keep = for_angles >= for_angles.max() * 10**(-25/10)
    # 按步骤 6 剔除弱簇，不额外放大剩余路径。保留原簇号以便复核。
    return diffuse[keep], for_angles[keep], np.flatnonzero(keep)


def Generate_angles(lsp, powers, LOS_angles, rng):
    """Step 7。四个方向共用相同生成流程，方位角与天顶角采用不同的角度分布。"""
    C_φ = C_φ_NLOS_A[lsp["N"]]
    C_θ = C_θ_NLOS_Z[lsp["N"]]
    K = lsp["K"]
    if K is not None:
        C_φ *= 1.1035 - .028*K - .002*K**2 + .0001*K**3
        C_θ *= 1.3086 + .0339*K - .0077*K**2 + .0002*K**3
    ratio = -np.log(powers / powers.max())
    angles = {}
    for name, spread, center in zip(("AOD","AOA","ZOD","ZOA"),
                                    ("ASD","ASA","ZSD","ZSA"), LOS_angles):
        AS = lsp[spread]
        if name in ("AOD", "AOA"):
            angle = 2*(AS/1.4)*np.sqrt(ratio) / C_φ
        else:
            angle = AS*ratio / C_θ
        X_n = rng.choice([-1, 1], size=len(powers))
        Y_n = rng.normal(0, AS/7, len(powers))
        offset = X_n*angle + Y_n
        if K is not None:
            offset = offset - offset[0]  # LOS 首簇中心应对准直射方向
        if name == "ZOD":
            offset += lsp["μ_offset_ZOD"]
            scale = 3/8 * 10**lsp["μ_lg_ZSD"]
        else:
            scale = lsp["c_" + spread]
        angles[name] = center + offset[:, None] + scale*a_m
    return Wrap_angles(angles)


def Wrap_angles(angles):
    result = {}
    for name, angle in angles.items():
        x = angle % 360
        if name in ("ZOD", "ZOA"):
            x = np.minimum(x, 360-x)
        result[name] = x
    return result


def Coupling_of_rays(angles, powers, rng):
    """Step 8。以 AOD 为锚。另三列各作独立置换，等价于三次随机一一配对。

    在这里同时记录 Step 11 的子簇成员，确保每条射线只累加一次。
    """
    strongest = np.argsort(-powers, kind="stable")[:2]
    paired = {name: x.copy() for name, x in angles.items()}
    groups = []
    for n in range(len(powers)):
        parts = SUB_CLUSTERS if n in strongest else [(np.arange(20), 0.0)]
        for rays, offset in parts:
            groups.append((n, rays.copy(), offset))
            for name in ("AOA", "ZOD", "ZOA"):
                paired[name][n, rays] = angles[name][n, rng.permutation(rays)]
    return paired, groups


def XPR_n_m(lsp, N, rng):
    """Step 9。每条射线独立生成线性功率比。"""
    X = rng.normal(lsp["μ_XPR"], lsp["sigma_XPR"], (N, lsp["M"]))
    return 10**(X/10)


def Initial_random_phases_n_m(N, M, rng):
    """Step 10。最后两个维度分别为接收、发射极化，顺序为 θ、φ。"""
    return rng.uniform(-np.pi, np.pi, (N, M, 2, 2))


def Direction(φ, θ):
    """从角度获得三维单位向量，返回形状 (...,3)。"""
    φ = np.radians(φ)
    θ = np.radians(θ)
    return np.stack((np.sin(θ)*np.cos(φ), np.sin(θ)*np.sin(φ), np.cos(θ)), axis=-1)


def Antenna(position=None, slant=0.0):
    """各向同性阵元。坐标相对阵列中心，极化倾角可以逐阵元给出。"""
    if position is None:
        position = [[0, 0, 0]]
    d = np.atleast_2d(np.asarray(position, dtype=float))
    if d.ndim != 2 or d.shape[1] != 3 or len(d) == 0 or not np.isfinite(d).all():
        raise ValueError("阵元位置应为非空的 (阵元数, 3) 米制坐标")
    tilt = np.radians(np.broadcast_to(slant, (len(d),)))
    if not np.isfinite(tilt).all():
        raise ValueError("极化倾角必须是有限实数")
    F = np.column_stack([np.cos(tilt), np.sin(tilt)])
    return d.copy(), F


def Generate_channel_coefficients(state, angles, delays, phase, LOS_angles, d_3D):
    """Step 11。输出 (相对时延, H_fast)，H_fast 的维度为 [抽头, 接收阵元, 发射阵元]。

    phase 记录从初始化到采样时刻的散射多普勒相位，单位 rad。
    LOS 用当前真实距离求载波相位，避免重复叠加多普勒。
    """
    lsp = state["lsp"]
    d_rx_u, F_rx = state["rx"]
    d_tx_s, F_tx = state["tx"]
    k = 2*math.pi / state["Lambda_0"]
    r_rx = Direction(angles["AOA"], angles["ZOA"])
    r_tx = Direction(angles["AOD"], angles["ZOD"])
    # [簇, 射线, 阵元]，广播后得到每个阵元对的空间相位。
    rx_phase = k * (r_rx @ d_rx_u.T)
    tx_phase = k * (r_tx @ d_tx_s.T)
    total_phase = rx_phase[..., :, None] + tx_phase[..., None, :] + phase[..., None, None]

    # 双极化矩阵的两个交叉分量使用 1/sqrt(XPR) 振幅系数。
    polar = np.exp(1j * state["Fei"])
    cross = 1 / np.sqrt(state["XPR"])
    polar[:, :, 0, 1] *= cross
    polar[:, :, 1, 0] *= cross
    field = F_rx @ polar @ F_tx.T
    amplitude = np.sqrt(state["P_n"] / (lsp["M"] * (1 + lsp["K_R"])))
    ray_H = amplitude[:, None, None, None] * field * np.exp(1j*total_phase)

    taps, H = [], []
    for n, rays, multiplier in state["groups"]:
        taps.append(delays[n] + multiplier*lsp["c_DS"])
        H.append(ray_H[n, rays].sum(axis=0))
    if lsp["K"] is not None:
        AOD, AOA, ZOD, ZOA = LOS_angles
        field_LOS = F_rx @ np.diag([1., -1.]) @ F_tx.T
        path_rx = d_rx_u @ Direction(AOA, ZOA)
        path_tx = d_tx_s @ Direction(AOD, ZOD)
        distance = d_3D - path_rx[:, None] - path_tx[None, :]
        H_direct = field_LOS * np.exp(-1j*k*distance)
        # 第一个保留簇含直射，groups 按簇号和子簇号顺序创建。
        H[0] += math.sqrt(lsp["K_R"]/(1 + lsp["K_R"])) * H_direct
    order = np.argsort(taps, kind="stable")
    return np.asarray(taps)[order], np.asarray(H)[order]


def Apply_pathloss_and_shadowing(H_fast, PL, SF):
    """Step 12。正 SF 增大接收功率。幅度用 20，功率用 10，时延不参与缩放。"""
    return H_fast * 10**((-PL + SF)/20)


def Frequency_response(result, delta_f):
    """基带频偏样本（Hz）到 [频点, 接收阵元, 发射阵元]，相对首径计时。"""
    f = np.atleast_1d(np.asarray(delta_f, dtype=float))
    if f.ndim != 1 or not f.size or not np.isfinite(f).all():
        raise ValueError("需要一维、非空的基带频偏序列")
    steering = np.exp(-2j*np.pi*f[:, None]*result["τ"])
    return np.tensordot(steering, result["H_u_s"], axes=(1, 0))
