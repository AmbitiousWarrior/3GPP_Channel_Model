"""静态与移动链路的统一入口。直接运行可打印一条 5.9 GHz 链路的抽头。

每条链路初始化一次，随后用仿真时刻或外部车辆坐标查询。时间单位为 s。
移动部分采用固定 BS、局部虚拟散射源近似，详见 README 中的适用范围。
"""
import math
import numpy as np
from Pathloss import (BS_HEIGHT, c, Geometry, Propagation_condition,
                      Calculate_pathloss, Effective_height, LOS_probability)
from Large_scale_parameters import Generate_large_scale_parameters
from Fast_fading_model import (τ_n, P_n, Generate_angles, Coupling_of_rays, XPR_n_m,
                               Initial_random_phases_n_m, Antenna, Direction,
                               Generate_channel_coefficients, Apply_pathloss_and_shadowing)


def Simulation_Parameter_Setting():
    """沿用原来的街道峡谷、50√2 m 和 5.9 GHz。高度与 UMi 参数表保持一致。"""
    return "UMi_Street_canyon", 50*math.sqrt(2), 5.9


def Initialize_channel(scenario="UMi_Street_canyon", point1=None, point2=(50, 50, 1.5),
                       f_c=5.9, propagation_condition=None, seed=None,
                       UT_velocity=(0, 0, 0), tx=None, rx=None):
    """创建一次随机实现。point1、point2 为 (x,y,离地高度)，UT_velocity 单位 m/s。

    propagation_condition 可以强制为 LOS 或 NLOS，None 表示按初始距离抽取。
    tx、rx 由 Antenna() 生成，缺省是单个垂直极化阵元。
    """
    if scenario not in BS_HEIGHT:
        raise ValueError("支持 UMi_Street_canyon、UMa、RMa、InH_Office")
    if point1 is None:
        point1 = (0, 0, BS_HEIGHT[scenario])
    if propagation_condition not in (None, "LOS", "NLOS"):
        raise ValueError("传播条件只接受 LOS、NLOS 或 None")
    rng = np.random.default_rng(seed)

    # Step 1～3。几何和损耗共用同一对坐标，不再将斜距当作水平距离。
    point1 = np.array(point1, dtype=float)
    point2 = np.array(point2, dtype=float)
    v = np.array(UT_velocity, dtype=float)
    if v.shape != (3,) or not np.isfinite(v).all():
        raise ValueError("UT_velocity 需要三个有限速度分量")
    d_2D, d_3D, LOS_angles = Geometry(point1, point2)
    h_BS, h_UT = point1[2], point2[2]
    if propagation_condition is None:
        propagation_condition = Propagation_condition(scenario, d_2D, rng, h_UT)
    h_E = Effective_height(scenario, d_2D, h_UT, rng)
    PL_LOS, PL_NLOS = Calculate_pathloss(scenario, d_2D, f_c, h_BS, h_UT, h_E=h_E)

    # Step 4～6。N 是剔除弱簇前的数目，N_active 是实际参与计算的数目。
    lsp = Generate_large_scale_parameters(scenario, propagation_condition, d_2D,
                                          f_c, h_BS, h_UT, rng)
    raw, scaled = τ_n(lsp, rng)
    P_n_, angle_power, keep = P_n(lsp, raw, rng)
    delays = scaled[keep]
    N_active = len(keep)

    # Step 7～10。保存原始角度，便于逐簇检查随机配对是否保持角度集合。
    angles = Generate_angles(lsp, angle_power, LOS_angles, rng)
    paired, groups = Coupling_of_rays(angles, angle_power, rng)
    XPR = XPR_n_m(lsp, N_active, rng)
    Fei = Initial_random_phases_n_m(N_active, lsp["M"], rng)

    # 以初始到达方向和总传播长度构造虚拟源。接收端移动改变距离和到达角。
    # 这是局部平滑近似，不能据此推断建筑物的真实反射点。
    length = d_3D + delays*c
    virtual = Direction(paired["AOA"], paired["ZOA"]) * length[:, None, None]

    # 用二维随机傅里叶分量近似 exp(-距离/d_SF) 的阴影相关函数。
    # 谱频率服从二维 Cauchy 分布，保存随机数保证相同坐标对应相同阴影。
    count = 128
    omega = rng.normal(size=(count, 2)) / np.maximum(abs(rng.normal(size=(count, 1))), 1e-12)
    omega /= lsp["d_SF"]
    a, b = rng.normal(size=(2, count))
    # 约束原点的场值等于 Step 4 的 SF，保留初始化时与其它参数的相关关系。
    a = a - a.mean() + lsp["SF"]/(lsp["σ_SF"]*math.sqrt(count))

    return dict(scenario=scenario, point1=point1, point2=point2, UT_velocity=v,
                f_c=f_c, Lambda_0=c/(f_c*1e9), h_E=h_E, d_3D=d_3D,
                PL_LOS=PL_LOS, PL_NLOS=PL_NLOS, propagation_condition=propagation_condition,
                lsp=lsp, τ_n_raw=raw, τ_n=delays, P_n=P_n_, P_angles=angle_power,
                cluster_index=keep, N_active=N_active, angles_raw=angles, angles=paired,
                groups=groups, XPR=XPR, Fei=Fei, virtual=virtual, shadow=(omega,a,b),
                tx=Antenna() if tx is None else tx, rx=Antenna() if rx is None else rx)


def Spatial_consistency(state, position, d_3D):
    """由位移直接算累计相位，结果与查询次数和顺序无关。原位不引入舍入噪声。"""
    Δr = position - state["point2"]
    lsp = state["lsp"]
    if np.all(Δr == 0):
        shape = state["P_n"].size, lsp["M"]
        return state["angles"], state["τ_n"], np.zeros(shape), lsp["SF"]

    relative = state["virtual"] - Δr
    length = np.linalg.norm(relative, axis=2)
    if np.any(length < 1e-8):
        raise ValueError("终端经过虚拟源，请为下一路段重新初始化")
    # 每条射线的相位变化 = -2π × 路径长度变化 / 波长，相当于对多普勒积分。
    length0 = state["d_3D"] + c*state["τ_n"]
    Δlength = length - length0[:, None]
    phase = -2*np.pi*Δlength/state["Lambda_0"]
    angles = state["angles"].copy()
    angles["AOA"] = np.degrees(np.arctan2(relative[..., 1], relative[..., 0])) % 360
    angles["ZOA"] = np.degrees(np.arccos(np.clip(relative[..., 2]/length, -1, 1)))

    # 保持簇内延迟偏移固定。LOS 以直达径为零时延，NLOS 以当前最早簇为零。
    delays = state["τ_n"] + Δlength.mean(axis=1)/c
    if state["propagation_condition"] == "LOS":
        delays = np.maximum(0, delays - (d_3D-state["d_3D"])/c)
        delays[0] = 0
    else:
        delays -= delays.min()

    omega, a, b = state["shadow"]
    x = omega @ Δr[:2]
    SF = lsp["σ_SF"] * (a @ np.cos(x) + b @ np.sin(x))/math.sqrt(len(a))
    return angles, delays, phase, SF


def Sample_channel(state, t=0.0, point2=None):
    """Step 11～12。外部坐标优先，否则按初始位置 + 速度 × t 计算。

    一个 state 代表同一局部传播状态。路口遮挡转换由外部显式重建 state。
    返回 τ（相对时延，s）与 H_u_s（全信道复增益）及诊断量。
    """
    if not np.isfinite(t) or t < 0:
        raise ValueError("仿真时间应为非负秒数")
    if point2 is None:
        point2 = state["point2"] + state["UT_velocity"] * t
    point2 = np.asarray(point2, dtype=float)
    point1 = state["point1"]
    d_2D, d_3D, LOS_angles = Geometry(point1, point2)
    PL_LOS, PL_NLOS = Calculate_pathloss(state["scenario"], d_2D, state["f_c"],
                                         point1[2], point2[2], h_E=state["h_E"])
    condition = state["propagation_condition"]
    PL = PL_LOS if condition == "LOS" else PL_NLOS
    angles, delays, phase, SF = Spatial_consistency(state, point2, d_3D)
    τ, H_fast = Generate_channel_coefficients(state, angles, delays, phase, LOS_angles, d_3D)
    H_u_s = Apply_pathloss_and_shadowing(H_fast, PL, SF)
    return dict(t=t, point2=point2.copy(), d_2D=d_2D, d_3D=d_3D, propagation_condition=condition,
                Pr_LOS=LOS_probability(state["scenario"], d_2D, point2[2]), PL=PL, SF=SF,
                τ=τ, H_fast=H_fast, H_u_s=H_u_s, propagation_time=d_3D/c)


if __name__ == "__main__":
    state = Initialize_channel(seed=2026, UT_velocity=(3, 0, 0))
    result = Sample_channel(state)
    print(result["propagation_condition"], "PL (dB)", result["PL"], "SF (dB)", result["SF"])
    print("相对时延 (ns)      H_u_s [接收阵元0, 发射阵元0]")
    for delay, H in zip(result["τ"], result["H_u_s"]):
        print(f"{delay*1e9:12.3f}      {H[0,0]:.6e}")
