"""Step 1～3。由原 LOS_probability、Numerical_antenna_model 和 Pathloss 目录整理。

约定 point1 为固定 BS，point2 为 UT，坐标与距离使用 m，f_c 使用 GHz。
仅返回中值损耗，阴影衰落由 Step 4 生成，在 Step 12 计入一次。
"""
import math
import numpy as np

c = 3.0e8
BS_HEIGHT = {"UMi_Street_canyon": 10, "UMa": 25, "RMa": 35, "InH_Office": 3}


def Geometry(point1, point2):
    """保留原角度次序。方位角从 +x 朝 +y，天顶角从 +z 量起，均为度。"""
    point1 = np.asarray(point1, dtype=float)
    point2 = np.asarray(point2, dtype=float)
    if point1.shape != (3,) or point2.shape != (3,) or not np.isfinite([point1, point2]).all():
        raise ValueError("收发端都应提供有限的三维坐标")
    dx, dy, dz = point2 - point1
    d_2D = math.hypot(dx, dy)
    d_3D = math.hypot(d_2D, dz)
    if d_3D == 0:
        raise ValueError("收发端不能重合")
    AOD = math.degrees(math.atan2(dy, dx)) % 360
    AOA = (AOD + 180) % 360
    ZOD = math.degrees(math.atan2(d_2D, dz))
    ZOA = 180 - ZOD
    return d_2D, d_3D, (AOD, AOA, ZOD, ZOA)


def Pr_LOS_RMa(d_2D_out):
    if d_2D_out <= 10:
        return 1.0
    return math.exp(-(d_2D_out - 10) / 1000)


def Pr_LOS_UMi(d_2D_out):
    # 两个区间必须互斥，避免 10～18 m 段被第二个 if 覆盖。
    if d_2D_out <= 18:
        return 1.0
    return 18/d_2D_out + math.exp(-d_2D_out/36) * (1 - 18/d_2D_out)


def Pr_LOS_UMa(d_2D_out, h_UT=1.5):
    if d_2D_out <= 18:
        return 1.0
    C_h_UT = (max(h_UT - 13, 0) / 10)**1.5
    p = 18/d_2D_out + math.exp(-d_2D_out/63) * (1 - 18/d_2D_out)
    return min(1.0, p * (1 + 1.25*C_h_UT*(d_2D_out/100)**3 * math.exp(-d_2D_out/150)))


def Pr_LOS_Indoor_Mixed_office(d_2D_in):
    if d_2D_in <= 1.2:
        return 1.0
    if d_2D_in < 6.5:
        return math.exp(-(d_2D_in - 1.2)/4.7)
    return 0.32 * math.exp(-(d_2D_in - 6.5)/32.6)


def Pr_LOS_Indoor_Open_office(d_2D_in):
    if d_2D_in <= 5:
        return 1.0
    if d_2D_in < 49:
        return math.exp(-(d_2D_in - 5)/70.8)
    return 0.54 * math.exp(-(d_2D_in - 49)/211.7)


def LOS_probability(scenario, d_2D, h_UT=1.5):
    if not math.isfinite(d_2D) or d_2D < 0:
        raise ValueError("水平距离无效")
    if scenario == "UMi_Street_canyon":
        return Pr_LOS_UMi(d_2D)
    if scenario == "UMa":
        return Pr_LOS_UMa(d_2D, h_UT)
    if scenario == "RMa":
        return Pr_LOS_RMa(d_2D)
    if scenario == "InH_Office":
        return Pr_LOS_Indoor_Mixed_office(d_2D)
    raise ValueError("未知场景 " + str(scenario))


def Propagation_condition(scenario, d_2D_out, rng, h_UT=1.5):
    """独立 drop 初始化时调用。连续轨迹中不要每个时刻都重新抽签。"""
    Pr_LOS = LOS_probability(scenario, d_2D_out, h_UT)
    return "LOS" if rng.random() < Pr_LOS else "NLOS"


def Effective_height(scenario, d_2D, h_UT, rng):
    """表 7.4.1-1 注 1。高楼层 UMa 只在初始化时抽取环境高度。"""
    if scenario == "UMa" and not 1.5 <= h_UT <= 22.5:
        raise ValueError("UMa 的终端高度应在 1.5～22.5 m")
    if scenario != "UMa" or d_2D <= 18 or h_UT <= 13:
        return 1.0
    g_d2D = 1.25 * (d_2D/100)**3 * math.exp(-d_2D/150)
    probability = 1 / (1 + ((h_UT - 13)/10)**1.5 * g_d2D)
    levels = np.arange(12, h_UT - 1.5 + 1e-9, 3)
    if len(levels) == 0 or rng.random() < probability:
        return 1.0
    return float(rng.choice(levels))


def Pass_Loss_UMi_LOS_and_NLOS(d_2D, f_c, h_BS=10, h_UT=1.5):
    d_3D = math.hypot(d_2D, h_BS - h_UT)
    d_BP_2 = 4 * (h_BS - 1) * (h_UT - 1) * f_c * 1e9 / c
    PL_1 = 32.4 + 21*math.log10(d_3D) + 20*math.log10(f_c)
    PL_2 = (32.4 + 40*math.log10(d_3D) + 20*math.log10(f_c)
            - 9.5*math.log10(d_BP_2**2 + (h_BS-h_UT)**2))
    PL_UMi_LOS = PL_1 if d_2D <= d_BP_2 else PL_2
    PL_UMi_NLOS_2 = 22.4 + 35.3*math.log10(d_3D) + 21.3*math.log10(f_c) - 0.3*(h_UT-1.5)
    return PL_UMi_LOS, max(PL_UMi_LOS, PL_UMi_NLOS_2)


def Pass_Loss_UMa_LOS_and_NLOS(d_2D, f_c, h_BS=25, h_UT=1.5, h_E=1):
    d_3D = math.hypot(d_2D, h_BS - h_UT)
    d_BP_2 = 4 * (h_BS - h_E) * (h_UT - h_E) * f_c * 1e9 / c
    PL_1 = 28 + 22*math.log10(d_3D) + 20*math.log10(f_c)
    PL_2 = (28 + 40*math.log10(d_3D) + 20*math.log10(f_c)
            - 9*math.log10(d_BP_2**2 + (h_BS-h_UT)**2))
    PL_UMa_LOS = PL_1 if d_2D <= d_BP_2 else PL_2
    PL_UMa_NLOS_2 = 13.54 + 39.08*math.log10(d_3D) + 20*math.log10(f_c) - 0.6*(h_UT-1.5)
    return PL_UMa_LOS, max(PL_UMa_LOS, PL_UMa_NLOS_2)


def Pass_Loss_RMa_LOS_and_NLOS(d_2D, f_c, h_BS=35, h_UT=1.5, h=5, W=20):
    d_BP = 2 * math.pi * h_BS * h_UT * f_c * 1e9 / c
    d_3D = math.hypot(d_2D, h_BS-h_UT)
    # 过断点后在 d_BP 处求第一段的值，不要继续把 d_3D 代入第一段。
    d = d_3D if d_2D <= d_BP else d_BP
    PL_1 = (20*math.log10(40*math.pi*d*f_c/3) + min(0.03*h**1.72, 10)*math.log10(d)
            - min(0.044*h**1.72, 14.77) + 0.002*math.log10(h)*d)
    PL_RMa_LOS = PL_1 if d_2D <= d_BP else PL_1 + 40*math.log10(d_3D/d_BP)
    PL_RMa_NLOS_2 = (161.04 - 7.1*math.log10(W) + 7.5*math.log10(h)
                     - (24.37-3.7*(h/h_BS)**2)*math.log10(h_BS)
                     + (43.42-3.1*math.log10(h_BS))*(math.log10(d_3D)-3)
                     + 20*math.log10(f_c) - (3.2*math.log10(11.75*h_UT)**2-4.97))
    return PL_RMa_LOS, max(PL_RMa_LOS, PL_RMa_NLOS_2)


def Pass_Loss_InH_LOS_and_NLOS(d_2D, f_c, h_BS=3, h_UT=1.5):
    d_3D = math.hypot(d_2D, h_BS-h_UT)
    PL_InH_LOS = 32.4 + 17.3*math.log10(d_3D) + 20*math.log10(f_c)
    PL_InH_NLOS_2 = 17.30 + 38.3*math.log10(d_3D) + 24.9*math.log10(f_c)
    return PL_InH_LOS, max(PL_InH_LOS, PL_InH_NLOS_2)


def Calculate_pathloss(scenario, d_2D, f_c, h_BS=None, h_UT=1.5, h=5, W=20, h_E=1):
    """返回 (PL_LOS, PL_NLOS)，取两种传播状态的共同距离范围。"""
    if scenario not in BS_HEIGHT:
        raise ValueError("不支持的场景")
    if h_BS is None:
        h_BS = BS_HEIGHT[scenario]
    if not np.isfinite([h_BS, h_UT, h_E, d_2D, h, W]).all() or min(h_BS, h_UT, h, W) <= 0:
        raise ValueError("请检查高度、街道宽度和距离")
    if not 0.5 <= f_c <= (7 if scenario == "RMa" else 100):
        raise ValueError("f_c 单位为 GHz，RMa 支持 0.5～7，其余支持 0.5～100")
    if scenario == "InH_Office":
        if d_2D < 0 or not 1 <= math.hypot(d_2D, h_BS-h_UT) <= 150:
            raise ValueError("InH 需要 1～150 m 三维距离")
        return Pass_Loss_InH_LOS_and_NLOS(d_2D, f_c, h_BS, h_UT)
    if not 10 <= d_2D <= 5000:
        raise ValueError("室外模型需要 10～5000 m 水平距离")
    if scenario == "RMa":
        return Pass_Loss_RMa_LOS_and_NLOS(d_2D, f_c, h_BS, h_UT, h, W)
    if not 1.5 <= h_UT <= 22.5 or min(h_BS, h_UT) <= h_E:
        raise ValueError("请检查城市场景的终端高度与有效环境高度")
    if scenario == "UMa":
        return Pass_Loss_UMa_LOS_and_NLOS(d_2D, f_c, h_BS, h_UT, h_E)
    return Pass_Loss_UMi_LOS_and_NLOS(d_2D, f_c, h_BS, h_UT)
