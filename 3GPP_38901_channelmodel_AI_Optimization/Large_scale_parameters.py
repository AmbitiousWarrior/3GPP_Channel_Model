"""Step 4。TR 38.901 V17.0.0 表 7.5-6～10。以字典返回当前传播条件的数据。

沿用原 lsp 键名。K、SF 是 dB，lg_DS 是以秒为单位的常用对数，
lg_ASD 等以度为基准。附带的 DS、ASD 等为后续计算可直接使用的线性值。
"""
import math
import numpy as np
from Pathloss import c

# 各行按 [SF, K, DS, ASD, ASA, ZSD, ZSA] 顺序写出相关矩阵的严格下三角。
# NLOS 的 K 行和列作为独立占位符，输出时去掉 K。避免同一套抽样代码出现两种索引。
CORRELATIONS = {
    "UMi_Street_canyon": {
        "LOS": [[.5], [-.4,-.7], [-.5,-.2,.5], [-.4,-.3,.8,.4],
                [0,0,0,.5,0], [0,0,.2,.3,0,0]],
        "NLOS": [[0], [-.7,0], [0,0,0], [-.4,0,.4,0],
                 [0,0,-.5,.5,0], [0,0,0,.5,.2,0]],
    },
    "UMa": {
        "LOS": [[0], [-.4,-.4], [-.5,0,.4], [-.5,-.2,.8,0],
                [0,0,-.2,.5,-.3], [-.8,0,0,0,.4,0]],
        "NLOS": [[0], [-.4,0], [-.6,0,.4], [0,0,.6,.4],
                 [0,0,-.5,.5,0], [-.4,0,0,-.1,0,0]],
    },
    "RMa": {
        "LOS": [[0], [-.5,0], [0,0,0], [0,0,0,0],
                [.01,0,-.05,.73,-.2], [-.17,-.02,.27,-.14,.24,-.07]],
        "NLOS": [[0], [-.5,0], [.6,0,-.4], [0,0,0,0],
                 [-.04,0,-.10,.42,-.18], [-.25,0,-.40,-.27,.26,-.27]],
    },
    "InH_Office": {
        "LOS": [[.5], [-.8,-.5], [-.4,0,.6], [-.5,0,.8,.4],
                [.2,0,.1,.5,0], [.3,.1,.2,0,.5,0]],
        "NLOS": [[0], [-.5,0], [0,0,.4], [-.4,0,0,0],
                 [0,0,-.27,.35,-.08], [0,0,-.06,.23,.43,.42]],
    },
}


def Correlation_matrix(scenario, propagation_condition):
    C = np.eye(7)
    for i, row in enumerate(CORRELATIONS[scenario][propagation_condition], start=1):
        C[i, :i] = row
        C[:i, i] = row
    return C


def Generate_large_scale_parameters(scenario, propagation_condition, d_2D, f_c, h_BS, h_UT, rng):
    """d_2D 输入 m。下列 (均值, 标准差) 均在各自的对数域中定义。"""
    LOS = propagation_condition == "LOS"
    d_km = d_2D / 1000
    μ_offset_ZOD = 0.0
    c_DS = 3.91  # 表中为 N/A 时采用式 (7.5-26) 下的默认值，单位 ns
    ζ = 3
    if scenario == "UMi_Street_canyon":
        L = math.log10(1 + max(f_c, 2))
        K = (9, 5)
        if LOS:
            DS = (-.24*L-7.14, .38)
            ASD = (-.05*L+1.21, .41)
            ASA = (-.08*L+1.73, .014*L+.28)
            ZSD = (max(-.21, -14.8*d_km+.01*abs(h_UT-h_BS)+.83), .35)
            ZSA = (-.1*L+.73, -.04*L+.34)
            N, r_τ, XPR, σ_SF, d_SF = 12, 3, (9, 3), 4, 10
            c_DS, c_ASD, c_ASA, c_ZSA = 5, 3, 17, 7
        else:
            DS = (-.24*L-6.83, .16*L+.28)
            ASD = (-.23*L+1.53, .11*L+.33)
            ASA = (-.08*L+1.81, .05*L+.3)
            ZSD = (max(-.5, -3.1*d_km+.01*max(h_UT-h_BS, 0)+.2), .35)
            ZSA = (-.04*L+.92, -.07*L+.41)
            μ_offset_ZOD = -10**(-1.5*math.log10(max(10, d_2D))+3.3)
            N, r_τ, XPR, σ_SF, d_SF = 19, 2.1, (8, 3), 7.82, 13
            c_DS, c_ASD, c_ASA, c_ZSA = 11, 10, 22, 7
    elif scenario == "UMa":
        L = math.log10(max(f_c, 6))
        c_DS = max(.25, 6.5622-3.4084*L)
        K = (9, 3.5)
        if LOS:
            DS, ASD = (-6.955-.0963*L, .66), (1.06+.1114*L, .28)
            ASA, ZSA = (1.81, .20), (.95, .16)
            ZSD = (max(-.5, -2.1*d_km-.01*(h_UT-1.5)+.75), .40)
            N, r_τ, XPR, σ_SF, d_SF = 12, 2.5, (8, 4), 4, 37
            c_ASD, c_ASA, c_ZSA = 5, 11, 7
        else:
            DS, ASD = (-6.28-.204*L, .39), (1.5-.1144*L, .28)
            ASA, ZSA = (2.08-.27*L, .11), (-.3236*L+1.512, .16)
            ZSD = (max(-.5, -2.1*d_km-.01*(h_UT-1.5)+.9), .49)
            exponent = (.208*L-.782)*math.log10(max(25, d_2D))-.13*L+2.03-.07*(h_UT-1.5)
            μ_offset_ZOD = 7.66*L-5.96-10**exponent
            N, r_τ, XPR, σ_SF, d_SF = 20, 2.3, (7, 3), 6, 50
            c_ASD, c_ASA, c_ZSA = 2, 15, 7
    elif scenario == "RMa":
        K = (7, 4)
        c_ASD, c_ASA, c_ZSA = 2, 3, 3
        if LOS:
            DS, ASD, ASA, ZSA = (-7.49,.55), (.90,.38), (1.52,.24), (.47,.40)
            ZSD = (max(-1, -.17*d_km-.01*(h_UT-1.5)+.22), .34)
            d_BP = 2*math.pi*h_BS*h_UT*f_c*1e9/c
            σ_SF = 4 if d_2D <= d_BP else 6
            N, r_τ, XPR, d_SF = 11, 3.8, (12, 4), 37
        else:
            DS, ASD, ASA, ZSA = (-7.43,.48), (.95,.45), (1.52,.13), (.58,.37)
            ZSD = (max(-1, -.19*d_km-.01*(h_UT-1.5)+.28), .30)
            μ_offset_ZOD = math.degrees(math.atan2(31.5, d_2D)-math.atan2(33.5, d_2D))
            N, r_τ, XPR, σ_SF, d_SF = 10, 1.7, (7, 3), 8, 120
    elif scenario == "InH_Office":
        L = math.log10(1 + f_c)
        K = (7, 4)
        if LOS:
            DS, ASD = (-.01*L-7.692, .18), (1.60, .18)
            ASA, ZSA = (-.19*L+1.781, .12*L+.119), (-.26*L+1.44, -.04*L+.264)
            ZSD = (-1.43*L+2.228, .13*L+.30)
            N, r_τ, XPR, σ_SF, d_SF = 15, 3.6, (11, 4), 3, 10
            c_ASD, c_ASA, c_ZSA, ζ = 5, 8, 9, 6
        else:
            DS, ASD = (-.28*L-7.173, .10*L+.055), (1.62, .25)
            ASA, ZSA = (-.11*L+1.863, .12*L+.059), (-.15*L+1.387, -.09*L+.746)
            ZSD = (1.08, .36)
            N, r_τ, XPR, σ_SF, d_SF = 19, 3, (10, 4), 8.03, 6
            c_ASD, c_ASA, c_ZSA = 5, 11, 9
    else:
        raise ValueError("不支持的场景")

    C = Correlation_matrix(scenario, propagation_condition)
    S = np.linalg.cholesky(C) @ rng.standard_normal(7)
    lsp = {"N": N, "M": 20, "r_τ": r_τ, "ζ": ζ, "μ_offset_ZOD": μ_offset_ZOD,
           "μ_lg_ZSD": ZSD[0], "c_DS": c_DS*1e-9, "c_ASD": c_ASD,
           "c_ASA": c_ASA, "c_ZSA": c_ZSA, "μ_XPR": XPR[0], "sigma_XPR": XPR[1],
           "σ_SF": σ_SF, "d_SF": d_SF, "SF": σ_SF*S[0]}
    lsp["K"] = K[0] + K[1]*S[1] if LOS else None
    lsp["K_R"] = 10**(lsp["K"]/10) if LOS else 0.0
    for i, (key, params) in enumerate(zip(("DS","ASD","ASA","ZSD","ZSA"),
                                          (DS, ASD, ASA, ZSD, ZSA)), start=2):
        μ, σ = params
        value = 10**(μ + σ*S[i])
        if key in ("ASD", "ASA"):
            value = min(value, 104)
        if key in ("ZSD", "ZSA"):
            value = min(value, 52)
        lsp[key] = value
        lsp["lg_" + key] = math.log10(value)
    return lsp
