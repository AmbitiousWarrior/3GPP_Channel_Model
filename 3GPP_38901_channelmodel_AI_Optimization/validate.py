"""固定 UMi 链路的内部一致性检查。直接运行，无需联网或外部数据。

独立 drop 统计不等同于第 7.8 节的多小区校准。这里比较 Step 4 分布参数、
Step 11 的平均功率以及输出 CIR 的 RMS 时延扩展，避免拿一条随机射线当真值。
"""
import argparse
import math
import numpy as np
from ChannelModel import Initialize_channel, Sample_channel


def RMS_delay_spread(τ, power):
    """τ 单位为 s，功率需为非负线性值。先按时延合并同一抽头的复数贡献。"""
    τ = np.asarray(τ, dtype=float)
    power = np.asarray(power, dtype=float)
    if τ.shape != power.shape or τ.ndim != 1 or not np.isfinite([τ, power]).all():
        raise ValueError("时延与功率应是同长度的有限实数向量")
    if np.any(power < 0) or power.sum() <= 0:
        raise ValueError("功率应非负且总和大于零")
    weight = power/power.sum()
    mean = weight @ τ
    return math.sqrt(weight @ (τ-mean)**2)


def Check_statistics(count=1000, seed=2026):
    """独立随机流。返回实测统计量和解析目标，区分两个含义不同的 DS。"""
    if count < 2:
        raise ValueError("至少需要两次独立抽样")
    streams = np.random.SeedSequence(seed).spawn(2)
    L = math.log10(1 + 5.9)
    results = {}
    for condition, source in zip(("LOS", "NLOS"), streams):
        samples = []
        for child in source.spawn(count):
            state = Initialize_channel(propagation_condition=condition, seed=child)
            result = Sample_channel(state)
            power = np.abs(result["H_fast"][:, 0, 0])**2
            rms_ns = RMS_delay_spread(result["τ"], power)*1e9
            samples.append([result["SF"], state["lsp"]["lg_DS"], power.sum(), rms_ns])
        sf, lg_DS, energy, ds_ns = np.array(samples).T
        # 固定 5.9 GHz 基准值，独立于被测模块计算。
        if condition == "LOS":
            targets = [0., 4., -7.14-.24*L, .38, -.4, 1.]
        else:
            targets = [0., 7.82, -6.83-.24*L, .28+.16*L, -.7, 1.]
        observed = [sf.mean(), sf.std(ddof=1), lg_DS.mean(), lg_DS.std(ddof=1),
                    np.corrcoef(sf, lg_DS)[0, 1], energy.mean()]
        results[condition] = (np.array(observed), np.array(targets),
                              np.percentile(ds_ns, [5, 50, 95]))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=2026)
    args = parser.parse_args()
    names = ["SF 均值 dB", "SF 标准差 dB", "lg_DS 均值", "lg_DS 标准差", "SF 与 lg_DS 相关", "平均快衰落功率"]
    for mode, (values, targets, q) in Check_statistics(args.count, args.seed).items():
        print(mode, "独立样本数", args.count)
        for name, val, target in zip(names, values, targets):
            print(f"  {name}    抽样 {val:.5f}    理论参考 {target:.5f}")
        print("  输出 RMS DS（ns）的 5%、50%、95% 分位数", q.round(3))
