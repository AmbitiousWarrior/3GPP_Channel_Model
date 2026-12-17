"""从单链路信道计算消息级收发结果。采用单流、等功率子载波、离散 TTI 调度。

兼容原工程的接收灵敏度判决，也可传入实测 SINR-BLER 曲线。
这里不解调波形，不实现标准协议栈，默认值只用于复现算例。
"""
import math
import numpy as np
from ChannelModel import Sample_channel
from Fast_fading_model import Frequency_response


def get_Numerologies(μ):
    """正常 CP 时返回每时隙符号数、每帧和每子帧时隙数、子载波间隔 kHz。"""
    if μ not in (0, 1, 2, 3, 4):
        raise ValueError("μ 取 0～4 的整数")
    N_slot_symbol = 14
    N_frame_μ_slot = 10 * 2**μ
    N_subframe_μ_slot = 2**μ
    delt_f = 2**μ * 15
    return N_slot_symbol, N_frame_μ_slot, N_subframe_μ_slot, delt_f


def PRR_Calculate(Antenna_recv_threshold_value, Antenna_send_power_value,
                  Antenna_send_gain, Antenna_recv_gain, fast_fading_model_vaule):
    """沿用原名称、参数顺序和严格大于号。返回单次成败，整段 PRR 见 Packet_statistics。

    最后一项是已含 PL、SF 的完整功率增益 (dB)，外部天线增益不得重复计入。
    """
    received = (Antenna_send_power_value + Antenna_send_gain
                + Antenna_recv_gain + fast_fading_model_vaule)
    return int(received > Antenna_recv_threshold_value)


def Power_dB(power):
    """对完全相消的零功率保留负无穷。"""
    if power == 0:
        return -math.inf
    return 10 * math.log10(power)


def Link_budget(result, B=20e6, μ=1, Tx_dBm=30, Gt=6, Gr=0, NF=9, I_dBm=None,
                beta=None, rx_index=0, tx_index=0):
    """计算选定阵元对的宽带功率和 SINR。B 为 Hz，I_dBm 为整个占用带宽的干扰功率。

    假定干扰与发射功率平铺在完整 RB 上。可选 beta 是线性域 EESM 参数，
    应由指定接收机和 MCS 标定。未指定则用线性平均 SINR。
    """
    if not np.isfinite([B, Tx_dBm, Gt, Gr, NF]).all() or not 0 < B <= 1e9:
        raise ValueError("请检查带宽与链路预算参数")
    if I_dBm is not None and not np.isfinite(I_dBm):
        raise ValueError("无干扰时请使用 None")
    delt_f = get_Numerologies(μ)[3] * 1000
    N_RB = int(B // (12*delt_f))
    if N_RB < 1:
        raise ValueError("带宽不足一个 RB")
    # 这是简化资源栅格，未扣除制式相关的保护带和导频。
    N_sc = N_RB * 12
    delta_f = (np.arange(N_sc) - (N_sc-1)/2) * delt_f
    H = Frequency_response(result, delta_f)[:, rx_index, tx_index]
    gain = np.abs(H)**2
    gain_dB = Power_dB(gain.mean())
    P_r = Tx_dBm + Gt + Gr + gain_dB
    # 290 K 热噪声谱密度约 -174 dBm/Hz。全部功率相加均使用 mW。
    N_mW = 10**((-174+NF)/10) * N_sc * delt_f
    I_mW = 0 if I_dBm is None else 10**(I_dBm/10)
    SINR = gain * 10**((Tx_dBm+Gt+Gr)/10) / (N_mW+I_mW)
    if beta is None:
        effective = SINR.mean()
    else:
        if not np.isfinite(beta) or beta <= 0:
            raise ValueError("EESM beta 应为线性正数")
        # 先减最小值再取指数，避免高 SINR 时所有指数下溢。
        lowest = SINR.min()
        effective = lowest - beta*np.log(np.exp(-(SINR-lowest)/beta).mean())
    return dict(P_r_dBm=P_r, gain_dB=gain_dB, noise_dBm=Power_dB(N_mW),
                SINR_dB=Power_dB(effective), N_RB=N_RB)


def BLER_Calculate(SINR_dB, curve):
    """curve 为按 SINR（dB）升序排列的两列表，区间外取最近端点。"""
    table = np.asarray(curve, dtype=float)
    if table.ndim != 2 or table.shape[1] != 2 or len(table) < 2 or not np.isfinite(table).all():
        raise ValueError("BLER 曲线至少需要两行有限数值")
    x, y = table.T
    if np.any(np.diff(x) <= 0) or np.any(np.diff(y) > 0) or y.min() < 0 or y.max() > 1:
        raise ValueError("SINR 必须递增，BLER 应在 [0,1] 内且不递增")
    return float(np.interp(SINR_dB, x, y))


def Simulate_packets(state, packets, TTI=0.001, bits_per_TTI=12000, threshold=-65,
                     curve=None, max_retries=0, retry_wait=0.001, processing=0.001,
                     seed=None, position_at=None, **budget):
    """单流 FIFO。packets 为 (消息生成时刻 s, 消息位数) 序列。返回每包日志。

    每个分块占一个 TTI；按其中点采样，ACK 等待用 retry_wait 近似。
    某分块耗尽重试即丢弃整包。仅重发失败块，不模拟软合并。
    position_at(t) 可返回外部仿真坐标，t 为秒。budget 透传给 Link_budget。
    """
    if not np.isfinite([TTI, retry_wait, processing, threshold]).all() or TTI <= 0 or min(retry_wait, processing) < 0:
        raise ValueError("请检查 TTI、等待时间、处理时间和接收门限")
    if not isinstance(bits_per_TTI, int) or bits_per_TTI <= 0:
        raise ValueError("bits_per_TTI 应为正整数")
    if not isinstance(max_retries, int) or max_retries < 0:
        raise ValueError("max_retries 应为非负整数")
    rng = np.random.default_rng(seed)
    results = []
    next_free = 0.0
    # 生成时刻相同的包沿用输入顺序。编号保留输入索引。
    for packet_id, (created, size) in sorted(enumerate(packets), key=lambda row: row[1][0]):
        if not np.isfinite(created) or created < 0 or not isinstance(size, (int, np.integer)) or size < 1:
            raise ValueError("生成时刻应非负，消息长度应为正整数 bit")
        attempts = []
        blocks = (size + bits_per_TTI - 1) // bits_per_TTI
        for block in range(blocks):
            for retry in range(max_retries+1):
                ready = max(created, next_free)
                # 防止 3.0000000000000004 被误排至第 4 个 TTI。
                start = math.ceil(ready/TTI - 1e-10)*TTI
                t = start + TTI/2
                position = None if position_at is None else position_at(t)
                sample = Sample_channel(state, t, position)
                link = Link_budget(sample, **budget)
                if curve is None:
                    success = PRR_Calculate(threshold, budget.get("Tx_dBm", 30),
                                            budget.get("Gt", 6), budget.get("Gr", 0),
                                            link["gain_dB"])
                    BLER = None
                else:
                    BLER = BLER_Calculate(link["SINR_dB"], curve)
                    success = rng.random() >= BLER
                next_free = start + TTI
                attempts.append(dict(start=start, t=t, block=block, retry=retry,
                                     success=bool(success), BLER=BLER, d_2D=sample["d_2D"], **link))
                if success:
                    break
                if retry < max_retries:
                    next_free += retry_wait
            if not success:
                break
        received = None
        latency = None
        if success:
            received = next_free + sample["propagation_time"] + processing
            latency = received-created
        results.append(dict(packet_id=packet_id, created=created, size=int(size),
                            success=bool(success), received=received, latency=latency,
                            attempts=attempts))
    return results


def Packet_statistics(results):
    """PRR 以原始消息为分母，延时只统计成功交付的消息。空统计量返回 None。"""
    latency = [r["latency"] for r in results if r["success"]]
    total = len(results)
    return dict(sent=total, received=len(latency), lost=total-len(latency),
                PRR=len(latency)/total if total else None,
                mean_latency_s=float(np.mean(latency)) if latency else None,
                p95_latency_s=float(np.percentile(latency, 95)) if latency else None)
