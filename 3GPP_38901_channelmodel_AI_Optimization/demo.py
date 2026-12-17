"""可复现的车路单链路示例。python demo.py --csv attempts.csv 可另存逐次发送记录。"""
import argparse
import csv
from ChannelModel import Initialize_channel
from PhysicalLayer2ApplicationLayer_channelmodel import Simulate_packets, Packet_statistics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--condition", choices=["LOS", "NLOS"], default="NLOS")
    parser.add_argument("--seed", type=int, default=6)
    parser.add_argument("--csv", help="新建 CSV 文件，已存在时拒绝覆盖")
    args = parser.parse_args()

    # 车辆从 (50,50,1.5) 出发，沿 +x 方向以 12 m/s 运动。每 100 ms 产生一个包。
    channel = Initialize_channel(propagation_condition=args.condition, seed=args.seed,
                                 UT_velocity=(12, 0, 0))
    packets = [(i/10, 2400) for i in range(20)]
    results = Simulate_packets(channel, packets, max_retries=1, threshold=-65)
    print("编号   生成(s)  水平距离(m)  末次功率(dBm)  次数  交付时延(ms)")
    rows = []
    for r in results:
        last = r["attempts"][-1]
        delay = f"{r['latency']*1000:.4f}" if r["success"] else "丢包"
        print(f"{r['packet_id']:4d}   {r['created']:5.2f}    {last['d_2D']:8.2f}"
              f"       {last['P_r_dBm']:8.2f}       {len(r['attempts'])}    {delay}")
        for attempt in r["attempts"]:
            rows.append(dict(packet_id=r["packet_id"], created_s=r["created"],
                             latency_s=r["latency"], delivered=r["success"], **attempt))
    print(Packet_statistics(results))
    if args.csv:
        with open(args.csv, "x", encoding="utf-8-sig", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
