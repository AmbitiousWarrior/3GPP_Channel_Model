# 3GPP TR 38.901 信道模型与车路通信仿真

本目录是一套可独立运行的 Python 工程，基于原仓库提交 `05434e4` 中的快衰落、LOS 概率、路径损耗、天线角度与物理层原型。保留原工程的函数式组织、主要变量名和 MIT 许可，不导入旧工程。原文件与本目录可以分别使用。

## 快速运行

进入 **本目录** 后执行下列命令。建议 Python 3.10 及以上，测试环境为 Python 3.12.16、NumPy 2.3.5。线性代数由 NumPy 完成，不需要 SciPy、SymPy 或外部仿真器。

```bash
python -m pip install -r requirements.txt
python ChannelModel.py
python demo.py --condition NLOS --seed 6 --csv attempts.csv
python test_channel.py
python validate.py --count 5000 --seed 2026
```

- `ChannelModel.py` 打印初始 UMi 链路的相对时延和复数增益。
- `demo.py` 运行 20 条消息的车路通信示例。可省略 `--csv`。指定文件时仅新建文件，重复运行请换用新文件名。每行是一次分块发送，统计消息时务必按 `packet_id` 去重。
- `test_channel.py` 执行 17 组自动化断言，用非零退出码表示失败。请勿用 Python 的 `-O` 关闭断言。
- `validate.py` 比较独立抽样和 UMi 理论分布，输出复数抽头的 RMS 时延扩展分位数。无需联网。

## 最短调用示例

```python
from ChannelModel import Initialize_channel, Sample_channel
from Fast_fading_model import Frequency_response
from PhysicalLayer2ApplicationLayer_channelmodel import Simulate_packets, Packet_statistics

link = Initialize_channel(
    scenario="UMi_Street_canyon", point1=(0, 0, 10), point2=(50, 50, 1.5),
    f_c=5.9, propagation_condition="LOS", UT_velocity=(12, 0, 0), seed=2026,
)
sample = Sample_channel(link, t=0.002)
print(sample["τ"] * 1e9, sample["H_u_s"][:, 0, 0])
print(Frequency_response(sample, [-30000, 0, 30000])[:, 0, 0])

packets = [(0.0, 2400), (0.1, 2400)]
log = Simulate_packets(link, packets, max_retries=1, threshold=-65)
print(Packet_statistics(log))
```

每对收发端保留一个 `link`。可以用 `Sample_channel(link, t, point2=(x,y,z))` 按外部轨迹查询，也可以给 `Simulate_packets` 传入 `position_at(t)` 回调。显式坐标优先。查询顺序不改变信道，位置相同则本模型中的环境状态相同。独立统计抽样应换用种子。

## 计算步骤与原工程的对应关系

| 位置 | 主要函数和处理 |
| --- | --- |
| Step 1～3 · Pathloss.py | `Geometry` 用 atan2 保留方位角象限。水平距离和三维斜距分开。沿用 `Pr_LOS_*`、`Pass_Loss_*` 和 `Calculate_pathloss` 的分段模型，修正 LOS 概率区间、断点频率换算和 RMa 街宽。 |
| Step 4 · Large_scale_parameters.py | `Generate_large_scale_parameters` 用 Cholesky 分解生成相关大尺度参数，保留 K 的 dB 值及线性功率比 K_R。以当前传播条件的标量代替原多场景数组，SF 是一次随机实现。 |
| Step 5～6 · Fast_fading_model.py | `τ_n` 保存 LOS 缩放前后时延，`P_n` 拆分散射与角度功率。剔除比最强簇低 25 dB 以上的簇，保留原始编号，不重复归一化。 |
| Step 7～8 | `Generate_angles` 合并原来的四个方向函数，修正角度表、离散符号、标准差及首簇对准。`Coupling_of_rays` 按功率选两强簇，按 10、6、4 分组，组内配对。 |
| Step 9～10 | `XPR_n_m` 与 `Initial_random_phases_n_m` 逐射线生成线性 XPR 和四个极化初相。 |
| Step 11 | `Generate_channel_coefficients` 计算双极化响应、空间相位和位移相位，按组复数相加。最强簇的额外时延分别为 0、1.28 和 2.56 倍 c_DS。直射分量仅在首径加入一次。 |
| Step 12 | `Apply_pathloss_and_shadowing` 按 `10**((-PL+SF)/20)` 缩放复振幅。正 SF 表示接收功率增加。 |
| 移动及上层接口 | `ChannelModel.py` 保存随机实现并按坐标采样。`PhysicalLayer2ApplicationLayer_channelmodel.py` 负责子载波功率、SINR、判包、队列、分块和重传。 |

## 输入输出和适用条件

| 名称 | 单位与约定 |
| --- | --- |
| point1、point2、UT_velocity | 固定 BS 与移动 UT 的坐标单位 m，第三维为同一平地基准下的天线高度。速度为三维 m/s。 |
| f_c、B、delta_f、t | 载频 GHz，带宽与基带频偏 Hz，时间 s。数值例外是 `get_Numerologies` 的子载波间隔沿用原来的 kHz。 |
| propagation_condition | 设为 LOS 或 NLOS 可强制指定，None 根据初始距离抽取。输出 Pr_LOS 为当前位置的统计概率，不会自动改变状态。 |
| state | `lsp` 存放大尺度参数。角度、XPR 为 [有效簇数,20]。初相为 [有效簇数,20,2,2]，单位 rad。方向角为度，c_DS 为 s。 |
| Sample_channel | `τ` 为相对抽头时延（s），`H_fast` 和 `H_u_s` 均按 [抽头,接收阵元,发射阵元] 排列。前者尚未加入 PL、SF。后者包含二者，可直接用于频率响应。 |
| Frequency_response | 按指定的基带频偏计算相对首径的频域响应，形状为 [频点,接收阵元,发射阵元]。 |
| 传播和数据包 | `propagation_time` 使用 d_3D/c 作基准传播时间。消息为 (生成时刻 s, 长度 bit)。`latency` 和 `received` 均为秒，失败包两者为 None。 |

支持原主程序中的 UMi_Street_canyon、UMa、RMa 和 InH_Office（混合办公室）。默认 BS 高度依次为 10、25、35、3 m。室外采用 LOS 与 NLOS 共同的 10～5000 m 水平距离，室内三维距离 1～150 m。RMa 载频 0.5～7 GHz，其余 0.5～100 GHz。UMa 高楼层环境高度在初始化时抽取。改变天线高度前请复核表 7.4.1-1 的场景假设。未启用 O2I、InF、地面显式反射、氧吸收等可选项。

默认单天线、垂直极化。通过 `tx=Antenna([[0,0,0],[0,0.025,0]], [45,-45])` 等传入相对阵元坐标（m）和极化倾角（度）可生成阵列系数。使用固定极化的各向同性阵元，未建模方向图随姿态旋转。链路预算选择 `rx_index` 与 `tx_index` 指定的一个阵元对，不做预编码或多流检测。

## 移动与判包的近似

- 固定局部传播环境。以初始到达方向和传播长度构造虚拟源，更新到达角、簇时延与散射相位。直射相位用实际距离计算。虚拟源描述局部波前，不代表真实反射坐标。
- 阴影使用 128 个随机频率近似水平面上的指数空间相关，并约束起点为 Step 4 抽样值。出发角、簇功率、其余大尺度参数、射线配对和初相在该段内固定。未实现完整的第 7.6.3 节移动过程。跨越遮挡边界时需按场景事件重建链路，段间未作相位拼接。NLOS 额外绝对到达时延未建模。
- 资源栅格使用整个带宽容纳的完整 RB，未扣除保护带或控制信令。按 TTI 中点采样，默认 1 ms、每 TTI 12000 bit。消息 FIFO 分块发送，每个块独占一个 TTI。重传占用同一队列，默认不重传。快速移动时可缩短 TTI 并相应调整每次容量。
- `Tx_dBm` 是总发射功率，`Gt`、`Gr` 是尚未计入阵元模型的外部增益，`NF` 为噪声系数 dB，`I_dBm` 为平铺在占用带宽的总干扰功率。默认用接收功率严格大于门限判包，干扰仅影响 SINR。传入 `curve=[(SINR_dB, BLER), ...]` 才会按曲线随机判块。可传 `beta` 启用 EESM，否则使用线性平均 SINR。曲线应与调制编码、块大小和接收机一致，未附虚构的标定曲线。
- PRR 的分母是原始消息数，失败包不计入成功时延分布。未模拟 HARQ 软合并、多用户调度、端到端协议栈或 PanoSim 插件。

## 已完成的检查与验证边界

在上述环境中，17 组断言覆盖几何、概率边界、损耗断点、四场景两种状态、配对与子簇、直射与极化、阵元相位、相消、多普勒、重复采样、队列及统计。默认 NLOS 示例特意选取含成功和失败的种子 6，20 条消息成功 11 条，平均成功时延约 2.546 ms。该结果用于演示接口，不用于推断道路覆盖率。

`validate.py --count 5000 --seed 2026` 在 5.9 GHz、水平距离 50√2 m、单垂直极化天线下得到以下结果。括号内为解析参考，剔除弱簇会略微降低平均散射能量。

| 条件 | SF 标准差 dB | lg_DS 均值 | SF 与 lg_DS 相关 | 平均快衰落功率 |
| --- | ---: | ---: | ---: | ---: |
| LOS | 4.015 (4) | -7.338 (-7.341) | -0.398 (-0.4) | 0.993 (约 1) |
| NLOS | 7.694 (7.82) | -7.038 (-7.031) | -0.697 (-0.7) | 0.999 (约 1) |

内部测试尚未覆盖多小区校准、外部测量拟合或整条协议链路。复现第 7.8 节需采用规定频率、站点布局、用户分布和服务小区选择。固定单链路的 RMS 时延分位数不能直接与多小区历史分位数作通过判定。

- [TR 38.901 V17.0.0 第 7.4～7.8 节](https://www.etsi.org/deliver/etsi_tr/138900_138999/138901/17.00.00_60/tr_138901v170000p.pdf#page=27)给出路径损耗、参数与校准方法。
- [Aalto 的 5.3 GHz 路径数据](https://zenodo.org/records/2579734)可检查相对多径统计，绝对增益未经标定。
- [Bristol 的收发日志](https://data.bris.ac.uk/data/dataset/eupowp7h3jl525yxhm3521f57)可按距离统计 RSSI 和 PRR，需区分 ITS-G5 与 NR-V2X。使用外部数据前请核对授权及测量条件。
