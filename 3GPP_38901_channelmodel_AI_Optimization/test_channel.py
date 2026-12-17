"""python test_channel.py。仅依赖 NumPy 与 Python 标准库，失败时返回非零退出码。"""
import math
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal, assert_raises
from ChannelModel import Initialize_channel, Sample_channel, Spatial_consistency
from Fast_fading_model import (Antenna, Apply_pathloss_and_shadowing, Coupling_of_rays,
                               Direction, Frequency_response, Generate_channel_coefficients,
                               P_n, SUB_CLUSTERS, a_m)
from Pathloss import (BS_HEIGHT, Calculate_pathloss, Geometry, LOS_probability,
                      Pr_LOS_Indoor_Open_office, c)
from PhysicalLayer2ApplicationLayer_channelmodel import (
    get_Numerologies, Link_budget, PRR_Calculate, Packet_statistics, Simulate_packets,
    BLER_Calculate)
from validate import Check_statistics, RMS_delay_spread


def example(**kwargs):
    return Initialize_channel(seed=23, propagation_condition="LOS", **kwargs)


def test_geometry_quadrants():
    d, r, angles = Geometry([0,0,4], [0,-4,1])
    assert_allclose([d,r], [4,5])
    assert_allclose(angles, [270,90,126.86989765,53.13010235])
    assert_allclose(Direction(angles[1], angles[3]), [0,.8,.6], atol=1e-14)


def test_LOS_boundaries():
    for sc in ("UMa", "UMi_Street_canyon"):
        assert LOS_probability(sc, 15) == LOS_probability(sc, 18) == 1
    for sc in BS_HEIGHT:
        for d in [0, 1.2, 5, 6.5, 10, 18, 49, 100, 1000]:
            assert 0 <= LOS_probability(sc, d) <= 1
            assert 0 <= Pr_LOS_Indoor_Open_office(d) <= 1
    assert_allclose(LOS_probability("UMi_Street_canyon", 100), .23098474969813537)


def test_UMi_pathloss_and_breakpoint():
    # 表 7.4.1-1，独立核算 100 m，不能再固定加 4 或 7.82。
    assert_allclose(Calculate_pathloss("UMi_Street_canyon", 100, 5.9), [89.84986845,109.47433051])
    for sc, bp in [("UMi_Street_canyon", 354), ("UMa", 944)]:
        before = Calculate_pathloss(sc, bp-1e-5, 5.9)[0]
        after = Calculate_pathloss(sc, bp+1e-5, 5.9)[0]
        assert 0 < after-before < 1e-5
        PL = Calculate_pathloss(sc, 2*bp, 5.9)[0]
        assert abs(PL-after-40*math.log10(2)) < .01


def test_scenarios():
    for scenario in BS_HEIGHT:
        for mode in ("LOS", "NLOS"):
            state = Initialize_channel(scenario, propagation_condition=mode, seed=17)
            sample = Sample_channel(state)
            assert sample["τ"][0] == 0 and np.all(np.diff(sample["τ"]) >= 0)
            assert np.isfinite(sample["H_u_s"]).all()
            assert 0 < np.linalg.norm(sample["H_u_s"]) < 1
            assert sample["PL"] == state["PL_"+mode]
            n = state["N_active"]
            assert sample["H_u_s"].shape == (n+2*min(2,n), 1, 1)
            assert np.all(state["XPR"] > 0)
            assert np.all(abs(state["Fei"]) <= np.pi)


def test_invalid_inputs():
    for params in [dict(f_c=0), dict(scenario="unknown"), dict(propagation_condition="O2I"),
                   dict(point2=(2,0,1.5)), dict(point2=[np.nan,0,1.5]), dict(UT_velocity=[1])]:
        with assert_raises(ValueError):
            Initialize_channel(**params)
    with assert_raises(ValueError):
        Sample_channel(example(), -1)


def test_delay_power_and_K():
    s = example()
    K = s["lsp"]["K"]
    assert_allclose(s["lsp"]["K_R"], 10**(K/10))
    assert_allclose(s["τ_n"]*(.7705-.0433*K+.0002*K**2+.000017*K**3),
                    s["τ_n_raw"][s["cluster_index"]])
    lsp = {"N": 3, "r_τ": 2., "ζ": 0., "DS": 1e-7, "K_R": 9.}
    P, A, kept = P_n(lsp, np.array([0,0,1e-3]), np.random.default_rng(1))
    assert_array_equal(kept, [0,1])
    assert_allclose(P, [.5,.5])
    assert_allclose(A, [.95,.05])


def test_coupling_membership():
    angles = {key: np.tile(a_m, (4,1)) for key in ("AOD","AOA","ZOD","ZOA")}
    paired, groups = Coupling_of_rays(angles, np.array([.1,.3,.1,.5]), np.random.default_rng(9))
    visits = np.zeros((4,20), dtype=int)
    for n, rays, offset in groups:
        visits[n,rays] += 1
        assert len(rays) in ([10,6,4] if n in (1,3) else [20])
        for key in angles:
            assert_array_equal(np.sort(paired[key][n,rays]), np.sort(a_m[rays]))
    assert_array_equal(visits, np.ones_like(visits))
    assert_array_equal(angles["AOD"], paired["AOD"])
    assert not np.array_equal(paired["AOA"], angles["AOA"])


def test_subcluster_delay_units():
    assert_allclose([k*5 for _,k in SUB_CLUSTERS], [0,6.4,12.8])
    state = example()
    sample = Sample_channel(state)
    for n, _, multiplier in state["groups"]:
        τ = state["τ_n"][n] + multiplier*5e-9
        assert np.min(abs(sample["τ"]-τ)) < 1e-16


def test_direct_and_polarization():
    # 关闭散射，只保留直射，独立核对 K、距离相位与极化符号。
    tx = Antenna([[0,0,0],[0,0,0]], [0,90])
    s = example(tx=tx, rx=tx)
    s["P_n"][:] = 0
    result = Sample_channel(s)
    K = s["lsp"]["K_R"]
    direct = np.sqrt(K/(1+K))*np.exp(-2j*np.pi*result["d_3D"]/s["Lambda_0"])
    assert_allclose(result["H_fast"][0], direct*np.diag([1,-1]), atol=1e-10)
    assert_array_equal(result["H_fast"][1:], 0)


def test_coherent_sum_and_array_phase():
    # 同相射线应按振幅相加。第二阵元沿 +x 偏移半波长，入射方向为 +x。
    s = Initialize_channel(propagation_condition="NLOS", seed=4)
    s["rx"] = Antenna([[0,0,0],[s["Lambda_0"]/2,0,0]])
    s["Fei"][:] = 0
    angles = s["angles"]
    angles["AOA"][:] = 0
    angles["ZOA"][:] = 90
    _, H = Generate_channel_coefficients(s, angles, s["τ_n"], np.zeros_like(s["XPR"]), None, 0)
    expected = sum(len(rays)*math.sqrt(s["P_n"][n]/20) for n,rays,_ in s["groups"])
    assert_allclose(H.sum(axis=0)[:,0], [expected,-expected], atol=1e-12)


def test_gain_sign_and_units():
    H = np.array([2+3j, -1j])
    assert_allclose(Apply_pathloss_and_shadowing(H, 90, -5), H*10**(-95/20))
    assert_allclose(Apply_pathloss_and_shadowing(H, 20, 0), H/10)


def test_two_path_null():
    r = {"τ": np.array([0,1e-6]), "H_u_s": np.ones((2,1,1), complex)}
    assert_allclose(Frequency_response(r, [0,5e5])[:,0,0], [2,0], atol=1e-12)
    assert_allclose(RMS_delay_spread(r["τ"], [1,1]), .5e-6)


def test_pause_replay_and_sampling():
    s = example()
    assert_array_equal(Sample_channel(s, 100)["H_u_s"], Sample_channel(s)["H_u_s"])
    s = example(UT_velocity=(3,0,0))
    expected = Sample_channel(s, .5)
    for t in np.arange(0, 1, .01):
        Sample_channel(s, t)
    for r in [Sample_channel(s, .5), Sample_channel(s, 8, (51.5,50,1.5))]:
        for key in ("H_u_s","τ","SF","PL"):
            assert_array_equal(r[key], expected[key])
    assert not np.array_equal(Sample_channel(s)["H_u_s"], expected["H_u_s"])


def test_doppler_sign_and_rate():
    state = example()
    v = np.array([10., 0, 0])
    t = 1e-6
    p = state["point2"] + v*t
    _, _, phase, _ = Spatial_consistency(state, p, np.linalg.norm(p-state["point1"]))
    angles = state["angles"]
    projection = Direction(angles["AOA"], angles["ZOA"]) @ v
    assert_allclose(phase/(2*np.pi*t), projection/state["Lambda_0"], atol=1e-4)


def test_link_budget():
    assert get_Numerologies(1) == (14,20,2,30)
    assert PRR_Calculate(-65, 30, 6, 0, -103) == 0
    assert PRR_Calculate(-65, 30, 6, 0, -100) == 1
    r = dict(τ=np.array([0]), H_u_s=np.array([[[1e-5]]]))
    link = Link_budget(r)
    assert_allclose(link["P_r_dBm"], -64)
    with_noise = Link_budget(r, I_dBm=link["noise_dBm"], beta=1.0)
    assert_allclose(link["SINR_dB"]-with_noise["SINR_dB"], 10*math.log10(2))


def test_queue_retry_and_metrics():
    s = example()
    packets = [(.0004,12001), (.0005,12)]
    r = Simulate_packets(s, packets, threshold=-200)
    assert_allclose([a["start"] for a in r[0]["attempts"]], [.001,.002])
    assert_allclose(r[1]["attempts"][0]["start"], .003)
    assert_allclose(r[0]["latency"], .0036+s["d_3D"]/c)
    lost = Simulate_packets(s, packets, curve=[[-100,1],[100,1]], max_retries=2)
    assert len(lost[0]["attempts"]) == 3 and lost[0]["latency"] is None
    assert_allclose([a["start"] for a in lost[0]["attempts"]], [.001,.003,.005])
    assert Packet_statistics(lost)["mean_latency_s"] is None
    assert Packet_statistics([r[0], lost[1]])["PRR"] == .5
    assert Packet_statistics([])["PRR"] is None
    assert BLER_Calculate(5, [(0,1),(10,0)]) == .5
    with assert_raises(ValueError):
        BLER_Calculate(3, [(1,0),(2,1)])


def test_distribution_sanity():
    # 固定种子小样本冒烟检查，容差用于捕获单位和符号错误，非标准验收门限。
    for observed, expected, q in Check_statistics(count=400).values():
        tolerance = np.array([1.6, 1.4, .10, .09, .15, .17])
        assert np.all(abs(observed-expected) < tolerance), (observed, expected)
        assert 0 < q[0] < q[1] < q[2]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("请不要使用 -O 关闭断言")
    tests = [fn for name, fn in globals().items() if name.startswith("test_")]
    for test in tests:
        test()
        print("通过", test.__name__)
    print(len(tests), "项测试全部通过")
