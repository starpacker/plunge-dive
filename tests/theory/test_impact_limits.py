"""入水冲击瞬态的极限情形与数值-解析双轨测试。

对应 `docs/theory/impact.md` §5 的 M1–M6 退化检验与 §8 的双轨策略。
每个测试编号指向理论文档的对应段落。
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from plunge_dive.io.constants import GANNET, WATER, BirdMorphology
from plunge_dive.theory.impact import (
    KAPPA_VON_KARMAN,
    KAPPA_WAGNER,
    added_mass,
    d_added_mass_ds,
    deceleration_of_penetration,
    impact_exit_state,
    time_of_penetration,
    velocity_of_penetration,
    wetted_radius_geom,
)


# ---------------------------------------------------------------------
# 几何 sanity
# ---------------------------------------------------------------------

def test_wetted_radius_endpoints():
    """`c_geom(0) = 0`, `c_geom(R) = R`。"""
    R = GANNET.R_head
    assert wetted_radius_geom(0.0, R) == pytest.approx(0.0, abs=1e-15)
    assert wetted_radius_geom(R, R) == pytest.approx(R, rel=1e-12)


def test_wetted_radius_out_of_range_returns_nan():
    """越界输入必须明确返回 NaN，而非悄悄给负数 sqrt。"""
    R = GANNET.R_head
    out = wetted_radius_geom(np.array([-0.01, 0.5 * R, 2.0 * R]), R)
    assert np.isnan(out[0])
    assert np.isfinite(out[1])
    assert np.isnan(out[2])


# ---------------------------------------------------------------------
# M1: 入口匹配
# ---------------------------------------------------------------------

def test_M1_entry_matches_V_imp():
    """impact.md §5 M1：V(s=0) = V_imp。"""
    V_imp = 17.0
    V = velocity_of_penetration(0.0, V_imp, model="wagner")
    assert V == pytest.approx(V_imp, rel=1e-14)


# ---------------------------------------------------------------------
# M2: 极重鸟 → V(s) → V_imp
# ---------------------------------------------------------------------

def test_M2_massive_bird_keeps_velocity():
    """impact.md §5 M2：m_b → ∞（ε → ∞）时速度不下降。"""
    massive = BirdMorphology(
        species="massive-test",
        L_body=GANNET.L_body,
        m_body=1e9,  # 公斤级别的鸟，不现实但用于极限测试
        d_beak=GANNET.d_beak,
        R_head=GANNET.R_head,
        A_front=GANNET.A_front,
        Cd_aerial=GANNET.Cd_aerial,
        rho_body=GANNET.rho_body,
        A_under=GANNET.A_under,
        Cd_under=GANNET.Cd_under,
        Cm_under=GANNET.Cm_under,
    )
    s = np.linspace(0.0, massive.R_head, 20)
    V = velocity_of_penetration(s, V_imp=17.0, bird=massive, model="wagner")
    np.testing.assert_allclose(V, 17.0, rtol=1e-8)


# ---------------------------------------------------------------------
# M3: 极轻鸟 → V(s) → 0 对任何 s > 0
# ---------------------------------------------------------------------

def test_M3_massless_bird_stops_immediately():
    """impact.md §5 M3：m_b → 0 时任何 s > 0 的 V 都趋近于 0。"""
    light = BirdMorphology(
        species="light-test",
        L_body=GANNET.L_body,
        m_body=1e-9,  # 近零质量
        d_beak=GANNET.d_beak,
        R_head=GANNET.R_head,
        A_front=GANNET.A_front,
        Cd_aerial=GANNET.Cd_aerial,
        rho_body=GANNET.rho_body,
        A_under=GANNET.A_under,
        Cd_under=GANNET.Cd_under,
        Cm_under=GANNET.Cm_under,
    )
    V = velocity_of_penetration(0.5 * light.R_head, V_imp=17.0, bird=light)
    assert V < 1e-6


# ---------------------------------------------------------------------
# M4: 零入水速度
# ---------------------------------------------------------------------

def test_M4_zero_impact_velocity():
    """impact.md §5 M4：V_imp = 0 时 V(s) 恒为 0。"""
    s = np.linspace(0.0, GANNET.R_head, 10)
    V = velocity_of_penetration(s, V_imp=0.0)
    np.testing.assert_array_equal(V, np.zeros_like(V))


# ---------------------------------------------------------------------
# M5: Von Kármán vs Wagner 比例恒定 (π/2)^(3/2)
# ---------------------------------------------------------------------

def test_M5_wagner_vs_von_karman_ratio():
    """impact.md §5 M5：两种模型加质量恒比 (π/2)^(3/2)。"""
    s = np.linspace(1e-4, GANNET.R_head, 100)
    m_K = added_mass(s, GANNET.R_head, WATER.rho, model="von_karman")
    m_W = added_mass(s, GANNET.R_head, WATER.rho, model="wagner")
    ratio = m_W / m_K
    expected = (np.pi / 2.0) ** 1.5
    np.testing.assert_allclose(ratio, expected, rtol=1e-12)


def test_kappa_constants_match_theory():
    assert KAPPA_VON_KARMAN == 1.0
    assert KAPPA_WAGNER == pytest.approx(np.sqrt(np.pi / 2.0), rel=1e-15)


# ---------------------------------------------------------------------
# M6: 动量守恒自洽
# ---------------------------------------------------------------------

def test_M6_momentum_conservation_analytic():
    """impact.md §5 M6：解析 P(s) = (m_b + m_a) V(s) 必须恒为 m_b V_imp。"""
    V_imp = 17.0
    s = np.linspace(0.0, GANNET.R_head, 200)
    V = velocity_of_penetration(s, V_imp=V_imp, model="wagner")
    m_a = added_mass(s, GANNET.R_head, WATER.rho, model="wagner")
    P = (GANNET.m_body + m_a) * V
    P_expected = GANNET.m_body * V_imp
    np.testing.assert_allclose(P, P_expected, rtol=1e-12, atol=1e-12)


def test_M6_momentum_conservation_numerical_ode():
    """impact.md §8：直接数值积分 ODE 并与解析 V(s) 比对。

    `dm_a/ds ∝ √s` 在 s=0 处连续但二阶不光滑（平方根奇异），显式 RK45
    从 s=0 起步会把步长调到机器精度下失败。做法：用解析解 (4.2) 给出
    `s_0 = 1e-4·R` 处的精确初值，RK45 从那里往前推，再与解析对比。
    状态 y = [s, V]；方程见 §4.3、§4.5。
    """
    V_imp = 17.0
    R = GANNET.R_head
    rho_w = WATER.rho
    m_b = GANNET.m_body

    def rhs(_t, y):
        s, V = y
        # 把 s 夹到 [0, R]，避免积分器在事件检测时越界触发 NaN（越界后
        # `wetted_radius_geom` 故意返回 NaN）
        s_clip = float(np.clip(s, 0.0, R))
        ma = float(added_mass(s_clip, R, rho_w, "wagner"))
        dma = float(d_added_mass_ds(s_clip, R, rho_w, "wagner"))
        return [V, -V * V * dma / (m_b + ma)]

    s0 = 1e-3 * R  # 远离 √s 奇点，但仍保持与解析 V(s) 误差 < 1e-7
    V0 = float(velocity_of_penetration(s0, V_imp=V_imp, model="wagner"))

    def hit_R(_t, y):
        return y[0] - R
    hit_R.terminal = True
    hit_R.direction = 1

    sol = solve_ivp(
        rhs,
        t_span=(0.0, 0.01),
        y0=[s0, V0],
        method="RK45",
        rtol=1e-9,
        atol=1e-12,
        events=hit_R,
        dense_output=True,
    )
    assert sol.success
    assert sol.t_events[0].size == 1, "应该恰好穿过 s = R 一次"

    # 在 s 网格上比较（跳过起始段 s < s0 因为 ODE 没覆盖），
    # 末端稍稍回缩避免事件附近的插值噪声
    s_probe = np.linspace(s0, R * (1.0 - 1e-6), 50)
    V_num = np.empty_like(s_probe)
    t_event = float(sol.t_events[0][0])
    for i, s_target in enumerate(s_probe):
        # dense_output 在 [0, t_event] 内 s 单调，用二分反求 t(s)
        t_lo, t_hi = 0.0, t_event
        for _ in range(80):
            t_mid = 0.5 * (t_lo + t_hi)
            if sol.sol(t_mid)[0] < s_target:
                t_lo = t_mid
            else:
                t_hi = t_mid
        V_num[i] = sol.sol(0.5 * (t_lo + t_hi))[1]

    V_ana = velocity_of_penetration(s_probe, V_imp=V_imp, model="wagner")
    np.testing.assert_allclose(V_num, V_ana, rtol=1e-6, atol=1e-8)


# ---------------------------------------------------------------------
# 峰值减速度、出口状态数量级检查
# ---------------------------------------------------------------------

def test_exit_state_sanity_gannet():
    """impact.md §6 默认数值表：ε ≈ 33，速度损失 2–4%，峰值 10²–10³ m/s²。"""
    V_imp = 17.0
    ex = impact_exit_state(V_imp=V_imp, model="wagner")
    assert 0.015 < ex.mass_loss_frac < 0.06
    assert 1e2 < ex.a_peak < 1e3
    assert 1e-3 < ex.t_duration < 5e-3
    assert 0.0 < ex.s_at_peak < ex.s_exit
    # 速度损失单调性：Wagner > von Karman
    ex_K = impact_exit_state(V_imp=V_imp, model="von_karman")
    assert ex.mass_loss_frac > ex_K.mass_loss_frac


def test_peak_deceleration_interior():
    """峰值减速度必须在 (0, R) 内部取到，端点处 dm_a/ds = 0 → |a| = 0。"""
    V_imp = 17.0
    a0 = deceleration_of_penetration(0.0, V_imp)
    aR = deceleration_of_penetration(GANNET.R_head, V_imp)
    assert a0 == pytest.approx(0.0, abs=1e-12)
    assert aR == pytest.approx(0.0, abs=1e-12)
    a_mid = deceleration_of_penetration(0.25 * GANNET.R_head, V_imp)
    assert a_mid > 0.0


# ---------------------------------------------------------------------
# 时间积分自洽
# ---------------------------------------------------------------------

def test_time_at_zero_is_zero():
    assert time_of_penetration(0.0, V_imp=17.0) == 0.0


def test_time_monotone_in_s():
    V_imp = 17.0
    ss = np.linspace(0.0, GANNET.R_head, 10)
    ts = np.array([time_of_penetration(float(s), V_imp=V_imp) for s in ss])
    assert np.all(np.diff(ts) > 0)


def test_time_against_freefall_lower_bound():
    """`t(s) > s / V_imp`：冲击瞬态只能让鸟更慢，不能让它更快。"""
    V_imp = 17.0
    R = GANNET.R_head
    t_R = time_of_penetration(R, V_imp=V_imp)
    assert t_R > R / V_imp
