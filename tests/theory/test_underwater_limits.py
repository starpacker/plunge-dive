"""水下减速段的极限情形与数值-解析双轨测试。

对应 `docs/theory/underwater.md` §6 的 U1–U7 退化检验。
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from plunge_dive.io.constants import G, GANNET, WATER, BirdMorphology
from plunge_dive.theory.underwater import (
    solve_underwater,
    stop_depth,
    stop_time,
    underwater_scales,
    velocity_of_depth,
    velocity_of_time,
    velocity_squared_of_depth,
)


# ---------------------------------------------------------------------
# 辅助构造
# ---------------------------------------------------------------------

def _bird_with_density(rho_body: float) -> BirdMorphology:
    return BirdMorphology(
        species="test",
        L_body=GANNET.L_body,
        m_body=GANNET.m_body,
        d_beak=GANNET.d_beak,
        R_head=GANNET.R_head,
        A_front=GANNET.A_front,
        Cd_aerial=GANNET.Cd_aerial,
        rho_body=rho_body,
        A_under=GANNET.A_under,
        Cd_under=GANNET.Cd_under,
        Cm_under=GANNET.Cm_under,
    )


# ---------------------------------------------------------------------
# 模式分类
# ---------------------------------------------------------------------

def test_mode_classification():
    """σ > 1 → buoyant, σ < 1 → dense, σ = 1 → neutral."""
    light = _bird_with_density(900.0)
    heavy = _bird_with_density(1100.0)
    neutral = _bird_with_density(WATER.rho)
    assert underwater_scales(light).mode == "buoyant"
    assert underwater_scales(heavy).mode == "dense"
    assert underwater_scales(neutral).mode == "neutral"


# ---------------------------------------------------------------------
# U1: 入口匹配
# ---------------------------------------------------------------------

def test_U1_entry_match():
    """V²(z=0) = V_0²."""
    sc = underwater_scales(GANNET)
    V2 = velocity_squared_of_depth(0.0, V_0=16.0, scales=sc)
    assert V2 == pytest.approx(256.0, rel=1e-14)


# ---------------------------------------------------------------------
# U2: 零阻力 → 做功-动能定理
# ---------------------------------------------------------------------

def test_U2_zero_drag_limit_is_work_energy():
    """D → 0 时 (1/2)M V² 应与线性下降的 f_net·z 匹配。"""
    tiny_Cd = BirdMorphology(
        species="tiny-drag",
        L_body=GANNET.L_body, m_body=GANNET.m_body,
        d_beak=GANNET.d_beak, R_head=GANNET.R_head,
        A_front=GANNET.A_front, Cd_aerial=GANNET.Cd_aerial,
        rho_body=GANNET.rho_body, A_under=GANNET.A_under,
        Cd_under=1e-8, Cm_under=GANNET.Cm_under,
    )
    sc = underwater_scales(tiny_Cd)
    V_0 = 16.0
    z = np.linspace(0.0, 1.0, 10)
    V2 = velocity_squared_of_depth(z, V_0=V_0, scales=sc)
    V2_work = V_0 * V_0 + 2.0 * sc.f_net * z / sc.M
    np.testing.assert_allclose(V2, V2_work, rtol=1e-4)


# ---------------------------------------------------------------------
# U3: 零浮力 (ρ_body → ∞) → 与空中章结构一致
# ---------------------------------------------------------------------

def test_U3_no_buoyancy_matches_aerial_structure():
    """ρ_body → ∞ 时 f_net → m_b g；V²(z) 应与空中 (4.3) 一致。"""
    heavy = _bird_with_density(1e12)
    sc = underwater_scales(heavy)
    V_0 = 5.0
    V_t_u_expected = np.sqrt(heavy.m_body * G / sc.D)
    V_tu = np.sqrt(sc.V_tu_sq)
    np.testing.assert_allclose(V_tu, V_t_u_expected, rtol=1e-8)
    # V(z) 应该从 V_0 渐近到 V_tu（经过 ℓ_u）
    z = sc.ell_u * 10.0
    V_late = float(velocity_of_depth(z, V_0, sc))
    np.testing.assert_allclose(V_late, V_tu, rtol=1e-3)


# ---------------------------------------------------------------------
# U4: 中性纯阻力
# ---------------------------------------------------------------------

def test_U4_neutral_pure_drag_exponential():
    """中性模式下 V²(z) = V_0² exp(−z/ℓ_u)."""
    neutral = _bird_with_density(WATER.rho)
    sc = underwater_scales(neutral)
    assert sc.mode == "neutral"
    V_0 = 10.0
    z = np.linspace(0.0, 5.0 * sc.ell_u, 30)
    V2 = velocity_squared_of_depth(z, V_0, sc)
    expected = V_0 * V_0 * np.exp(-z / sc.ell_u)
    np.testing.assert_allclose(V2, expected, rtol=1e-12)
    # z_stop 必须是无穷
    assert stop_depth(V_0, sc) == float("inf")
    assert stop_time(V_0, sc) == float("inf")


# ---------------------------------------------------------------------
# U5: V_0 ≤ 0 必须报错
# ---------------------------------------------------------------------

def test_U5_nonpositive_V0_is_rejected():
    sc = underwater_scales(GANNET)
    with pytest.raises(ValueError):
        stop_depth(0.0, sc)
    with pytest.raises(ValueError):
        stop_time(-1.0, sc)
    with pytest.raises(ValueError):
        velocity_of_time(np.array([0.0, 1.0]), V_0=0.0, scales=sc)


# ---------------------------------------------------------------------
# 浮力模式的专门测试
# ---------------------------------------------------------------------

def test_buoyant_stop_depth_consistency():
    """z_stop 处的 V² 必须等于 0。"""
    sc = underwater_scales(GANNET)
    V_0 = 16.0
    z_s = stop_depth(V_0, sc)
    V2 = float(velocity_squared_of_depth(z_s, V_0, sc))
    assert V2 == pytest.approx(0.0, abs=1e-10)


def test_buoyant_stop_time_consistency():
    """t_stop 处的 V(t) 必须等于 0。"""
    sc = underwater_scales(GANNET)
    V_0 = 16.0
    t_s = stop_time(V_0, sc)
    V = float(velocity_of_time(t_s, V_0, sc))
    assert V == pytest.approx(0.0, abs=1e-10)


def test_V_of_z_and_V_of_t_are_consistent():
    """把 t 转成 z 后，两条解析路径应给出相同的 V。"""
    sc = underwater_scales(GANNET)
    V_0 = 16.0
    # 用 V(t) 推进得到 t 网格，然后积分得到 z(t)，再与 V(z) 比较
    t_s = stop_time(V_0, sc)
    t_grid = np.linspace(0.0, 0.9 * t_s, 5000)
    V_t = velocity_of_time(t_grid, V_0, sc)
    # 数值积分 z(t) = ∫V dt
    from scipy.integrate import cumulative_trapezoid
    z_t = cumulative_trapezoid(V_t, t_grid, initial=0.0)
    V_z = velocity_of_depth(z_t, V_0, sc)
    np.testing.assert_allclose(V_t, V_z, rtol=1e-5, atol=1e-5)


# ---------------------------------------------------------------------
# 数值-解析双轨 (U7)
# ---------------------------------------------------------------------

def test_U7_numerical_analytic_agreement_buoyant():
    """直接 RK45 积分 (3.1)，与 (4.1) 的 V(z) 比较。"""
    sc = underwater_scales(GANNET)
    V_0 = 16.0

    def rhs(_t, y):
        z, V = y
        dVdt = (sc.f_net - sc.D * V * V) / sc.M
        return [V, dVdt]

    def hit_zero_V(_t, y):
        return y[1]
    hit_zero_V.terminal = True
    hit_zero_V.direction = -1

    sol = solve_ivp(
        rhs,
        t_span=(0.0, 100.0),
        y0=[0.0, V_0],
        method="RK45",
        rtol=1e-10,
        atol=1e-13,
        events=hit_zero_V,
        dense_output=True,
    )
    assert sol.success
    z_end = float(sol.y_events[0][0, 0])
    np.testing.assert_allclose(z_end, stop_depth(V_0, sc), rtol=1e-7)

    # 在 z 网格上对比（用 dense output 的单调 t(z)）
    z_grid = np.linspace(0.05, 0.95 * z_end, 30)
    V_num = np.empty_like(z_grid)
    t_event = float(sol.t_events[0][0])
    for i, z_target in enumerate(z_grid):
        t_lo, t_hi = 0.0, t_event
        for _ in range(80):
            t_mid = 0.5 * (t_lo + t_hi)
            if sol.sol(t_mid)[0] < z_target:
                t_lo = t_mid
            else:
                t_hi = t_mid
        V_num[i] = sol.sol(0.5 * (t_lo + t_hi))[1]

    V_ana = velocity_of_depth(z_grid, V_0, sc)
    np.testing.assert_allclose(V_num, V_ana, rtol=1e-6, atol=1e-8)


# ---------------------------------------------------------------------
# 与第二章匹配
# ---------------------------------------------------------------------

def test_end_to_end_chain_gannet_15m():
    """空中 → 冲击 → 水下 的整串调用，核心数量级核对。"""
    from plunge_dive.theory.aerial import aerial_scales, impact_velocity_from_height
    from plunge_dive.theory.impact import impact_exit_state

    aer = aerial_scales(GANNET)
    V_imp = impact_velocity_from_height(15.0, aer.V_t, aer.ell)
    ex = impact_exit_state(V_imp=V_imp, model="wagner")
    sol = solve_underwater(V_0=ex.V_exit)

    assert sol.scales.mode == "buoyant"
    # 文献典型潜深 5-15 m
    assert 5.0 < sol.z_stop < 15.0
    # 停潜时间 O(秒)
    assert 1.0 < sol.t_stop < 10.0
    # 速度层级：V_imp < √(2gH) 但差距小，V_exit < V_imp
    V_ff = np.sqrt(2.0 * G * 15.0)
    assert V_imp < V_ff
    assert ex.V_exit < V_imp
    # 冲击段速度损失 < 10%
    assert (V_imp - ex.V_exit) / V_imp < 0.1
