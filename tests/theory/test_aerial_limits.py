"""空中俯冲段的极限情形与数值-解析双轨测试。

对应 `docs/theory/aerial.md` §5 的 L1–L5 退化检验，以及 §8 的验证计划。

每一条测试都编号到理论文档里的对应段，这样理论改了测试也得同步改。
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from plunge_dive.io.constants import AIR, G, GANNET, FluidProperties
from plunge_dive.theory.aerial import (
    aerial_scales,
    dVdt,
    impact_velocity_from_height,
    position_of_time,
    velocity_of_depth,
    velocity_of_time,
)


# ---------------------------------------------------------------------
# 构造标准场景
# ---------------------------------------------------------------------

@pytest.fixture
def scales_gannet():
    return aerial_scales(GANNET, AIR, g=G)


# ---------------------------------------------------------------------
# L1: 无阻力极限 → 自由落体
# ---------------------------------------------------------------------

def test_L1_freefall_limit_in_time():
    """aerial.md §5 L1：ρ_a → 0 时 V(t) → g t。"""
    thin_air = FluidProperties(rho=1e-8, mu=AIR.mu, c_sound=AIR.c_sound)
    sc = aerial_scales(GANNET, thin_air, g=G)
    t = np.linspace(0.0, 2.0, 11)
    V = velocity_of_time(t, V_t=sc.V_t, tau=sc.tau, V_0=0.0)
    np.testing.assert_allclose(V, G * t, rtol=1e-6, atol=1e-8)


def test_L1_torricelli_in_z():
    """aerial.md §5 L1：浅阱 H ≪ ℓ 时 V² → 2 g z。"""
    sc = aerial_scales(GANNET, AIR, g=G)
    z = np.linspace(0.0, 0.01 * sc.ell, 20)  # H ≪ ℓ
    V = velocity_of_depth(z, V_t=sc.V_t, ell=sc.ell, V_0=0.0)
    V_ff = np.sqrt(2.0 * G * z)
    # H/ℓ ~ 0.01 → 相对偏差 O(0.005)；放宽到 1%
    np.testing.assert_allclose(V, V_ff, rtol=1e-2)


# ---------------------------------------------------------------------
# L2: t → ∞ 时 V → V_t
# ---------------------------------------------------------------------

def test_L2_long_time_approaches_terminal(scales_gannet):
    """aerial.md §5 L2：长时间后速度趋近 V_t。"""
    t_long = 50.0 * scales_gannet.tau
    V = velocity_of_time(t_long, V_t=scales_gannet.V_t, tau=scales_gannet.tau)
    assert V == pytest.approx(scales_gannet.V_t, rel=1e-10)


# ---------------------------------------------------------------------
# L3: V_0 接近 V_t 时 dV/dt → 0
# ---------------------------------------------------------------------

def test_L3_near_terminal_initial_condition(scales_gannet):
    """aerial.md §5 L3：V_0 ≈ V_t 时速度应几乎不变。"""
    V_0 = 0.999 * scales_gannet.V_t
    t = np.linspace(0.0, 5.0 * scales_gannet.tau, 50)
    V = velocity_of_time(t, V_t=scales_gannet.V_t, tau=scales_gannet.tau, V_0=V_0)
    # 所有 V 都应夹在 (V_0, V_t] 之间，且与 V_t 的最大相对偏差 < 0.1%
    assert np.all(V >= V_0)
    assert np.all(V <= scales_gannet.V_t + 1e-12)
    np.testing.assert_allclose(V, scales_gannet.V_t, rtol=2e-3)


def test_L3_rejects_V0_equal_Vt(scales_gannet):
    """|V_0| = V_t 属于奇异边界，应主动报错而非返回 NaN。"""
    with pytest.raises(ValueError):
        velocity_of_time(1.0, V_t=scales_gannet.V_t, tau=scales_gannet.tau,
                         V_0=scales_gannet.V_t)


# ---------------------------------------------------------------------
# L4: 深阱 H ≫ ℓ 时 V_imp → V_t
# ---------------------------------------------------------------------

def test_L4_deep_well_saturates_to_terminal(scales_gannet):
    """aerial.md §5 L4：H/ℓ 很大时入水速度被 V_t 限死。"""
    H = 20.0 * scales_gannet.ell
    V_imp = impact_velocity_from_height(
        H, V_t=scales_gannet.V_t, ell=scales_gannet.ell
    )
    assert V_imp == pytest.approx(scales_gannet.V_t, rel=1e-8)


# ---------------------------------------------------------------------
# L5: 浅阱 H ≪ ℓ 时 V_imp → √(2 g H)
# ---------------------------------------------------------------------

def test_L5_shallow_well_reduces_to_freefall(scales_gannet):
    """aerial.md §5 L5：实际俯冲高度下空中段基本等同自由落体。"""
    H = 15.0  # 典型塘鹅俯冲高度
    V_imp = impact_velocity_from_height(
        H, V_t=scales_gannet.V_t, ell=scales_gannet.ell
    )
    V_ff = np.sqrt(2.0 * G * H)
    # H/ℓ ~ 2% → 相对偏差应在 1% 量级
    assert V_imp == pytest.approx(V_ff, rel=1.5e-2)
    assert V_imp < V_ff  # 阻力一定让入水速度小于自由落体


# ---------------------------------------------------------------------
# 数值-解析双轨 (CLAUDE.md §2.6)
# ---------------------------------------------------------------------

def test_numerical_analytical_agreement(scales_gannet):
    """用 RK45 直接数值积分 dV/dt = g − k V²，与解析解 (4.1) 比较。

    误差上限：相对 1e-6、绝对 1e-8。若超限说明解析解或数值积分器
    之一有 bug。
    """
    sc = scales_gannet
    t_span = (0.0, 5.0 * sc.tau)
    t_eval = np.linspace(*t_span, 200)

    sol = solve_ivp(
        lambda _t, V: dVdt(V[0], g=G, k=sc.k),
        t_span,
        y0=[0.0],
        method="RK45",
        t_eval=t_eval,
        rtol=1e-10,
        atol=1e-12,
    )
    assert sol.success

    V_analytic = velocity_of_time(t_eval, V_t=sc.V_t, tau=sc.tau)
    np.testing.assert_allclose(sol.y[0], V_analytic, rtol=1e-6, atol=1e-8)


def test_V_of_t_and_V_of_z_are_consistent(scales_gannet):
    """`V(z(t))` 应等于 `V(t)`，两条解析路径必须相容。"""
    sc = scales_gannet
    t = np.linspace(0.0, 3.0 * sc.tau, 50)
    V_from_t = velocity_of_time(t, V_t=sc.V_t, tau=sc.tau)
    z = position_of_time(t, V_t=sc.V_t, tau=sc.tau)
    V_from_z = velocity_of_depth(z, V_t=sc.V_t, ell=sc.ell)
    np.testing.assert_allclose(V_from_t, V_from_z, rtol=1e-10, atol=1e-12)


def test_scales_dimensional_sanity(scales_gannet):
    """粗粒度 sanity check：GANNET 默认参数下 V_t 应为 O(10²) m/s，
    ℓ 应远大于实际俯冲高度（§6 数量级估计）。"""
    sc = scales_gannet
    assert 50.0 < sc.V_t < 300.0
    assert sc.ell > 100.0  # 远大于任何 H ≲ 40 m 的实际俯冲
    assert 1.0 < sc.tau < 60.0
