"""`plunge_dive.analysis.drag_fit` 的代数正确性与退化测试。

核心验证：
1. 对一个**无噪声**的自由落体合成轨迹，`g_eff` 必须回归到 `g`；
2. 当 `g_eff` 与理论一致时，`r_squared → 1`；
3. 太短/太少帧的轨迹必须被标记为 `valid=False`。
"""

from __future__ import annotations

import numpy as np
import pytest

from plunge_dive.analysis.drag_fit import (
    DragFitResult,
    fit_drag_for_all,
    fit_drag_from_track,
)
from plunge_dive.io.constants import G
from plunge_dive.io.tracks import DiveTrack


def _synthetic_freefall_track(
    z_top: float = 15.0,
    n: int = 30,
    V_0: float = 0.0,
    c_extra: float = 0.0,
) -> DiveTrack:
    """构造一个理想自由落体 `DiveTrack`。

    `z(τ) = z_top − V_0·τ − ½·(g + c_extra)·τ²`。
    `c_extra` 模拟阻力（负）或主动加速（正）。τ 从 0 走到触水时刻。
    """
    g_total = G + c_extra
    # 解 z(τ) = 0 → τ_impact
    # V_0·τ + ½·g_total·τ² = z_top
    a = 0.5 * g_total
    b = V_0
    c = -z_top
    disc = b * b - 4.0 * a * c
    tau_impact = (-b + np.sqrt(disc)) / (2.0 * a)

    tau = np.linspace(0.0, tau_impact, n)
    z = z_top - V_0 * tau - 0.5 * g_total * tau * tau
    # time_to_impact = τ − τ_impact → [−τ_impact, 0]
    time_to_impact = tau - tau_impact

    # 其他字段用合理占位
    V_analytic = V_0 + g_total * tau
    return DiveTrack(
        source="synthetic://freefall",
        n_frames=n,
        scale_m_per_px=1.0,
        time_to_impact=time_to_impact,
        x_rel=np.zeros(n),
        z_above_water=z,
        speed_raw=V_analytic,
        speed_smooth=V_analytic,
    )


def test_pure_freefall_recovers_g():
    """无阻力合成数据 → `g_eff` 必须等于 g，R² = 1。"""
    t = _synthetic_freefall_track(z_top=20.0, n=50, V_0=0.0)
    r = fit_drag_from_track(t)
    assert r.valid
    assert r.g_eff == pytest.approx(G, rel=1e-10)
    assert r.r_squared == pytest.approx(1.0, abs=1e-12)
    # V_mid 应大约等于合成数据在时间中点的解析速度
    tau_impact = t.time_to_impact[-1] - t.time_to_impact[0]
    V_expected = 0.5 * G * tau_impact  # 中点时速度
    assert r.V_mid == pytest.approx(V_expected, rel=1e-10)


def test_active_acceleration_is_detected():
    """合成 `c_extra = +3 m/s²` → 拟合应给出 `g_eff ≈ g + 3`。"""
    t = _synthetic_freefall_track(z_top=20.0, n=50, V_0=5.0, c_extra=3.0)
    r = fit_drag_from_track(t)
    assert r.valid
    assert r.g_eff == pytest.approx(G + 3.0, rel=1e-10)


def test_drag_slower_than_g_is_detected():
    """合成 `c_extra = −1.5 m/s²`（阻力） → `g_eff ≈ g − 1.5`。"""
    t = _synthetic_freefall_track(z_top=20.0, n=40, V_0=0.0, c_extra=-1.5)
    r = fit_drag_from_track(t)
    assert r.valid
    assert r.g_eff == pytest.approx(G - 1.5, rel=1e-10)


def test_short_track_is_flagged_invalid():
    """5 帧、1.5 m 跨度 → `valid=False` 且 `reason` 非空。"""
    t = _synthetic_freefall_track(z_top=1.5, n=5, V_0=0.0)
    r = fit_drag_from_track(t)
    assert not r.valid
    assert "n=5<6" in r.reason
    assert np.isnan(r.g_eff)


def test_sufficient_but_no_span_is_flagged_invalid():
    """帧数够但 z 跨度 < 3 m 也被弃用。"""
    t = _synthetic_freefall_track(z_top=2.0, n=10, V_0=0.0)
    r = fit_drag_from_track(t)
    assert not r.valid
    assert "z_span" in r.reason


def test_batch_call_preserves_order():
    a = _synthetic_freefall_track(z_top=20.0, n=20)
    b = _synthetic_freefall_track(z_top=30.0, n=20)
    results = fit_drag_for_all([a, b])
    assert len(results) == 2
    assert all(isinstance(r, DragFitResult) for r in results)
    # 两条都应该有效
    assert all(r.valid for r in results)
    assert all(abs(r.g_eff - G) < 1e-10 for r in results)


def test_smooth_option_preserves_quadratic_signal():
    """对纯二次信号，`smooth=True` 与 `smooth=False` 的 `g_eff` 应相同
    到 SG 数值误差以内（SG polyorder≥2 对二次信号是恒等算子）。"""
    t = _synthetic_freefall_track(z_top=20.0, n=50, V_0=3.0, c_extra=-0.8)
    raw = fit_drag_from_track(t, smooth=False)
    smoothed = fit_drag_from_track(t, smooth=True, sg_window=9, sg_polyorder=3)
    assert smoothed.valid
    assert smoothed.g_eff == pytest.approx(raw.g_eff, rel=1e-8, abs=1e-8)
    assert smoothed.V_mid == pytest.approx(raw.V_mid, rel=1e-6, abs=1e-6)


def test_smooth_option_rejects_outliers():
    """给位置序列加一个孤立的大跳变：`smooth=True` 应显著更接近真值。"""
    base = _synthetic_freefall_track(z_top=20.0, n=40, V_0=0.0)
    z_corrupt = base.z_above_water.copy()
    z_corrupt[len(z_corrupt) // 2] += 0.8  # 单帧 80 cm 跳变
    noisy = DiveTrack(
        source=base.source, n_frames=base.n_frames,
        scale_m_per_px=base.scale_m_per_px,
        time_to_impact=base.time_to_impact,
        x_rel=base.x_rel,
        z_above_water=z_corrupt,
        speed_raw=base.speed_raw, speed_smooth=base.speed_smooth,
    )
    raw = fit_drag_from_track(noisy, smooth=False)
    smoothed = fit_drag_from_track(noisy, smooth=True)
    # 都有效
    assert raw.valid and smoothed.valid
    # 单帧跳变对全局二次拟合影响很小，但 SG 窗应当更接近 g
    assert abs(smoothed.g_eff - G) <= abs(raw.g_eff - G) + 1e-9


def test_theoretical_g_eff_is_below_g():
    """理论预测 `g_eff_th = g·(1 − V²/V_t²)` 应恒 ≤ g。"""
    t = _synthetic_freefall_track(z_top=40.0, n=50, V_0=0.0)
    r = fit_drag_from_track(t)
    assert r.g_eff_theory <= G
    assert r.g_eff_theory > 0.9 * G  # V_t ≫ V_mid, 偏离 ≤10%
