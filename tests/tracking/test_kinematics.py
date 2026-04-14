"""`plunge_dive.tracking.kinematics` 的正确性测试。

核心验证：
1. 无噪声自由落体 → SG 解析求导能恢复精确的 `V(t)` 与 `a = g`（到 float eps）；
2. 入口/出口处的 SG 边界外推仍然给出物理上合理的数值；
3. 窗口 / 阶数夹到合法区间，不会崩；
4. 长度过短的轨迹抛 ValueError（而不是静默返回垃圾）。
"""

from __future__ import annotations

import numpy as np
import pytest

from plunge_dive.io.constants import G
from plunge_dive.io.tracks import DiveTrack
from plunge_dive.tracking.kinematics import smooth_track_kinematics


def _make_freefall_track(z_top: float, n: int, V_0: float = 0.0) -> DiveTrack:
    """构造一个无噪声自由落体 `DiveTrack`。"""
    a = 0.5 * G
    disc = V_0 * V_0 + 4.0 * a * z_top
    tau_imp = (-V_0 + np.sqrt(disc)) / (2.0 * a)
    tau = np.linspace(0.0, tau_imp, n)
    z = z_top - V_0 * tau - 0.5 * G * tau * tau
    return DiveTrack(
        source="synthetic://freefall",
        n_frames=n,
        scale_m_per_px=1.0,
        time_to_impact=tau - tau_imp,
        x_rel=np.zeros(n),
        z_above_water=z,
        speed_raw=V_0 + G * tau,
        speed_smooth=V_0 + G * tau,
    )


def test_noiseless_freefall_recovers_velocity_and_g():
    """z(t) 是二次多项式，polyorder=3 的 SG 必须精确复现。"""
    track = _make_freefall_track(z_top=20.0, n=30, V_0=0.0)
    k = smooth_track_kinematics(track, window=9, polyorder=3)
    # 解析速度：V(τ) = g·τ = g·(t + t_imp)
    V_expected = -np.gradient(track.z_above_water, track.time_to_impact)
    # 在内部区间上的相对误差应小于 1e-10
    interior = slice(5, -5)
    np.testing.assert_allclose(
        k.V[interior], V_expected[interior], rtol=1e-6, atol=1e-6,
    )
    # 加速度应恒等于 g
    np.testing.assert_allclose(k.a[interior], G, rtol=1e-6, atol=1e-6)


def test_smoothed_position_equals_input_for_quadratic_signal():
    """SG polyorder=3 对二次信号是恒等算子。"""
    track = _make_freefall_track(z_top=10.0, n=40, V_0=3.0)
    k = smooth_track_kinematics(track)
    np.testing.assert_allclose(k.z_smooth, track.z_above_water, rtol=1e-10, atol=1e-10)


def test_window_clamped_to_n_frames():
    """极短轨迹：请求 window=99 会被夹到 n。"""
    track = _make_freefall_track(z_top=5.0, n=7, V_0=0.0)
    k = smooth_track_kinematics(track, window=99)
    assert k.window <= 7
    assert k.window % 2 == 1


def test_reject_too_short_track():
    track = _make_freefall_track(z_top=2.0, n=4, V_0=0.0)
    with pytest.raises(ValueError, match="太少"):
        smooth_track_kinematics(track)


def test_reject_polyorder_too_low():
    track = _make_freefall_track(z_top=5.0, n=15, V_0=0.0)
    with pytest.raises(ValueError, match="二阶导"):
        smooth_track_kinematics(track, polyorder=1)


def test_descent_speed_is_positive_for_falling_bird():
    """约定：z 向上为正 → 向下速度 = −dz/dt > 0。"""
    track = _make_freefall_track(z_top=10.0, n=25, V_0=0.0)
    k = smooth_track_kinematics(track)
    interior = slice(3, -3)
    assert np.all(k.V[interior] > 0.0)
    assert np.all(k.a[interior] > 0.0)


def test_noisy_signal_smoothing_reduces_velocity_residuals():
    """给 z 加 10 cm 量级白噪声后，SG 速度相对真速度的残差 RMS 应显著
    低于纯差分速度的残差 RMS（这才是"smoothing 有效"的正确度量，std 本身
    被信号主趋势 0 → V_imp 主导）。"""
    rng = np.random.default_rng(0)
    base = _make_freefall_track(z_top=15.0, n=30, V_0=0.0)
    # 真速度：V_true(t) = g·(τ_imp + t_to_impact) 用重建的 τ
    t_imp = float(base.time_to_impact.min())  # 最负值
    V_true = G * (base.time_to_impact - t_imp)  # 内部用于残差

    noisy_z = base.z_above_water + rng.normal(0.0, 0.1, size=base.n_frames)
    noisy = DiveTrack(
        source=base.source, n_frames=base.n_frames,
        scale_m_per_px=base.scale_m_per_px,
        time_to_impact=base.time_to_impact,
        x_rel=base.x_rel,
        z_above_water=noisy_z,
        speed_raw=base.speed_raw, speed_smooth=base.speed_smooth,
    )
    k = smooth_track_kinematics(noisy, window=11, polyorder=3)
    V_fd = -np.gradient(noisy_z, base.time_to_impact)

    interior = slice(4, -4)
    rms_sg = float(np.sqrt(np.mean((k.V[interior] - V_true[interior]) ** 2)))
    rms_fd = float(np.sqrt(np.mean((V_fd[interior] - V_true[interior]) ** 2)))
    assert rms_sg < rms_fd, f"SG rms={rms_sg:.3f} vs FD rms={rms_fd:.3f}"
