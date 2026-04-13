"""空中俯冲段 (Aerial Descent) 解析解。

完整推导见 [`docs/theory/aerial.md`](../../../docs/theory/aerial.md)。
本模块仅实现推导中的闭式结果，不做额外假设。符号与
[`docs/notation.md`](../../../docs/notation.md) 严格一致。

公式编号来自 aerial.md 的对应章节。

假设清单 (A1–A8)：见 aerial.md §2。若要突破其中任何一条，请先扩展文档。
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from plunge_dive.io.constants import (
    AIR,
    G,
    GANNET,
    BirdMorphology,
    FluidProperties,
)


# ---------------------------------------------------------------------
# 特征量：k, V_t, τ, ℓ
# ---------------------------------------------------------------------

@dataclass(frozen=True)
class AerialScales:
    """空中俯冲段的特征量（aerial.md §3.3）。

    Attributes
    ----------
    k : float
        弹道系数 `k = ρ_a C_d A / (2 m_b)` (m⁻¹)。
    V_t : float
        终速度 `V_t = √(g/k)` (m s⁻¹)。
    tau : float
        气动时间尺度 `τ = V_t / g` (s)。
    ell : float
        弹道特征长度 `ℓ = 1/(2k)` (m)。
    """

    k: float
    V_t: float
    tau: float
    ell: float


def aerial_scales(
    bird: BirdMorphology = GANNET,
    fluid: FluidProperties = AIR,
    g: float = G,
) -> AerialScales:
    """返回空中俯冲段的四个特征量。

    基于 aerial.md 式 (3.3.1–3.3.3)：
        k   = ρ_a · C_d · A_front / (2 m_b)
        V_t = √(g / k)
        τ   = V_t / g
        ℓ   = 1 / (2k)

    Parameters
    ----------
    bird : BirdMorphology
        鸟体形态参数（质量、正面积、阻力系数）。
    fluid : FluidProperties
        空中介质物性（默认 AIR）。
    g : float
        重力加速度 (m s⁻²)。

    Returns
    -------
    AerialScales
    """
    k = fluid.rho * bird.Cd_aerial * bird.A_front / (2.0 * bird.m_body)
    V_t = float(np.sqrt(g / k))
    tau = V_t / g
    ell = 1.0 / (2.0 * k)
    return AerialScales(k=k, V_t=V_t, tau=tau, ell=ell)


# ---------------------------------------------------------------------
# 解析解
# ---------------------------------------------------------------------

def velocity_of_time(
    t: ArrayLike,
    V_t: float,
    tau: float,
    V_0: float = 0.0,
) -> NDArray[np.float64]:
    """`V(t)` —— aerial.md 式 (4.1)。

    `V(t) = V_t · tanh(t/τ + arctanh(V_0/V_t))`

    Parameters
    ----------
    t : array_like
        时间 (s)，可标量或数组。
    V_t : float
        终速度 (m s⁻¹)。
    tau : float
        气动时间尺度 (s)。
    V_0 : float, optional
        初速度 (m s⁻¹)，默认 0。必须满足 `|V_0| < V_t`。

    Returns
    -------
    ndarray of float64
        速度 V(t)，单位 m s⁻¹。
    """
    if not (abs(V_0) < V_t):
        raise ValueError(
            f"V_0={V_0} 必须严格小于 V_t={V_t}；边界值 V_0=V_t 属于恒定解"
            " (aerial.md §5 L3)，请直接返回常数。"
        )
    t_arr = np.asarray(t, dtype=np.float64)
    phase = t_arr / tau + np.arctanh(V_0 / V_t)
    return V_t * np.tanh(phase)


def position_of_time(
    t: ArrayLike,
    V_t: float,
    tau: float,
    V_0: float = 0.0,
) -> NDArray[np.float64]:
    """`z(t)` —— aerial.md 式 (4.2) 的一般化。

    对 V(t) 从 0 到 t 解析积分得到
        z(t) = V_t · τ · ln[ cosh(t/τ + φ₀) / cosh(φ₀) ],
    其中 `φ₀ = arctanh(V_0/V_t)`；z(0) = 0。`z` 向下为正。

    Parameters
    ----------
    t : array_like
        时间 (s)。
    V_t : float
        终速度 (m s⁻¹)。
    tau : float
        气动时间尺度 (s)。
    V_0 : float, optional
        初速度 (m s⁻¹)。

    Returns
    -------
    ndarray of float64
        下落距离 z(t) (m)，z(0) = 0。
    """
    if not (abs(V_0) < V_t):
        raise ValueError("V_0 必须严格小于 V_t，见 velocity_of_time 的说明。")
    t_arr = np.asarray(t, dtype=np.float64)
    phi0 = np.arctanh(V_0 / V_t)
    return V_t * tau * (np.log(np.cosh(t_arr / tau + phi0)) - np.log(np.cosh(phi0)))


def velocity_of_depth(
    z: ArrayLike,
    V_t: float,
    ell: float,
    V_0: float = 0.0,
) -> NDArray[np.float64]:
    """`V(z)` —— aerial.md 式 (4.3)。

    `V²(z) = V_t² + (V_0² - V_t²) · exp(-z/ℓ)`

    Parameters
    ----------
    z : array_like
        下落距离 (m)。z ≥ 0，z 向下为正。
    V_t : float
        终速度 (m s⁻¹)。
    ell : float
        弹道特征长度 (m)。
    V_0 : float, optional
        初速度 (m s⁻¹)。

    Returns
    -------
    ndarray of float64
        瞬时速度 V(z) (m s⁻¹)。
    """
    z_arr = np.asarray(z, dtype=np.float64)
    V2 = V_t**2 + (V_0**2 - V_t**2) * np.exp(-z_arr / ell)
    return np.sqrt(np.maximum(V2, 0.0))


def impact_velocity_from_height(
    H: float,
    V_t: float,
    ell: float,
    V_0: float = 0.0,
) -> float:
    """从俯冲高度 H 直接得到入水速度。

    调用 `velocity_of_depth(H, ...)` 的便捷封装。若 `V_0 = 0`，
    化简为 aerial.md 式 (4.4): `V_imp = V_t · √(1 − exp(−H/ℓ))`。

    Parameters
    ----------
    H : float
        俯冲高度 (m)，即从起始位置到水面的竖直距离。
    V_t : float
    ell : float
    V_0 : float, optional

    Returns
    -------
    float
        入水速度 V_imp (m s⁻¹)。
    """
    return float(velocity_of_depth(H, V_t=V_t, ell=ell, V_0=V_0))


# ---------------------------------------------------------------------
# 原始 ODE （用于与解析解做数值-解析双轨对比，CLAUDE.md §2.6）
# ---------------------------------------------------------------------

def dVdt(V: float, g: float, k: float) -> float:
    """右端函数 `dV/dt = g − k V²`（aerial.md 式 3.1）。

    保留独立函数而非匿名 lambda，方便数值积分器与单元测试直接引用。
    """
    return g - k * V * V
