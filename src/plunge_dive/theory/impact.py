"""入水冲击瞬态 (Impact Transient) 解析解。

完整推导见 [`docs/theory/impact.md`](../../../docs/theory/impact.md)。
符号与 [`docs/notation.md`](../../../docs/notation.md) 严格一致。
公式编号来自 impact.md 的对应章节。

假设清单：impact.md §2 的 B1–B9，继承 aerial.md 的 A1–A8。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.integrate import quad

from plunge_dive.io.constants import (
    GANNET,
    WATER,
    BirdMorphology,
    FluidProperties,
)


# ---------------------------------------------------------------------
# Pile-up 系数 κ
# ---------------------------------------------------------------------

ImpactModel = Literal["von_karman", "wagner"]

KAPPA_VON_KARMAN: float = 1.0
"""Von Kármán (1929)：几何湿润半径，无 pile-up 修正。"""

KAPPA_WAGNER: float = float(np.sqrt(np.pi / 2.0))
"""Wagner / Korobkin (1988) §3 的 3-D 自相似球体 pile-up 修正 `√(π/2) ≈ 1.2533`。"""


def _kappa(model: ImpactModel) -> float:
    if model == "von_karman":
        return KAPPA_VON_KARMAN
    if model == "wagner":
        return KAPPA_WAGNER
    raise ValueError(f"未知 impact model {model!r}；应为 'von_karman' 或 'wagner'。")


# ---------------------------------------------------------------------
# 几何与加质量
# ---------------------------------------------------------------------

def wetted_radius_geom(
    s: ArrayLike,
    R_head: float,
) -> NDArray[np.float64]:
    """几何湿润圆半径 `c_geom(s) = √(2 R s − s²)`（impact.md 式 4.1 前）。

    Parameters
    ----------
    s : array_like
        侵入深度 (m)，`0 ≤ s ≤ R_head`。超出该范围的值被裁剪并返回 NaN，
        避免静默给出无意义结果。
    R_head : float
        鸟头部等效球半径 (m)。

    Returns
    -------
    ndarray of float64
    """
    s_arr = np.asarray(s, dtype=np.float64)
    inside = (s_arr >= 0.0) & (s_arr <= R_head)
    out = np.full_like(s_arr, np.nan)
    s_in = s_arr[inside]
    out[inside] = np.sqrt(2.0 * R_head * s_in - s_in * s_in)
    return out


def added_mass(
    s: ArrayLike,
    R_head: float,
    rho_w: float,
    model: ImpactModel = "wagner",
) -> NDArray[np.float64]:
    """加质量 `m_a(s) = (2/3) ρ_w (κ c_geom(s))³`（impact.md 式 4.1）。

    Parameters
    ----------
    s : array_like
        侵入深度 (m)。
    R_head : float
        鸟头部等效球半径 (m)。
    rho_w : float
        水密度 (kg m⁻³)。
    model : "von_karman" | "wagner"
        Pile-up 模型选择，默认 Wagner。

    Returns
    -------
    ndarray of float64
        加质量 (kg)。
    """
    kappa = _kappa(model)
    c = wetted_radius_geom(s, R_head)
    return (2.0 / 3.0) * rho_w * (kappa * c) ** 3


def d_added_mass_ds(
    s: ArrayLike,
    R_head: float,
    rho_w: float,
    model: ImpactModel = "wagner",
) -> NDArray[np.float64]:
    """`dm_a/ds = 2 κ³ ρ_w c_geom (R − s)`（impact.md §4.5 推导）。

    解析导数，供峰值减速度计算使用。
    """
    kappa = _kappa(model)
    c = wetted_radius_geom(s, R_head)
    s_arr = np.asarray(s, dtype=np.float64)
    return 2.0 * (kappa**3) * rho_w * c * (R_head - s_arr)


# ---------------------------------------------------------------------
# 核心解析解：V(s)
# ---------------------------------------------------------------------

def velocity_of_penetration(
    s: ArrayLike,
    V_imp: float,
    bird: BirdMorphology = GANNET,
    fluid: FluidProperties = WATER,
    model: ImpactModel = "wagner",
) -> NDArray[np.float64]:
    """`V(s) = V_imp · m_b / (m_b + m_a(s))`（impact.md 式 4.2）。

    由动量守恒 (B9) 得到的纯解析解。

    Parameters
    ----------
    s : array_like
        侵入深度 (m)，`0 ≤ s ≤ R_head`。
    V_imp : float
        入水瞬时速度 (m s⁻¹)，来自第一章 `aerial.impact_velocity_from_height`。
    bird : BirdMorphology
        鸟体参数；默认 GANNET。
    fluid : FluidProperties
        水的物性；默认 WATER。
    model : "von_karman" | "wagner"

    Returns
    -------
    ndarray of float64
        瞬时速度 V(s)。
    """
    m_a = added_mass(s, bird.R_head, fluid.rho, model=model)
    return V_imp * bird.m_body / (bird.m_body + m_a)


def deceleration_of_penetration(
    s: ArrayLike,
    V_imp: float,
    bird: BirdMorphology = GANNET,
    fluid: FluidProperties = WATER,
    model: ImpactModel = "wagner",
) -> NDArray[np.float64]:
    """`|a(s)| = V² / (m_b + m_a) · dm_a/ds`（impact.md 式 4.4）。

    返回 **减速度的大小**（正数），单位 m s⁻²。
    """
    V = velocity_of_penetration(s, V_imp, bird, fluid, model=model)
    m_a = added_mass(s, bird.R_head, fluid.rho, model=model)
    dma = d_added_mass_ds(s, bird.R_head, fluid.rho, model=model)
    return V * V * dma / (bird.m_body + m_a)


# ---------------------------------------------------------------------
# 时间积分 t(s) —— 数值积分（quad）
# ---------------------------------------------------------------------

def time_of_penetration(
    s: float,
    V_imp: float,
    bird: BirdMorphology = GANNET,
    fluid: FluidProperties = WATER,
    model: ImpactModel = "wagner",
) -> float:
    """`t(s) = ∫₀^s ds'/V(s')`（impact.md 式 4.3）。

    用 `scipy.integrate.quad` 数值积分。积分核在 `s'=0` 处正则（V=V_imp）、
    在 `s'=R` 处也正则（V 有限），无需奇点处理。
    """
    if not (0.0 <= s <= bird.R_head):
        raise ValueError(f"s={s} 必须在 [0, R_head={bird.R_head}] 内。")

    def integrand(sp: float) -> float:
        return float(1.0 / velocity_of_penetration(sp, V_imp, bird, fluid, model=model))

    val, _err = quad(integrand, 0.0, s, epsabs=1e-12, epsrel=1e-10)
    return float(val)


# ---------------------------------------------------------------------
# 出口状态：交接给第三章
# ---------------------------------------------------------------------

@dataclass(frozen=True)
class ImpactExitState:
    """冲击瞬态结束时的完整状态。

    Attributes
    ----------
    V_exit : float
        `V(s = R_head)`，交给水下减速段作为初速度 (m s⁻¹)。
    s_exit : float
        `R_head`，冲击段终点的侵入深度 (m)。
    t_duration : float
        冲击瞬态总时长 (s)。
    a_peak : float
        峰值减速度 (m s⁻²)。
    s_at_peak : float
        峰值减速度对应的侵入深度 (m)。
    mass_loss_frac : float
        `1 − V_exit / V_imp`，速度损失比例。
    """

    V_exit: float
    s_exit: float
    t_duration: float
    a_peak: float
    s_at_peak: float
    mass_loss_frac: float


def impact_exit_state(
    V_imp: float,
    bird: BirdMorphology = GANNET,
    fluid: FluidProperties = WATER,
    model: ImpactModel = "wagner",
    n_samples: int = 2001,
) -> ImpactExitState:
    """求整个冲击瞬态的出口状态与峰值载荷。

    Parameters
    ----------
    V_imp : float
        入水瞬时速度 (m s⁻¹)。
    bird, fluid, model : 见 velocity_of_penetration。
    n_samples : int
        搜索峰值减速度时的侵入深度采样数。

    Returns
    -------
    ImpactExitState
    """
    R = bird.R_head
    s_grid = np.linspace(0.0, R, n_samples)

    a_grid = deceleration_of_penetration(s_grid, V_imp, bird, fluid, model=model)
    idx_peak = int(np.argmax(a_grid))

    V_exit = float(velocity_of_penetration(np.array([R]), V_imp, bird, fluid, model=model)[0])
    t_dur = time_of_penetration(R, V_imp, bird, fluid, model=model)

    return ImpactExitState(
        V_exit=V_exit,
        s_exit=R,
        t_duration=t_dur,
        a_peak=float(a_grid[idx_peak]),
        s_at_peak=float(s_grid[idx_peak]),
        mass_loss_frac=1.0 - V_exit / V_imp,
    )
