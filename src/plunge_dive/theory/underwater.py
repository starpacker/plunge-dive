"""水下减速段 (Underwater Deceleration) 解析解。

完整推导见 [`docs/theory/underwater.md`](../../../docs/theory/underwater.md)。
符号与 [`docs/notation.md`](../../../docs/notation.md) 严格一致。
公式编号来自 underwater.md 的对应章节。

假设清单：underwater.md §2 的 C1–C8，继承 aerial.md 的 A1–A8 与 impact.md 的 B1–B9。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

from plunge_dive.io.constants import (
    G,
    GANNET,
    WATER,
    BirdMorphology,
    FluidProperties,
)


Mode = Literal["buoyant", "dense", "neutral"]
"""水下动力学的三种模式 (underwater.md §3.2)。"""


# ---------------------------------------------------------------------
# 特征量
# ---------------------------------------------------------------------

@dataclass(frozen=True)
class UnderwaterScales:
    """水下段的特征量与派生常数（underwater.md §3, §4）。

    Attributes
    ----------
    M : float
        有效质量 `M = m_b + m_a = m_b (1 + C_m · ρ_w / ρ_body)` (kg)。
    D : float
        阻力线性系数 `D = (1/2) ρ_w C_d,u A_u` (kg m⁻¹)。
    f_net : float
        净静力 `(m_b − ρ_w V_bird) g` (N)。正 = 向下（沉），负 = 向上（浮）。
    V_tu_sq : float
        "终速度平方" `V_{t,u}² = f_net / D` (m² s⁻²)。可为负。
    ell_u : float
        弹道特征长度 `ℓ_u = M/(2D)` (m)。
    mode : "buoyant" | "dense" | "neutral"
        动力学模式。
    """

    M: float
    D: float
    f_net: float
    V_tu_sq: float
    ell_u: float
    mode: Mode


def underwater_scales(
    bird: BirdMorphology = GANNET,
    fluid: FluidProperties = WATER,
    g: float = G,
) -> UnderwaterScales:
    """返回水下段的完整特征量集合。

    Parameters
    ----------
    bird : BirdMorphology
        必须含 `rho_body`, `Cd_under`, `Cm_under`, `A_under` 字段。
    fluid : FluidProperties
        水的物性（默认 WATER）。
    g : float
        重力加速度 (m s⁻²)。

    Returns
    -------
    UnderwaterScales
    """
    V_bird = bird.V_body
    m_a = bird.Cm_under * fluid.rho * V_bird
    M = bird.m_body + m_a
    D = 0.5 * fluid.rho * bird.Cd_under * bird.A_under
    f_net = (bird.m_body - fluid.rho * V_bird) * g
    V_tu_sq = f_net / D
    ell_u = M / (2.0 * D)

    if f_net < 0.0:
        mode: Mode = "buoyant"
    elif f_net > 0.0:
        mode = "dense"
    else:
        mode = "neutral"

    return UnderwaterScales(
        M=M,
        D=D,
        f_net=f_net,
        V_tu_sq=V_tu_sq,
        ell_u=ell_u,
        mode=mode,
    )


# ---------------------------------------------------------------------
# V(z) —— 统一解析解 (4.1)
# ---------------------------------------------------------------------

def velocity_squared_of_depth(
    z: ArrayLike,
    V_0: float,
    scales: UnderwaterScales,
) -> NDArray[np.float64]:
    """`V²(z) = V_{t,u}² + (V_0² − V_{t,u}²) · exp(−z/ℓ_u)`（式 4.1）。

    返回平方速度，允许负值；调用方负责判断是否物理（V² < 0 意味着此深度
    不可达）。

    Parameters
    ----------
    z : array_like
        距水下段起点的深度 (m)。`z ≥ 0`。
    V_0 : float
        水下段入口速度 (m s⁻¹)，通常 = `impact_exit_state.V_exit`。
    scales : UnderwaterScales
    """
    z_arr = np.asarray(z, dtype=np.float64)
    return scales.V_tu_sq + (V_0 * V_0 - scales.V_tu_sq) * np.exp(-z_arr / scales.ell_u)


def velocity_of_depth(
    z: ArrayLike,
    V_0: float,
    scales: UnderwaterScales,
) -> NDArray[np.float64]:
    """`V(z) = √V²(z)`，超出 stop depth 的位置返回 NaN。"""
    v2 = velocity_squared_of_depth(z, V_0, scales)
    out = np.full_like(v2, np.nan)
    physical = v2 >= 0.0
    out[physical] = np.sqrt(v2[physical])
    return out


# ---------------------------------------------------------------------
# 最大深度 / 最大时间
# ---------------------------------------------------------------------

def stop_depth(V_0: float, scales: UnderwaterScales) -> float:
    """最大下潜深度 `z_stop`（underwater.md 式 4.2）。

    仅对浮力主导 (`mode='buoyant'`) 有限。对 `dense` 模式，若
    `V_0 ≤ V_{t,u}`，鸟会继续下潜，此函数返回 `+inf`。中性模式也返回 `+inf`。

    Parameters
    ----------
    V_0 : float
        水下段入口速度 (m s⁻¹)，要求 `> 0`。
    scales : UnderwaterScales
    """
    if V_0 <= 0.0:
        raise ValueError(f"V_0={V_0} 必须为正（向下）。中性/浮力模式下 V_0=0 在 z=0 处即已停止。")
    if scales.mode == "buoyant":
        return scales.ell_u * np.log(1.0 + V_0 * V_0 / (-scales.V_tu_sq))
    if scales.mode == "dense":
        # f_net > 0：若 V_0 > V_tu 也会减速到 V_tu 但不会停，返回 inf
        V_tu = float(np.sqrt(scales.V_tu_sq))
        if V_0 <= V_tu:
            return float("inf")  # 鸟会加速，永不停
        # 若 V_0 > V_tu，会渐近到 V_tu 但仍在下沉
        return float("inf")
    # neutral
    return float("inf")


def stop_time(V_0: float, scales: UnderwaterScales) -> float:
    """到达 `V = 0` 所需时间 `t_stop`。仅浮力模式有限，其他返回 inf。

    浮力模式：`t_stop = Ω⁻¹ · arctan(V_0/V_b)`（underwater.md 式 5.2），
    其中 `V_b = √|V_{t,u}²|`，`Ω = D V_b / M`。
    """
    if V_0 <= 0.0:
        raise ValueError(f"V_0={V_0} 必须为正。")
    if scales.mode != "buoyant":
        return float("inf")
    V_b = float(np.sqrt(-scales.V_tu_sq))
    Omega = scales.D * V_b / scales.M
    return float(np.arctan(V_0 / V_b) / Omega)


# ---------------------------------------------------------------------
# V(t) —— 按模式派发
# ---------------------------------------------------------------------

def velocity_of_time(
    t: ArrayLike,
    V_0: float,
    scales: UnderwaterScales,
) -> NDArray[np.float64]:
    """`V(t)` 按模式派发 (underwater.md §5)。

    - buoyant: tan 解 (5.1)，超过 t_stop 后返回 0
    - dense:   tanh/coth 解 (5.3)
    - neutral: 1/(1 + t/τ) 解 (5.4)
    """
    if V_0 <= 0.0:
        raise ValueError(f"V_0={V_0} 必须为正。")
    t_arr = np.asarray(t, dtype=np.float64)

    if scales.mode == "buoyant":
        V_b = float(np.sqrt(-scales.V_tu_sq))
        Omega = scales.D * V_b / scales.M
        phi0 = np.arctan(V_0 / V_b)
        phi = phi0 - Omega * t_arr
        V = V_b * np.tan(phi)
        # t > t_stop 后物理上鸟开始上浮；本章只负责下潜段，超出部分强制 0
        return np.where(phi > 0.0, V, 0.0)

    if scales.mode == "dense":
        V_tu = float(np.sqrt(scales.V_tu_sq))
        tau_u = scales.M / (scales.D * V_tu)
        if V_0 < V_tu:
            arg = t_arr / tau_u + np.arctanh(V_0 / V_tu)
            return V_tu * np.tanh(arg)
        if V_0 > V_tu:
            # 从上方收敛：用 coth 形式，等价于 V_tu · coth(t/τ + arccoth(V_0/V_tu))
            arg = t_arr / tau_u + 0.5 * np.log((V_0 + V_tu) / (V_0 - V_tu))
            return V_tu / np.tanh(arg)
        return np.full_like(t_arr, V_tu)

    # neutral
    tau_n = scales.M / (scales.D * V_0)
    return V_0 / (1.0 + t_arr / tau_n)


# ---------------------------------------------------------------------
# 便捷衔接接口
# ---------------------------------------------------------------------

@dataclass(frozen=True)
class UnderwaterSolution:
    """打包所有常用结果，便于可视化层一次拿齐。"""

    scales: UnderwaterScales
    V_0: float
    z_stop: float
    t_stop: float


def solve_underwater(
    V_0: float,
    bird: BirdMorphology = GANNET,
    fluid: FluidProperties = WATER,
    g: float = G,
) -> UnderwaterSolution:
    """入口便捷函数：给定入口速度 V_0，返回特征量与停止位置/时间。"""
    sc = underwater_scales(bird=bird, fluid=fluid, g=g)
    return UnderwaterSolution(
        scales=sc,
        V_0=V_0,
        z_stop=stop_depth(V_0, sc),
        t_stop=stop_time(V_0, sc),
    )
