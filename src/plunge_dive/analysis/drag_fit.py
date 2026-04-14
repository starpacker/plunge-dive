"""从实测轨迹反推空中段"等效下落加速度"，与理论对照。

动机
----
空中段理论 (aerial.md §3) 给出

    V²(z) = V_t² + (V_0² − V_t²) · exp(−z/ℓ)                (4.3)

其中 z 是从释放点起的下落距离。对塘鹅默认参数，`ℓ ≈ 680 m`，而实测轨迹的
z 跨度只有 ~10 m。对 (4.3) 在 `z/ℓ ≪ 1` 一阶泰勒：

    V²(z) ≈ V_top² + 2·g_eff · Δz,     Δz = z − z_top

    g_eff ≡ g · (1 − V_mid² / V_t²)

换言之，在 ~10 m 的观测尺度上，阻力的**唯一**可观测痕迹就是"有效下落加
速度 `g_eff` 略小于 g"。同一事实在时间空间里写作

    z(t) ≈ z_0 + v_0·t − ½·g_eff·t²                        (*)

- `g_eff ≈ g`                          → 准自由落体，阻力可忽略
- `g_eff < g − O(0.3 m s⁻²)`           → 阻力系数显著高于 0.30 默认值
- `g_eff > g`                          → 鸟在主动扑翼 / 俯冲加速（非重力能量注入）

拟合策略
--------
CSV 的 `speed_mps` 列是按帧间位移 `/ dt` 计算的，对漏检/误检极度敏感
（典型表现：零速度帧与 30 m/s 帧交替）。我们不用它，而是直接对
`(time_to_impact, z_above_water)` 做二次多项式回归 (*), 用
`g_eff = −2·c₂`。因为位置是追踪器**直接**输出的量，相比速度少一次差分噪声
放大，拟合显著更稳。

假设与局限
-----------
- 要求轨迹至少有 N ≥ 6 个帧且 `z_above_water` 跨度 ≥ 3 m；
- 忽略风速（aerial.md A2），若风速 ≳ 5 m/s 误差会进入 `g_eff`；
- 假设鸟体正面阻力系数不随姿态改变（A7）——任何收翼/张翼会被当作
  "g_eff 突变"；
- `V_mid` 只需落在观测区间中部即可（一阶泰勒系数是 O(V²/V_t²)）。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np
from numpy.typing import NDArray

from plunge_dive.io.constants import AIR, G, GANNET, BirdMorphology, FluidProperties
from plunge_dive.io.tracks import DiveTrack
from plunge_dive.theory.aerial import aerial_scales
from plunge_dive.tracking.kinematics import smooth_track_kinematics


# ---------------------------------------------------------------------
# 单条轨迹的拟合结果
# ---------------------------------------------------------------------

@dataclass(frozen=True)
class DragFitResult:
    """位置轨迹 `z(t)` 二次拟合的全部统计量。

    Attributes
    ----------
    source : str
        原始 CSV 的绝对路径。
    n_points : int
        参与回归的帧数。
    z_span : float
        `z_above_water` 的最大–最小跨度 (m)。
    t_span : float
        `time_to_impact` 的观测跨度 (s)。
    V_mid : float
        拟合曲线在时间中点处的 `|dz/dt|` (m/s)，作为代表速度。
    g_eff : float
        拟合得到的等效下落加速度 (m s⁻²)，等于 −2·c₂（z 向上为正）。
    g_eff_se : float
        `g_eff` 的 1σ 标准误（OLS 残差传播）。
    g_eff_theory : float
        把 `V_mid` 代入 aerial.md 一阶泰勒得到的理论预测。
    r_squared : float
        二次拟合的 R²。
    valid : bool
        `n_points ≥ min_points` 且 `z_span ≥ min_z_span` 才视作有效。
    reason : str
        若 `valid = False` 给出原因，否则为空。
    """

    source: str
    n_points: int
    z_span: float
    t_span: float
    V_mid: float
    g_eff: float
    g_eff_se: float
    g_eff_theory: float
    r_squared: float
    valid: bool
    reason: str = ""


# ---------------------------------------------------------------------
# 纯计算 kernel
# ---------------------------------------------------------------------

def _quadratic_fit_z_of_t(
    t: NDArray[np.float64],
    z: NDArray[np.float64],
) -> tuple[float, float, float, float, float, float, float]:
    """对 `z(t) = z0 + v0·t + ½·c2·t²` 做 OLS。

    Returns
    -------
    (c2, v0, c2_se, V_mid, r_squared, a0, t_mid)
        `c2` 是二次项系数；`V_mid = |v0 + c2·t_mid|` 是曲线在观测时间中点
        的速度估计；`a0, t_mid` 让调用者可以在任意 t 重建预测曲线。
    """
    # 为了稳定性，把 t 居中到区间中点
    t_mid = 0.5 * (t.max() + t.min())
    tc = t - t_mid
    # np.polyfit 返回按幂次降序的系数：[a2, a1, a0]，其中 z = a2·tc² + a1·tc + a0
    coeffs, cov = np.polyfit(tc, z, 2, cov=True)
    a2, a1, a0 = float(coeffs[0]), float(coeffs[1]), float(coeffs[2])
    # z = a0 + a1·tc + a2·tc² → c2 = 2·a2，v0_at_tmid = a1
    c2 = 2.0 * a2
    c2_se = 2.0 * float(np.sqrt(cov[0, 0]))
    V_mid = abs(a1)

    z_pred = a2 * tc * tc + a1 * tc + a0
    ss_res = float(np.sum((z - z_pred) ** 2))
    ss_tot = float(np.sum((z - np.mean(z)) ** 2))
    r_squared = 1.0 - ss_res / ss_tot if ss_tot > 0.0 else float("nan")

    return c2, a1, c2_se, V_mid, r_squared, a0, t_mid


def _theory_g_eff(
    V_mid: float,
    bird: BirdMorphology = GANNET,
    fluid: FluidProperties = AIR,
    g: float = G,
) -> float:
    """`g_eff_theory = g · (1 − V_mid² / V_t²)` (aerial.md 一阶泰勒)。"""
    sc = aerial_scales(bird=bird, fluid=fluid, g=g)
    return g * (1.0 - (V_mid * V_mid) / (sc.V_t * sc.V_t))


# ---------------------------------------------------------------------
# 对外接口
# ---------------------------------------------------------------------

def fit_drag_from_track(
    track: DiveTrack,
    *,
    bird: BirdMorphology = GANNET,
    fluid: FluidProperties = AIR,
    g: float = G,
    min_points: int = 6,
    min_z_span: float = 3.0,
    smooth: bool = False,
    sg_window: int = 9,
    sg_polyorder: int = 3,
) -> DragFitResult:
    """对一条 `DiveTrack` 做 `z(t)` 二次回归并与理论对照。

    Parameters
    ----------
    track : DiveTrack
        已规范化的轨迹。
    min_points, min_z_span :
        判定是否"可用"的下限。短片段噪声占主导，一律弃用。
    smooth :
        若为 True，先用 `smooth_track_kinematics` 对位置做 Savitzky–Golay
        平滑，再对 `z_smooth(t)` 做二次拟合；同时 `V_mid` 取 SG 解析导数
        在观测中点的值。对单帧跳变敏感的短轨迹明显更稳健；但注意 SG
        使残差相关，OLS 方差公式略乐观，此时 `g_eff_se` 只能当量级参考。
    sg_window, sg_polyorder :
        透传给 `smooth_track_kinematics`；仅 `smooth=True` 时起作用。

    Returns
    -------
    DragFitResult
    """
    z_raw = track.z_above_water.astype(np.float64, copy=False)
    t = track.time_to_impact.astype(np.float64, copy=False)
    n = int(len(z_raw))
    # 用于资格判定与 r² 的 "原始 z" 始终是未平滑的：我们要看拟合
    # 相对测量数据的解释力，而不是相对自己的平滑版本。
    z = z_raw
    z_span = float(z.max() - z.min())
    t_span = float(t.max() - t.min())

    if n < min_points or z_span < min_z_span:
        # 没有可靠拟合，但仍给一个"体面"的代表速度
        V_mid = z_span / t_span if t_span > 0.0 else float("nan")
        g_th = _theory_g_eff(V_mid, bird=bird, fluid=fluid, g=g) if np.isfinite(V_mid) else float("nan")
        return DragFitResult(
            source=track.source, n_points=n, z_span=z_span, t_span=t_span,
            V_mid=V_mid,
            g_eff=float("nan"), g_eff_se=float("nan"),
            g_eff_theory=g_th, r_squared=float("nan"),
            valid=False,
            reason=(
                f"n={n}<{min_points}" if n < min_points
                else f"z_span={z_span:.2f}m<{min_z_span}m"
            ),
        )

    if smooth and n >= max(5, sg_polyorder + 2):
        k = smooth_track_kinematics(track, window=sg_window, polyorder=sg_polyorder)
        c2, v0, c2_se, V_mid, _, a0, t_mid_val = _quadratic_fit_z_of_t(t, k.z_smooth)
        # 相对**原始** z 重新计算 r²：我们要看拟合对测量数据的解释力，
        # 不是对自己的平滑版本。
        tc = t - t_mid_val
        z_pred_raw = a0 + v0 * tc + 0.5 * c2 * tc * tc
        ss_res = float(np.sum((z_raw - z_pred_raw) ** 2))
        ss_tot = float(np.sum((z_raw - np.mean(z_raw)) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0.0 else float("nan")
    else:
        c2, v0, c2_se, V_mid, r2, _, _ = _quadratic_fit_z_of_t(t, z)
    # z 向上为正，重力使 c2 < 0；取 −c2 得到下落加速度的符号
    g_eff = -c2
    g_eff_se = c2_se
    g_th = _theory_g_eff(V_mid, bird=bird, fluid=fluid, g=g)

    return DragFitResult(
        source=track.source, n_points=n, z_span=z_span, t_span=t_span,
        V_mid=V_mid,
        g_eff=g_eff, g_eff_se=g_eff_se,
        g_eff_theory=g_th, r_squared=r2,
        valid=True,
    )


def fit_drag_for_all(
    tracks: Iterable[DiveTrack],
    **kwargs: object,
) -> list[DragFitResult]:
    """批量处理，按 CSV 顺序返回结果。"""
    return [fit_drag_from_track(t, **kwargs) for t in tracks]  # type: ignore[arg-type]
