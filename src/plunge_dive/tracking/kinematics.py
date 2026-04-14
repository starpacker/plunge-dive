"""从追踪到的位置序列反推**干净的** `V(t)` 与 `a(t)`。

为什么不用 CSV 里的 `speed_mps`？
------------------------------------
原始 `speed_mps` 按帧间像素位移 `/ dt` 计算。追踪器偶尔会丢帧或把点
锁到邻近的噪声 blob 上，造成"零速度帧与 30 m s⁻¹ 帧交替"的病态。对一
阶差分做 Savitzky–Golay 只是把噪声平均掉，不能恢复真实速度。

正确做法（Winter, *Biomechanics and Motor Control of Human Movement*,
4th ed., 第 3 章）：对**位置**做 Savitzky–Golay 拟合，然后**解析地**
对多项式求一阶 / 二阶导，得到速度和加速度。这样：

- 对均匀采样网格上的三阶 SG 滤波，等价于在每个点附近做局部三次最小二
  乘拟合，再用多项式的导数取值；
- 相比"先差分再平滑"，这里只用一次 OLS，不会把高频噪声放大两次；
- 误差是多项式 + 噪声方差的显式函数，可控。

这个模块只做这件事，保持纯函数风格，不依赖任何 BirdMorphology / 理论。
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.signal import savgol_filter

from plunge_dive.io.tracks import DiveTrack


@dataclass(frozen=True)
class DiveKinematics:
    """位置平滑 + 解析求导后的运动学快照。

    所有数组与输入 `DiveTrack` 同长、同顺序。

    Attributes
    ----------
    t : NDArray[float64]
        与输入 `time_to_impact` 相同 (s)。
    z : NDArray[float64]
        原始高度 (m)，原样带出用于对比。
    z_smooth : NDArray[float64]
        SG 平滑后的高度 (m)。
    V : NDArray[float64]
        `−dz/dt` (m s⁻¹)，向下为正的速度——这是本项目里"descent speed"
        的约定（高度向上为正，速度符号取相反）。
    a : NDArray[float64]
        `−d²z/dt²` (m s⁻²)，向下为正的加速度；自由落体下应 ≈ g。
    window : int
        实际使用的 SG 窗口（已夹到奇数并 ≤ n_frames）。
    polyorder : int
        SG 多项式阶数。
    """

    t: NDArray[np.float64]
    z: NDArray[np.float64]
    z_smooth: NDArray[np.float64]
    V: NDArray[np.float64]
    a: NDArray[np.float64]
    window: int
    polyorder: int


def _effective_window(n: int, requested: int) -> int:
    """把用户请求的窗口夹到 `[polyorder+2, n]` 并保证奇数。"""
    w = min(requested, n)
    if w % 2 == 0:
        w -= 1
    return max(w, 5)  # 5 是支持 polyorder=3 + 解析二阶导的最小奇窗


def smooth_track_kinematics(
    track: DiveTrack,
    window: int = 9,
    polyorder: int = 3,
) -> DiveKinematics:
    """对一条 `DiveTrack` 的高度序列做 SG 平滑并解析求导。

    要求采样间隔近似均匀（本项目视频都是 24 fps）。非均匀采样时结果
    仍可用但精度下降。

    Parameters
    ----------
    track : DiveTrack
    window : int
        Savitzky–Golay 窗口长度。被自动夹到 ≤ `n_frames` 的奇数。默认 9
        对 24 fps 数据对应 ~0.38 s 的局部拟合，经验上足以吃掉 1 像素抖动。
    polyorder : int
        局部拟合的多项式阶数。默认 3，对应 z(t) 的"局部三次"近似；能够
        在自由落体区 (~二次) 与变化更快的姿态调整区同时给出合理估计。

    Returns
    -------
    DiveKinematics
    """
    if polyorder < 2:
        raise ValueError(f"polyorder={polyorder} 必须 ≥ 2 才能算二阶导。")
    if track.n_frames < 5:
        raise ValueError(
            f"n_frames={track.n_frames} 太少，无法做 SG 平滑。"
            " 至少需要 5 帧；太短的轨迹请直接跳过。"
        )

    t = track.time_to_impact.astype(np.float64, copy=False)
    z = track.z_above_water.astype(np.float64, copy=False)

    # 采样间隔：用中位数 dt 消除偶发的不均匀
    dts = np.diff(t)
    dt = float(np.median(dts))
    if not np.isfinite(dt) or dt <= 0.0:
        raise ValueError("time_to_impact 不单调或含非有限值。")

    w = _effective_window(track.n_frames, window)
    po = min(polyorder, w - 2)

    z_smooth = savgol_filter(z, w, po, deriv=0, delta=dt, mode="interp")
    dz_dt = savgol_filter(z, w, po, deriv=1, delta=dt, mode="interp")
    d2z_dt2 = savgol_filter(z, w, po, deriv=2, delta=dt, mode="interp")

    # "descent speed" 约定：z 向上为正 → 向下速度 = −dz/dt
    V = -dz_dt
    a = -d2z_dt2

    return DiveKinematics(
        t=t, z=z, z_smooth=z_smooth, V=V, a=a,
        window=w, polyorder=po,
    )
