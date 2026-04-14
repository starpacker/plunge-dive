"""轨迹 CSV 读取与标准化。

每个 `bird_speed_YYYYMMDD_hhmmss.csv` 保存一次塘鹅入水俯冲的视频轨迹：
帧号、像素坐标、帧间位移、瞬时速度等。本模块把原始 CSV 规范化成统一的
`DiveTrack` 结构，供可视化和理论比对使用。

关键约定（与 legacy `plot.py` 保持一致）：
- 时间零点 `t = 0` 定为轨迹最后一帧，视为入水时刻。`time_to_impact` 在冲击
  前为负、在冲击后为 0。
- 高度 `z_above_water` 向上为正、水面为 0。用最后一帧的像素 Y 作为水面
  的像素 Y；像素到米的比例尺来自 CSV 中 `dist_m / dist_px` 的均值。
- 速度 `speed_mps` 是 CSV 里已有的 Savitzky–Golay 平滑前原速度；额外给出
  `speed_smooth` 做窗口 15 的 S–G 滤波（与 legacy 一致）。若点数不足 4 则
  直接复用原速度。

本模块只做读和最小清洗，不做任何理论推断或单位换算假设。
"""

from __future__ import annotations

import glob
import os
from dataclasses import dataclass

import numpy as np
import pandas as pd
from numpy.typing import NDArray


@dataclass(frozen=True)
class DiveTrack:
    """一次俯冲的规范化轨迹。

    所有数组同长，按帧顺序排列（最后一帧为入水瞬间）。

    Attributes
    ----------
    source : str
        原始 CSV 的绝对路径（便于溯源）。
    n_frames : int
        帧数。
    scale_m_per_px : float
        像素到米的比例尺，取自 `dist_m / dist_px` 的均值。若 CSV 没有有效
        的 `dist_px`，为 `nan`。
    time_to_impact : NDArray[float64]
        `t - t_impact` (s)，在入水前 ≤ 0；最后一个值恒为 0。
    x_rel : NDArray[float64]
        相对入水点的水平位置 (m)，向右为正。
    z_above_water : NDArray[float64]
        水面以上高度 (m)，向上为正；最后一个值恒为 0。
    speed_raw : NDArray[float64]
        CSV 中 `speed_mps` 原始值 (m/s)。
    speed_smooth : NDArray[float64]
        长度 15 的三阶 Savitzky–Golay 平滑 (m/s)；窗口被帧数截断到奇数。
    """

    source: str
    n_frames: int
    scale_m_per_px: float
    time_to_impact: NDArray[np.float64]
    x_rel: NDArray[np.float64]
    z_above_water: NDArray[np.float64]
    speed_raw: NDArray[np.float64]
    speed_smooth: NDArray[np.float64]

    @property
    def V_imp_observed(self) -> float:
        """最后一帧平滑后的速度，作为观测到的入水速度估计 (m/s)。"""
        return float(self.speed_smooth[-1])


def _savgol_like_legacy(speed: NDArray[np.float64], window: int = 15) -> NDArray[np.float64]:
    from scipy.signal import savgol_filter

    n = len(speed)
    w = min(window, n)
    if w % 2 == 0:
        w -= 1
    if w <= 3:
        return speed.astype(np.float64, copy=True)
    return savgol_filter(speed, w, 3)


def load_dive_track(path: str) -> DiveTrack:
    """读取一份 `bird_speed_*.csv` 并返回 `DiveTrack`。

    Parameters
    ----------
    path : str
        CSV 文件路径。

    Returns
    -------
    DiveTrack
    """
    df = pd.read_csv(path)

    # 时间：`dt` 列是每帧的采样间隔，cumsum 得到从 0 起的绝对时间
    raw_time = df["dt"].fillna(0.0).cumsum().to_numpy(dtype=np.float64)
    t_impact = float(raw_time[-1])
    time_to_impact = raw_time - t_impact

    # 像素到米的比例尺
    dist_m = df["dist_m"].to_numpy(dtype=np.float64)
    dist_px = df["dist_px"].to_numpy(dtype=np.float64)
    mask = np.isfinite(dist_m) & np.isfinite(dist_px) & (dist_px > 0.0)
    scale = float(np.nanmean(dist_m[mask] / dist_px[mask])) if mask.any() else float("nan")

    x_px = df["X"].to_numpy(dtype=np.float64)
    y_px = df["Y"].to_numpy(dtype=np.float64)
    impact_x_px = float(x_px[-1])
    impact_y_px = float(y_px[-1])

    # 图像 y 轴向下为正，所以高度 = (impact_y - y) * scale
    x_rel = (x_px - impact_x_px) * scale
    z_above_water = (impact_y_px - y_px) * scale

    speed_raw = df["speed_mps"].to_numpy(dtype=np.float64)
    speed_smooth = _savgol_like_legacy(speed_raw)

    return DiveTrack(
        source=os.path.abspath(path),
        n_frames=len(df),
        scale_m_per_px=scale,
        time_to_impact=time_to_impact,
        x_rel=x_rel,
        z_above_water=z_above_water,
        speed_raw=speed_raw,
        speed_smooth=speed_smooth,
    )


def load_all_tracks(directory: str, pattern: str = "bird_speed_*.csv") -> list[DiveTrack]:
    """加载一个目录下的所有轨迹 CSV。

    按文件名字典序排序（时间戳自然排序）。

    Parameters
    ----------
    directory : str
        含 CSV 的目录。
    pattern : str
        glob 模式，默认 `bird_speed_*.csv`。

    Returns
    -------
    list[DiveTrack]
    """
    files = sorted(glob.glob(os.path.join(directory, pattern)))
    return [load_dive_track(f) for f in files]
