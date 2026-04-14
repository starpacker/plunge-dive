**Figure: Observed aerial trajectories of plunge-diving gannets.**

Individual dives reconstructed from `data/raw/tracks/bird_speed_*.csv`
(N = 9; frames ≈ 4–19). Horizontal and vertical axes are both in meters
relative to the impact point, using the per-video
`dist_m / dist_px` scale recorded in each CSV. The light-blue band marks
the water surface at $z = 0$; the red cross is the impact point.

Only two tracks cover the full descent (height ≈ 13 m); the remaining
tracks are short fragments near the water surface, and should be used
only for end-state statistics (e.g. impact velocity) rather than for
shape comparison against the aerial theory.

**Error budget.**

| 误差来源 | 类型 | 量级 |
|----------|------|------|
| 像素–米标定 (`dist_m/dist_px`) | 测量 | ±5 %（手动选取参考物长度） |
| 追踪器定位抖动 | 测量 | ±1–2 px → ±0.01–0.10 m（取决于标定比例） |
| 帧率时间分辨率 (24 fps) | 测量 | Δt = 42 ms；短轨迹 (N ≤ 5) 的入水时刻不确定度 ±0.5 帧 ≈ ±21 ms |
| 刚体轴对称假设 (A1) | 建模 | 姿态引起的质心偏移 ~0.01 m；短尺度不显著 |
| 无风假设 (A6) | 建模 | 5 m s⁻¹ 侧风对 x 偏移 ~0.2 m / s → 轨迹形状误差 O(10 %) |
| 数值离散 | — | 无：轨迹为原始像素坐标经标定，无插值或网格化 |

Source: `scripts/plot_observed_vs_theory.py::plot_aerial_trajectories`.
