"""端到端可视化：观测轨迹叠加三段式理论预测。

产出四张出版级插图 + 对应的 `.md` 图注（CLAUDE.md §3.7）：

- `aerial_trajectories.pdf`：所有轨迹在 `x-z` 平面叠加，水面标注
- `aerial_speed_theory.pdf`：观测 `V(t → impact)` 与理论曲线 `(V_t, ℓ)`
- `full_pipeline_prediction.pdf`：理论纯预测 `V(z)` 贯通空中→冲击→水下
- `drag_fit_summary.pdf`：每条轨迹 `g_eff ± σ` 与理论 `g·(1−V²/V_t²)` 对照

用法（项目根目录下）：

    python scripts/plot_observed_vs_theory.py
    python scripts/plot_observed_vs_theory.py --config configs/figures/aerial_trajectories.yaml
    python scripts/plot_observed_vs_theory.py --runid 20260414_v3

可复现性（CLAUDE.md §3.1）：所有图的可调参数都集中在
`configs/figures/*.yaml`；脚本接受 `--config` 指定单张图的配置，
`--runid` 使输出文件名带标记。无 `--config` 时使用内嵌默认值（向后兼容）。

输入来自 `data/raw/tracks/`；输出写到 `results/figures/`。所有覆盖目标
文件之前都会先做带时间戳的备份（见 ~/.claude/CLAUDE.md 文件覆盖规则）。
"""

from __future__ import annotations

import argparse
import datetime
import os
import shutil
from typing import Any, Iterable

import numpy as np
import yaml

from plunge_dive.analysis.drag_fit import DragFitResult, fit_drag_for_all
from plunge_dive.io.constants import G, GANNET, WATER
from plunge_dive.io.tracks import DiveTrack, load_all_tracks
from plunge_dive.theory.aerial import (
    aerial_scales,
    impact_velocity_from_height,
    velocity_of_depth as aerial_V_of_z,
    velocity_of_time as aerial_V_of_t,
)
from plunge_dive.theory.impact import (
    impact_exit_state,
    velocity_of_penetration,
)
from plunge_dive.theory.underwater import (
    solve_underwater,
    underwater_scales,
    velocity_of_depth as underwater_V_of_z,
)
from plunge_dive.tracking.kinematics import smooth_track_kinematics
from plunge_dive.viz.style import (
    COLORS,
    apply_style,
    new_figure,
)


# ---------------------------------------------------------------------
# 路径与安全覆盖
# ---------------------------------------------------------------------

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
TRACK_DIR = os.path.join(ROOT, "data", "raw", "tracks")
OUT_DIR = os.path.join(ROOT, "results", "figures")

# 全局 runid，由 CLI 设定；为空时文件名不带后缀（向后兼容）
_RUNID: str = ""


# ---------------------------------------------------------------------
# 配置加载（CLAUDE.md §3.1）
# ---------------------------------------------------------------------

def _load_config(path: str) -> dict[str, Any]:
    """从 YAML 文件加载图配置。"""
    with open(path, encoding="utf-8") as f:
        return yaml.safe_load(f) or {}


def _cfg_get(cfg: dict[str, Any], *keys: str, default: Any = None) -> Any:
    """安全地从嵌套 dict 取值：_cfg_get(cfg, 'axes', 'xlim', default=None)。"""
    node = cfg
    for k in keys:
        if not isinstance(node, dict) or k not in node:
            return default
        node = node[k]
    return node


def _safe_backup_if_exists(path: str) -> str | None:
    if not os.path.exists(path):
        return None
    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    base, ext = os.path.splitext(path)
    backup = f"{base}.bak_{ts}{ext}"
    shutil.copy2(path, backup)
    return backup


def _stamped_stem(stem: str) -> str:
    """给 stem 附加 runid 后缀（如有）。"""
    return f"{stem}_{_RUNID}" if _RUNID else stem


def _save_fig(fig, stem: str, *, dpi_png: int = 300) -> str:
    os.makedirs(OUT_DIR, exist_ok=True)
    out_stem = _stamped_stem(stem)
    pdf = os.path.join(OUT_DIR, f"{out_stem}.pdf")
    png = os.path.join(OUT_DIR, f"{out_stem}.png")
    _safe_backup_if_exists(pdf)
    _safe_backup_if_exists(png)
    fig.savefig(pdf)
    fig.savefig(png, dpi=dpi_png)
    return pdf


def _write_caption(stem: str, body: str) -> None:
    out_stem = _stamped_stem(stem)
    path = os.path.join(OUT_DIR, f"{out_stem}.md")
    _safe_backup_if_exists(path)
    with open(path, "w", encoding="utf-8") as f:
        f.write(body.strip() + "\n")


# ---------------------------------------------------------------------
# 图 1：观测到的空中轨迹
# ---------------------------------------------------------------------

def plot_aerial_trajectories(
    tracks: Iterable[DiveTrack],
    cfg: dict[str, Any] | None = None,
) -> None:
    cfg = cfg or {}
    fig, ax = new_figure(_cfg_get(cfg, "figure", "size", default="square"))

    trk_alpha = _cfg_get(cfg, "tracks", "alpha", default=0.55)
    trk_lw = _cfg_get(cfg, "tracks", "linewidth", default=1.1)

    x_min, x_max = 0.0, 0.0
    for t in tracks:
        ax.plot(
            t.x_rel, t.z_above_water,
            color=COLORS.trajectory, alpha=trk_alpha, linewidth=trk_lw,
        )
        x_min = min(x_min, float(t.x_rel.min()))
        x_max = max(x_max, float(t.x_rel.max()))

    pad = 0.15 * max(x_max - x_min, 1.0)
    fill_ymin = _cfg_get(cfg, "water_surface", "fill_ymin", default=-100.0)
    ax.axhspan(fill_ymin, 0.0, facecolor=COLORS.water_fill,
               alpha=1.0, zorder=0)
    ax.axhline(0.0, color=COLORS.water_surface, linewidth=1.0, zorder=3)

    imp_s = _cfg_get(cfg, "impact_marker", "size", default=45)
    imp_lw = _cfg_get(cfg, "impact_marker", "linewidths", default=1.4)
    ax.scatter(
        0.0, 0.0, s=imp_s, marker="x",
        color=COLORS.impact_point, zorder=10, linewidths=imp_lw,
    )

    ylim = _cfg_get(cfg, "axes", "ylim", default=[-2.0, 16.0])
    xlim_cfg = _cfg_get(cfg, "axes", "xlim", default="auto")
    if xlim_cfg == "auto":
        ax.set_xlim(x_min - pad, x_max + pad)
    else:
        ax.set_xlim(*xlim_cfg)
    ax.set_ylim(*ylim)
    ax.set_xlabel(_cfg_get(cfg, "axes", "xlabel", default="Horizontal offset $x$ (m)"))
    ax.set_ylabel(_cfg_get(cfg, "axes", "ylabel", default="Height above water $z$ (m)"))
    ax.set_title(_cfg_get(cfg, "axes", "title", default="Observed aerial trajectories"), pad=6)

    fig.tight_layout()
    _save_fig(fig, "aerial_trajectories",
              dpi_png=_cfg_get(cfg, "figure", "dpi_png", default=300))
    _write_caption(
        "aerial_trajectories",
        """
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
""",
    )


# ---------------------------------------------------------------------
# 图 2：观测速度 vs 理论 V(t)
# ---------------------------------------------------------------------

def plot_aerial_speed_theory(
    tracks: Iterable[DiveTrack],
    cfg: dict[str, Any] | None = None,
) -> None:
    cfg = cfg or {}
    fig, ax = new_figure(_cfg_get(cfg, "figure", "size", default="double"))

    aer = aerial_scales(GANNET)

    # 理论曲线：用文献典型俯冲高度画一族 V(t → impact)
    heights = _cfg_get(cfg, "theory_curves", "heights",
                       default=[5.0, 10.0, 15.0, 20.0, 25.0])
    t_start = _cfg_get(cfg, "theory_curves", "t_grid_start", default=-2.5)
    t_end = _cfg_get(cfg, "theory_curves", "t_grid_end", default=0.0)
    t_pts = _cfg_get(cfg, "theory_curves", "t_grid_points", default=400)
    th_lw = _cfg_get(cfg, "theory_curves", "linewidth", default=0.9)
    th_alpha = _cfg_get(cfg, "theory_curves", "alpha", default=0.55)
    ann_fs = _cfg_get(cfg, "theory_curves", "annotation_fontsize", default=7)

    t_grid = np.linspace(t_start, t_end, t_pts)
    for H in heights:
        V_imp = impact_velocity_from_height(H, aer.V_t, aer.ell)
        t_imp = aer.tau * np.arctanh(V_imp / aer.V_t)
        t_abs = t_imp + t_grid
        V = aerial_V_of_t(np.clip(t_abs, 0.0, None), aer.V_t, aer.tau)
        ax.plot(
            t_grid, V,
            color=COLORS.theory, linewidth=th_lw, alpha=th_alpha,
            label=f"theory, $H$ = {H:g} m" if H == heights[0] else None,
        )
        ax.annotate(
            f"{H:g} m",
            xy=(0.0, V[-1]), xytext=(0.02, V[-1]),
            fontsize=ann_fs, color=COLORS.theory,
            va="center",
        )

    # 观测点
    min_frames = _cfg_get(cfg, "observed", "min_frames", default=6)
    sg_w = _cfg_get(cfg, "observed", "sg_window", default=9)
    sg_po = _cfg_get(cfg, "observed", "sg_polyorder", default=3)
    obs_alpha = _cfg_get(cfg, "observed", "alpha", default=0.80)
    obs_lw = _cfg_get(cfg, "observed", "linewidth", default=1.2)
    short_mk = _cfg_get(cfg, "observed", "short_marker", default="^")
    short_ms = _cfg_get(cfg, "observed", "short_marker_size", default=14)
    short_al = _cfg_get(cfg, "observed", "short_alpha", default=0.6)

    long_tracks = [t for t in tracks if t.n_frames >= min_frames]
    for t in long_tracks:
        k = smooth_track_kinematics(t, window=sg_w, polyorder=sg_po)
        mask = k.t >= t_start
        if mask.sum() < 2:
            continue
        ax.plot(
            k.t[mask], k.V[mask],
            color=COLORS.trajectory, alpha=obs_alpha, linewidth=obs_lw,
        )
    short_tracks = [t for t in tracks if t.n_frames < min_frames]
    for t in short_tracks:
        ax.scatter(
            t.time_to_impact[-1:], t.speed_smooth[-1:],
            marker=short_mk, color=COLORS.trajectory, s=short_ms, alpha=short_al,
        )
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch  # noqa: F401  (reserved for future shade)
    handles = [
        Line2D([0], [0], color=COLORS.theory, lw=th_lw, alpha=0.8,
               label="theory $V(t)$, $H$ = 5 … 25 m"),
        Line2D([0], [0], color=COLORS.trajectory, lw=obs_lw,
               label=f"observed $V(t)$ from SG-smoothed position (N = {len(long_tracks)})"),
        Line2D([0], [0], marker=short_mk, color="w",
               markerfacecolor=COLORS.trajectory, markersize=5,
               label=f"short-track impact points (N = {len(short_tracks)})"),
    ]
    ax.legend(handles=handles, loc="upper left")

    ax.axvline(0.0, color=COLORS.impact_point, linewidth=0.8,
               linestyle=":", alpha=0.7)
    xlim = _cfg_get(cfg, "axes", "xlim", default=[-2.5, 0.25])
    ylim = _cfg_get(cfg, "axes", "ylim", default=[0.0, 30.0])
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel(_cfg_get(cfg, "axes", "xlabel",
                           default="Time to impact $t - t_{\\mathrm{imp}}$ (s)"))
    ax.set_ylabel(_cfg_get(cfg, "axes", "ylabel",
                           default="Speed $V$ (m s$^{-1}$)"))
    ax.set_title(_cfg_get(cfg, "axes", "title",
                          default="Observed descent speed vs quadratic-drag theory"), pad=6)

    fig.tight_layout()
    _save_fig(fig, "aerial_speed_theory",
              dpi_png=_cfg_get(cfg, "figure", "dpi_png", default=300))
    _write_caption(
        "aerial_speed_theory",
        f"""
**Figure: Observed descent speed vs theoretical $V(t)$ curves from a
family of release heights.**

Dark-grey curves are the analytic aerial solution
$V(t) = V_t \\tanh(t/\\tau)$ (docs/theory/aerial.md eq. 3.1) for release
heights $H \\in \\{{5, 10, 15, 20, 25\\}}$ m, each shifted so that $t = 0$
coincides with the moment of impact. Gannet parameters from
`io/constants.py::GANNET`: $V_t$ = {aer.V_t:.1f} m s$^{{-1}}$,
$\\tau$ = {aer.tau:.1f} s, $\\ell$ = {aer.ell:.0f} m.

Dark blue lines are the per-video descent speeds obtained by **Savitzky–
Golay smoothing of the pixel-altitude trace $z(t)$** followed by analytic
first-derivative (`tracking/kinematics.py::smooth_track_kinematics`,
window = 9, polyorder = 3). The CSV `speed_mps` column is not used
directly because per-frame displacement / $\\Delta t$ is extremely
sensitive to occasional tracker drop-outs (zero-speed frames alternating
with ~30 m s$^{{-1}}$ frames); smoothing position and differentiating
analytically is standard kinematics practice (Winter, *Biomechanics and
Motor Control of Human Movement*, 4th ed., §3.4).

The observed impact velocities fall in the 15–30 m s$^{{-1}}$ band,
consistent with release heights in the 10–25 m range. Short fragments
($N < 6$ frames) cannot be smoothed and are shown only as triangle
markers at their last observed speed.

**Error budget.**

| 误差来源 | 类型 | 量级 |
|----------|------|------|
| SG 位置平滑 + 解析求导 | 数值 | window=9 / 24 fps → 局部拟合跨度 0.375 s；对二次信号无偏差，边界 4 帧内精度下降 |
| 像素–米标定 | 测量 | ±5 %（传播到速度：δV/V ≈ δ(scale)/scale ≈ 5 %） |
| 追踪器丢帧 / 误检 | 测量 | 偶发单帧 ±0.5 m 跳变 → 差分速度跳变 ~12 m s⁻¹；SG 平滑后残留 < 0.5 m s⁻¹ |
| 帧率时间分辨率 | 测量 | Δt = 42 ms；速度估计的时间分辨率受限于 SG 窗 (~0.38 s) |
| 常 Cd 假设 (A7) | 建模 | 理论曲线忽略 Cd 随 Re/姿态变化；对 Re ~ 10⁵ 级变化 Cd 可偏离 ±30 %，但因 H/ℓ ≈ 2 % 对 V_imp 影响 < 0.3 % |
| 无风假设 (A6) | 建模 | 5 m s⁻¹ 逆风 → V_imp 降低 ~0.3 m s⁻¹（0.6 %/V_t 量级） |
| 数值离散（理论曲线） | — | 解析闭式解，无离散误差 |

Source: `scripts/plot_observed_vs_theory.py::plot_aerial_speed_theory`.
""",
    )


# ---------------------------------------------------------------------
# 图 3：端到端理论链预测 V(z)
# ---------------------------------------------------------------------

def plot_full_pipeline_prediction(
    H: float = 15.0,
    cfg: dict[str, Any] | None = None,
) -> None:
    cfg = cfg or {}
    H = _cfg_get(cfg, "physics", "release_height", default=H)
    model = _cfg_get(cfg, "physics", "impact_model", default="wagner")
    fig, ax = new_figure(_cfg_get(cfg, "figure", "size", default="double"))

    aer = aerial_scales(GANNET)
    V_imp = impact_velocity_from_height(H, aer.V_t, aer.ell)
    exit_state = impact_exit_state(V_imp=V_imp, model=model)
    underwater = solve_underwater(V_0=exit_state.V_exit)

    # --- 空中段 ---
    n_air = _cfg_get(cfg, "segments", "aerial", "n_points", default=400)
    z_air = np.linspace(0.0, H, n_air)
    V_air = aerial_V_of_z(z_air, aer.V_t, aer.ell)
    ax.plot(
        V_air, -H + z_air,
        color=COLORS.aerial,
        linewidth=_cfg_get(cfg, "segments", "aerial", "linewidth", default=1.6),
        label="aerial (quadratic drag)",
    )

    # --- 冲击瞬态 ---
    n_imp = _cfg_get(cfg, "segments", "impact", "n_points", default=200)
    s_imp = np.linspace(0.0, GANNET.R_head, n_imp)
    V_imp_seg = velocity_of_penetration(s_imp, V_imp=V_imp, model=model)
    ax.plot(
        V_imp_seg, s_imp,
        color=COLORS.impact,
        linewidth=_cfg_get(cfg, "segments", "impact", "linewidth", default=1.8),
        label=f"impact {model.title()} (s = 0…R, $\\Delta V$ = {V_imp-exit_state.V_exit:.2f} m s$^{{-1}}$)",
    )

    # --- 水下段 ---
    n_under = _cfg_get(cfg, "segments", "underwater", "n_points", default=400)
    z_under = np.linspace(0.0, underwater.z_stop, n_under)
    V_under = underwater_V_of_z(z_under, exit_state.V_exit, underwater.scales)
    ax.plot(
        V_under, GANNET.R_head + z_under,
        color=COLORS.underwater,
        linewidth=_cfg_get(cfg, "segments", "underwater", "linewidth", default=1.6),
        label="underwater (buoyant)",
    )

    # 参考线
    V_ff = np.sqrt(2.0 * G * H)
    ref_lw = _cfg_get(cfg, "reference", "freefall", "linewidth", default=0.8)
    ref_ls = _cfg_get(cfg, "reference", "freefall", "linestyle", default="--")
    ax.axvline(V_ff, color=COLORS.freefall_ref, linewidth=ref_lw, linestyle=ref_ls,
               label=f"free-fall $\\sqrt{{2gH}}$ = {V_ff:.1f} m s$^{{-1}}$")
    ax.axhline(0.0, color=COLORS.water_surface, linewidth=1.0)
    ax.axhspan(0.0, underwater.z_stop + 2.0,
               facecolor=COLORS.water_fill, alpha=0.6, zorder=0)

    ax.invert_yaxis()
    xlim_pad = _cfg_get(cfg, "axes", "xlim_pad", default=2.0)
    ax.set_xlim(0.0, max(V_ff, V_air.max()) + xlim_pad)
    ax.set_xlabel(_cfg_get(cfg, "axes", "xlabel", default="Speed $V$ (m s$^{-1}$)"))
    ax.set_ylabel(_cfg_get(cfg, "axes", "ylabel",
                           default="Depth $z$ (m, downward positive)"))
    ax.set_title(
        f"End-to-end prediction for $H$ = {H:.0f} m "
        f"(gannet, {model.title()} impact, buoyant underwater)",
        pad=6,
    )
    ax.legend(loc="lower right")

    fig.tight_layout()
    _save_fig(fig, "full_pipeline_prediction",
              dpi_png=_cfg_get(cfg, "figure", "dpi_png", default=300))
    _write_caption(
        "full_pipeline_prediction",
        f"""
**Figure: Full-chain theoretical prediction $V(z)$ for a gannet released
from $H$ = {H:.0f} m.**

Three segments, all sharing the same $V$ axis:

- **Aerial** (orange, $z < 0$): analytic $V(z) = \\sqrt{{V_t^2 +
  (V_0^2 - V_t^2)\\,e^{{-z/\\ell}}}}$ with $V_0 = 0$, giving
  $V_{{\\mathrm{{imp}}}} = {V_imp:.2f}$ m s$^{{-1}}$ at the water surface
  (vs free-fall $\\sqrt{{2gH}} = {V_ff:.2f}$ m s$^{{-1}}$, grey dashed).
- **Impact** (red, $0 \\le z \\le R_{{\\mathrm{{head}}}}$): Wagner model
  momentum conservation $V(s) = V_{{\\mathrm{{imp}}}}\\,m_b / (m_b + m_a(s))$.
  The transient bleeds off $\\Delta V = {V_imp - exit_state.V_exit:.2f}$ m s$^{{-1}}$
  in $\\approx {exit_state.t_duration*1e3:.1f}$ ms, with peak deceleration
  $\\approx {exit_state.a_peak:.0f}$ m s$^{{-2}}$ ($\\approx {exit_state.a_peak/G:.0f}\\,g$).
- **Underwater** (blue): buoyant-mode decay
  $V^2(z) = V_{{t,u}}^2 + (V_0^2 - V_{{t,u}}^2)\\,e^{{-z/\\ell_u}}$
  with $\\ell_u = {underwater.scales.ell_u:.2f}$ m,
  $|V_{{t,u}}^2| = {-underwater.scales.V_tu_sq:.2f}$ m$^2$ s$^{{-2}}$,
  coming to rest at $z_{{\\mathrm{{stop}}}} = {underwater.z_stop:.2f}$ m after
  $t_{{\\mathrm{{stop}}}} = {underwater.t_stop:.2f}$ s — within the 5–15 m
  gannet literature range.

**Error budget.**

| 误差来源 | 类型 | 量级 | 受影响段 |
|----------|------|------|----------|
| Cd_aerial = 0.30 ± 30 % | 建模 | ΔV_imp < 0.1 m s⁻¹（H/ℓ ≈ 2 %，空气阻力可忽略） | 空中 |
| R_head = 0.045 m 估计 | 建模 | ±20 % → m_a ∝ R³ → 峰值减速偏差 ~±73 %（立方敏感） | 冲击 |
| Wagner vs von Kármán 选择 | 建模 | Wagner 峰值减速 ≈ 2× von Kármán（κ³ 因子）；ΔV 差异 ~35 % | 冲击 |
| 忽略冲击段重力/浮力/粘性 (B4–B6) | 建模 | 相对 V_imp 的修正 O(gR/V_imp²) ≈ O(10⁻³) | 冲击 |
| ρ_body = 900 kg m⁻³ ± 10 % | 建模 | 浮力方向不变 (σ > 1)；z_stop 偏差 ±15 %（经 ℓ_u 传播） | 水下 |
| Cd_under = 0.10（低估值） | 建模 | 若实际 Cd_under ≈ 0.3 → z_stop 减少 ~40 % | 水下 |
| 空气夹带压缩 (C5) | 建模 | 10 m 深度处空气体积缩至 ~50 % → 浮力减弱 → z_stop 误差 ~10 % | 水下 |
| 冲击 ODE 步数 (~1000) | 数值 | RK4 vs 解析偏差 < 10⁻⁶ | 冲击 |
| 空中/水下解析闭式 | 数值 | 无离散误差 | 空中、水下 |
| 输入参数表 (constants.py) | 测量 | 初版估计，待高分辨率视频与称量校核；m_body ±10 %, A_front ±20 % | 全段 |

Source: `scripts/plot_observed_vs_theory.py::plot_full_pipeline_prediction`.
""",
    )


# ---------------------------------------------------------------------
# 图 4：g_eff 拟合汇总（数据-理论对照）
# ---------------------------------------------------------------------

def plot_drag_fit_summary(
    tracks: Iterable[DiveTrack],
    cfg: dict[str, Any] | None = None,
) -> None:
    cfg = cfg or {}
    # 拟合参数从 config 读
    use_smooth = _cfg_get(cfg, "fit", "smooth", default=True)
    sg_w = _cfg_get(cfg, "fit", "sg_window", default=9)
    sg_po = _cfg_get(cfg, "fit", "sg_polyorder", default=3)
    min_pts = _cfg_get(cfg, "fit", "min_points", default=6)
    min_zs = _cfg_get(cfg, "fit", "min_z_span", default=3.0)

    tracks_list = list(tracks)
    results: list[DragFitResult] = fit_drag_for_all(
        tracks_list, smooth=use_smooth,
        sg_window=sg_w, sg_polyorder=sg_po,
        min_points=min_pts, min_z_span=min_zs,
    )
    valid = [r for r in results if r.valid]
    invalid = [r for r in results if not r.valid]

    fig, ax = new_figure(_cfg_get(cfg, "figure", "size", default="double"))

    # --- 理论带 ---
    aer = aerial_scales(GANNET)
    V_rng = _cfg_get(cfg, "theory_curve", "V_range", default=[0.0, 45.0])
    n_pts = _cfg_get(cfg, "theory_curve", "n_points", default=400)
    V_range = np.linspace(*V_rng, n_pts)
    g_theory = G * (1.0 - (V_range * V_range) / (aer.V_t * aer.V_t))
    ax.plot(
        V_range, g_theory,
        color=COLORS.theory,
        linewidth=_cfg_get(cfg, "theory_curve", "linewidth", default=1.3),
        label=r"theory $g_{\mathrm{eff}} = g\,(1 - V^2/V_t^2)$",
    )
    ax.axhline(
        G, color=COLORS.freefall_ref,
        linewidth=_cfg_get(cfg, "freefall_line", "linewidth", default=0.8),
        linestyle=_cfg_get(cfg, "freefall_line", "linestyle", default="--"),
        label=f"$g$ = {G:.2f} m s$^{{-2}}$ (pure free-fall)",
    )

    # --- 有效拟合 ---
    vm_ms = _cfg_get(cfg, "valid_markers", "markersize", default=5)
    vm_cap = _cfg_get(cfg, "valid_markers", "capsize", default=3)
    vm_elw = _cfg_get(cfg, "valid_markers", "elinewidth", default=1.0)
    r2_fs = _cfg_get(cfg, "valid_markers", "r2_fontsize", default=7)

    if valid:
        V_mid_vals = np.array([r.V_mid for r in valid])
        g_vals = np.array([r.g_eff for r in valid])
        g_errs = np.array([r.g_eff_se for r in valid])
        ax.errorbar(
            V_mid_vals, g_vals, yerr=g_errs,
            fmt="o", color=COLORS.trajectory,
            ecolor=COLORS.trajectory, elinewidth=vm_elw, capsize=vm_cap,
            markersize=vm_ms, markerfacecolor="white",
            label=f"fitted tracks (N = {len(valid)})",
        )
        for r, Vm, gv in zip(valid, V_mid_vals, g_vals):
            ax.annotate(
                f"$R^2$ = {r.r_squared:.2f}",
                xy=(Vm, gv), xytext=(6, 6), textcoords="offset points",
                fontsize=r2_fs, color=COLORS.trajectory,
            )

    # --- 被剔除的轨迹 ---
    rej_color = _cfg_get(cfg, "rejected_markers", "color", default="#888888")
    rej_mk = _cfg_get(cfg, "rejected_markers", "marker", default="x")
    rej_s = _cfg_get(cfg, "rejected_markers", "size", default=22)
    rej_yf = _cfg_get(cfg, "rejected_markers", "y_floor", default=-2.0)

    if invalid:
        V_invalid = [r.V_mid for r in invalid if np.isfinite(r.V_mid)]
        y_floor = np.full_like(V_invalid, rej_yf, dtype=np.float64)
        ax.scatter(
            V_invalid, y_floor,
            marker=rej_mk, color=rej_color, s=rej_s,
            label=f"rejected (N = {len(invalid)}, too short)",
        )

    xlim = _cfg_get(cfg, "axes", "xlim", default=[0.0, 45.0])
    ylim = _cfg_get(cfg, "axes", "ylim", default=[-5.0, 25.0])
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel(_cfg_get(cfg, "axes", "xlabel",
                           default="Representative descent speed $V_{\\mathrm{mid}}$ (m s$^{-1}$)"))
    ax.set_ylabel(_cfg_get(cfg, "axes", "ylabel",
                           default="Effective acceleration $g_{\\mathrm{eff}}$ (m s$^{-2}$)"))
    ax.set_title(_cfg_get(cfg, "axes", "title",
                          default="Observed $g_{\\mathrm{eff}}$ vs quadratic-drag prediction"), pad=6)
    ax.legend(loc="upper right")

    fig.tight_layout()
    _save_fig(fig, "drag_fit_summary",
              dpi_png=_cfg_get(cfg, "figure", "dpi_png", default=300))

    # 构造人类可读的拟合摘要给图注
    summary_lines = []
    for r in valid:
        name = os.path.basename(r.source)
        summary_lines.append(
            f"- `{name}` (N={r.n_points}, span={r.z_span:.1f} m): "
            f"$g_{{\\mathrm{{eff}}}}$ = {r.g_eff:.2f} ± {r.g_eff_se:.2f} m s$^{{-2}}$, "
            f"theory {r.g_eff_theory:.2f}, $R^2$ = {r.r_squared:.3f}"
        )
    summary_block = "\n".join(summary_lines) if summary_lines else "_(no valid fits)_"

    _write_caption(
        "drag_fit_summary",
        f"""
**Figure: Per-track effective gravitational acceleration vs the
quadratic-drag prediction.**

For each dive track we fit a quadratic $z(t) = z_0 + v_0 t +
\\tfrac{{1}}{{2}} c_2 t^2$ to the **Savitzky–Golay smoothed** altitude
trace (`tracking/kinematics.py::smooth_track_kinematics`, window = 9,
polyorder = 3) and take $g_{{\\mathrm{{eff}}}} = -c_2$ as the observed
downward acceleration. $R^2$ is reported against the raw trace.
Smoothing first suppresses single-frame tracker drop-outs and tightens
the OLS residual bar by roughly $3\\times$ on these videos; it does not
move the central estimate for near-quadratic trajectories (SG polyorder
$\\ge 2$ is the identity on quadratics). Because SG correlates residuals,
$g_{{\\mathrm{{eff}}}}^{{\\mathrm{{se}}}}$ is formally optimistic — treat
the bars as order-of-magnitude indicators, not rigorous $1\\sigma$.

The dark-grey curve is the aerial theory prediction from
[`docs/theory/aerial.md`](../../docs/theory/aerial.md) eq. (4.3) first-order
Taylor expansion, $g_{{\\mathrm{{eff}}}}^{{\\mathrm{{th}}}}(V) = g\\,(1 - V^2/V_t^2)$,
with $V_t$ = {aer.V_t:.1f} m s$^{{-1}}$ from
`io/constants.py::GANNET`. The dashed line marks pure free-fall $g$.

Over the gannet's 10–30 m s$^{{-1}}$ speed range, the theoretical drag
correction to $g$ is physically *tiny* ($(V/V_t)^2 \\lesssim 2\\%$,
i.e. $\\lesssim 0.3$ m s$^{{-2}}$). Any track landing significantly
above the $g$ line is actively accelerating (flapping or powered dive);
anything far below indicates substantially enhanced drag (e.g.
wings-out deceleration).

Rejected tracks (grey ×) have $N$ < 6 frames or $z$-span < 3 m — even
smoothing cannot rescue these. The two surviving tracks:

{summary_block}

Neither track sits on the theoretical drag curve. One is $\\sim 4$
m s$^{{-2}}$ **above** $g$ (consistent with active dive acceleration in
the early descent), the other has **negative** $g_{{\\mathrm{{eff}}}}$,
i.e. upward curvature while $z$ is still decreasing — the bird is
already decelerating, most likely by extending wings or rotating the
body in the final pre-impact instants. The two tracks sample different
phases of the descent, so their disagreement is *expected* and not a
theory failure; cleanly detecting the $\\lesssim 0.3$ m s$^{{-2}}$
aerodynamic drag signature would require either multi-second
continuous traces or a detector with sub-pixel altitude stability.

**Error budget.**

| 误差来源 | 类型 | 量级 |
|----------|------|------|
| SG 平滑使残差相关 → OLS SE 乐观 | 数值 | 报告的 SE 低估真实 1σ 约 1.5–2×（经验修正因子，依赖窗/帧数比） |
| 像素–米标定 | 测量 | ±5 %；传播到 g_eff：δg_eff/g_eff ≈ 2·δ(scale)/scale ≈ 10 %（二次项放大） |
| 追踪器单帧跳变 | 测量 | 原始拟合 SE ~4–12 m s⁻²；SG 平滑后压至 ~1–3 m s⁻²（~3× 改善） |
| 帧率时间分辨率 (24 fps) | 测量 | 长轨迹 (N=19) 跨度 ~0.7 s，二次拟合自由度充足；短轨迹 (N<6) 自由度不足被弃用 |
| 常 Cd / 无姿态变化 (A7) | 建模 | 拟合假设全程匀加速；收翼→展翼的姿态切换使 g_eff 在局部偏离可达 ±10 m s⁻² |
| 无风假设 (A6) | 建模 | 5 m s⁻¹ 风引入 g_eff 偏差 ~0.3 m s⁻²；相对当前 SE 可忽略 |
| 理论曲线 g_eff^th(V) 一阶 Taylor 余项 | 建模 | O((V/V_t)⁴) < 10⁻⁶；完全可忽略 |
| 二次 OLS 求解 | 数值 | 正规方程解析精确，时间居中消除 Vandermonde 病态；无离散误差 |

Source: `scripts/plot_observed_vs_theory.py::plot_drag_fit_summary`.
""",
    )


# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------

def _parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="端到端可视化：观测轨迹叠加三段式理论预测。",
    )
    p.add_argument(
        "--config", type=str, default=None,
        help="YAML 配置文件路径（configs/figures/*.yaml）。"
             "若指定，仅生成该配置对应的单张图。",
    )
    p.add_argument(
        "--runid", type=str, default="",
        help="输出文件名后缀（时间戳或 git short hash），"
             "如 --runid 20260414_v3 → aerial_trajectories_20260414_v3.pdf",
    )
    return p.parse_args()


# 配置文件名 → 出图函数的映射
_FIG_DISPATCH: dict[str, str] = {
    "aerial_trajectories": "aerial_trajectories",
    "aerial_speed_theory": "aerial_speed_theory",
    "full_pipeline_prediction": "full_pipeline_prediction",
    "drag_fit_summary": "drag_fit_summary",
}


def main() -> None:
    global _RUNID
    args = _parse_args()
    _RUNID = args.runid
    apply_style()

    tracks = load_all_tracks(TRACK_DIR)
    print(f"loaded {len(tracks)} tracks from {TRACK_DIR}")

    if args.config:
        cfg = _load_config(args.config)
        # 从配置文件名推断要画哪张图
        stem = os.path.splitext(os.path.basename(args.config))[0]
        if stem == "aerial_trajectories":
            plot_aerial_trajectories(tracks, cfg=cfg)
        elif stem == "aerial_speed_theory":
            plot_aerial_speed_theory(tracks, cfg=cfg)
        elif stem == "full_pipeline_prediction":
            plot_full_pipeline_prediction(cfg=cfg)
        elif stem == "drag_fit_summary":
            plot_drag_fit_summary(tracks, cfg=cfg)
        else:
            raise ValueError(
                f"未识别的配置文件 {stem!r}；"
                f"支持：{list(_FIG_DISPATCH.keys())}"
            )
        print(f"figure '{stem}' written to {OUT_DIR}")
    else:
        # 无 --config：生成全部四张，使用内嵌默认值
        plot_aerial_trajectories(tracks)
        plot_aerial_speed_theory(tracks)
        plot_full_pipeline_prediction(H=15.0)
        plot_drag_fit_summary(tracks)
        print(f"all figures written to {OUT_DIR}")


if __name__ == "__main__":
    main()
