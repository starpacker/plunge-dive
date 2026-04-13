"""出版级 matplotlib 样式与配色常量。

本模块是**全项目所有出图代码的唯一样式入口**。任何生成图的脚本必须：

    from plunge_dive.viz.style import apply_style, COLORS, PHASE_COLORS
    apply_style()

禁止在个别脚本里现场改 rcParams（见 CLAUDE.md §3.2 与 §3.9）。

约定（与 CLAUDE.md §3 一致）：
- 字体 sans-serif，Arial / Helvetica / DejaVu Sans，按可用性回退
- 正文 9 pt，标题 11 pt，刻度 8 pt
- 连续量用 viridis / cividis / plasma
- 分类量用 Tab10 / Set2
- 禁止 jet / rainbow / hsv
- 单栏 3.5 in 宽，双栏 7 in 宽
- 矢量输出默认 PDF，栅格 300 DPI
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import matplotlib as mpl
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------
# 固定尺寸 (inches)
# ---------------------------------------------------------------------

FIGSIZE_SINGLE: tuple[float, float] = (3.5, 2.6)
"""单栏图的默认尺寸 (inches)。纵横比 ≈ 4:3。"""

FIGSIZE_DOUBLE: tuple[float, float] = (7.0, 4.3)
"""双栏图的默认尺寸 (inches)。纵横比 ≈ 16:10。"""

FIGSIZE_SQUARE: tuple[float, float] = (3.5, 3.5)
"""单栏方图（如轨迹 x-z 图）。"""


# ---------------------------------------------------------------------
# 颜色常量
# ---------------------------------------------------------------------

@dataclass(frozen=True)
class ColorPalette:
    """全项目通用分类色。来源：Tab10 的挑选子集，色盲可区分。

    每个物理量在全项目中使用固定颜色，保证跨图可对照（CLAUDE.md §3.3）。
    """

    # 主体
    trajectory: str = "#34495e"        # 深蓝灰，个体轨迹
    mean: str = "#c0392b"              # 暗红，总体均值
    theory: str = "#2c3e50"            # 近黑，解析理论线
    numerical: str = "#2980b9"         # 中蓝，数值解

    # 相位
    aerial: str = "#f39c12"            # 橙，空中段
    impact: str = "#c0392b"            # 红，入水冲击瞬态
    underwater: str = "#1f77b4"        # 蓝，水下段

    # 物理锚点
    water_surface: str = "#0288d1"
    water_fill: str = "#e1f5fe"
    impact_point: str = "#d32f2f"
    freefall_ref: str = "#7f7f7f"      # 灰虚线，自由落体参考


COLORS = ColorPalette()

PHASE_COLORS: dict[str, str] = {
    "aerial": COLORS.aerial,
    "impact": COLORS.impact,
    "underwater": COLORS.underwater,
}


# ---------------------------------------------------------------------
# 字体回退与 rcParams
# ---------------------------------------------------------------------

_SANS_FALLBACK = ["Arial", "Helvetica", "DejaVu Sans", "Liberation Sans"]

_RC: dict[str, object] = {
    # 字体
    "font.family": "sans-serif",
    "font.sans-serif": _SANS_FALLBACK,
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.titlesize": 11,
    # 数学字体：保持与正文一致（避免 Computer Modern 的衬线插入）
    "mathtext.fontset": "dejavusans",
    # 坐标轴
    "axes.linewidth": 0.8,
    "axes.edgecolor": "#333333",
    "axes.labelcolor": "#000000",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    # 网格（默认关，各图按需开）
    "axes.grid": False,
    "grid.color": "#dddddd",
    "grid.linestyle": "--",
    "grid.linewidth": 0.5,
    # 图例
    "legend.frameon": False,
    "legend.loc": "best",
    "legend.handlelength": 2.0,
    # 线条
    "lines.linewidth": 1.25,
    "lines.markersize": 4.0,
    # 图像输出
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
    "savefig.transparent": False,
    # PDF 字体嵌入：避免出版流程里字体被替换
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
}


def apply_style() -> None:
    """把本项目的 rcParams 应用到 matplotlib 全局状态。

    每个出图脚本的入口必须调用一次。多次调用是安全的。
    """
    mpl.rcParams.update(_RC)


def get_cmap(kind: Literal["sequential", "diverging", "cyclic"] = "sequential"):
    """返回项目默认的连续量配色。

    Parameters
    ----------
    kind : "sequential" | "diverging" | "cyclic"
        所需 colormap 类别。

    Returns
    -------
    matplotlib.colors.Colormap

    Raises
    ------
    ValueError
        若 kind 为 "rainbow" / "jet" / "hsv" 等被禁用的名字。
    """
    mapping = {
        "sequential": "viridis",
        "diverging": "RdBu_r",
        "cyclic": "twilight",
    }
    if kind not in mapping:
        raise ValueError(
            f"kind={kind!r} 不在允许集合 {list(mapping)} 中。"
            " jet/rainbow/hsv 在本项目中被禁用（CLAUDE.md §3.3）。"
        )
    return plt.get_cmap(mapping[kind])


def new_figure(
    size: Literal["single", "double", "square"] = "single",
    **kwargs: object,
) -> tuple[mpl.figure.Figure, mpl.axes.Axes]:
    """按项目标准尺寸创建 Figure + Axes。

    Parameters
    ----------
    size : "single" | "double" | "square"
        单栏 / 双栏 / 方图。

    Returns
    -------
    (fig, ax)
    """
    sizes = {
        "single": FIGSIZE_SINGLE,
        "double": FIGSIZE_DOUBLE,
        "square": FIGSIZE_SQUARE,
    }
    if size not in sizes:
        raise ValueError(f"未知 size={size!r}；应为 {list(sizes)}。")
    fig, ax = plt.subplots(figsize=sizes[size], **kwargs)  # type: ignore[arg-type]
    return fig, ax


def mark_water_surface(ax: mpl.axes.Axes, x_range: tuple[float, float]) -> None:
    """在给定 Axes 上画水面线 + 水下阴影区。

    约定：`z` 在本项目中向下为正；水面位于 `z = 0`；水下区域 `z > 0`。
    本函数假定 y 轴是 z（向下为正）。

    Parameters
    ----------
    ax : matplotlib Axes
    x_range : (x_min, x_max)
        用于填充水下区域的横向范围。
    """
    ax.axhline(0.0, color=COLORS.water_surface, linewidth=1.0, zorder=3)
    # 水下阴影：y 轴由 matplotlib 自动决定方向；这里仅给出正向区间
    ax.axhspan(0.0, 1e6, facecolor=COLORS.water_fill, alpha=1.0, zorder=0)
    ax.set_xlim(*x_range)
