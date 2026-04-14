"""无量纲数与区间判定 (CLAUDE.md §2.4)。

每个理论章节都**隐式地**宣称了一个流动区间（高 Re 湍流阻力、可压 / 不可压、
重力 / 表面张力可忽略…）。本模块把这些数做成一等公民：独立的纯函数 + 一张
为塘鹅默认参数服务的 "regime report"，这样任何代码路径想检查"我们处在哪个
区间"时，都有唯一出处。

定义（与 `docs/notation.md` 一致，正文一律用 Tritton/Batchelor 的写法）：

- 雷诺数            Re = ρ V L / μ = V L / ν
- 弗劳德数          Fr = V / √(g L)              （Fr² 是惯性 vs 重力）
- 韦伯数            We = ρ V² L / σ              （表面张力 vs 惯性）
- 马赫数            Ma = V / c                   （压缩性 vs 流动）
- 斯特劳哈数        St = f L / V                 （只在有外部频率尺度时才有意义）

假设清单（每个 sanity bound 的出处）：

- 空中段 C_d ≈ const 依赖 Re_a ≳ 1e4（后临界区，流线型钝体）。塘鹅俯冲时
  Re_a ∼ 1e6，远高于阈值。
- 入水冲击段忽略重力要求 Fr² ≫ 1；忽略表面张力要求 We ≫ 1；不可压要求
  Ma² ≪ 1。三条在量级上都靠 `d_beak` 作为长度尺度。
- 水下段的 C_d,u 常数近似同样依赖 Re_w ≳ 1e5 的后临界区。
- 所有流动 Ma ≪ 0.3 → 不可压 N–S 有效。
"""

from __future__ import annotations

from dataclasses import dataclass

from plunge_dive.io.constants import (
    AIR,
    G,
    GANNET,
    SIGMA_AIR_WATER,
    WATER,
    BirdMorphology,
    FluidProperties,
)


# ---------------------------------------------------------------------
# 纯函数：无量纲数
# ---------------------------------------------------------------------

def reynolds(V: float, L: float, fluid: FluidProperties) -> float:
    """雷诺数 `Re = ρ V L / μ`。

    Parameters
    ----------
    V : float
        特征速度 (m s⁻¹)。
    L : float
        特征长度 (m)。
    fluid : FluidProperties
        流体物性（密度与动力粘度）。

    Returns
    -------
    float
        无量纲，恒 ≥ 0（对 V < 0 的输入取绝对值意义）。
    """
    return fluid.rho * abs(V) * L / fluid.mu


def froude(V: float, L: float, g: float = G) -> float:
    """弗劳德数 `Fr = V / √(g L)`。

    惯性 vs 重力。`Fr² ≫ 1` 表示在所考虑的时间尺度上重力加速度可忽略
    （用在入水冲击段判定"仅加质量主导"是否成立）。
    """
    return abs(V) / (g * L) ** 0.5


def weber(
    V: float,
    L: float,
    rho: float,
    sigma: float = SIGMA_AIR_WATER,
) -> float:
    """韦伯数 `We = ρ V² L / σ`。

    惯性 vs 表面张力。`We ≫ 1` 表示液面形变由惯性控制、表面张力可忽略
    （用在入水冲击与空气夹带的判定上）。注意 `rho` 通常取**被穿透介质**
    的密度（这里是水）。
    """
    return rho * V * V * L / sigma


def mach(V: float, fluid: FluidProperties) -> float:
    """马赫数 `Ma = V / c_sound`。

    压缩性指标。`Ma² ≪ 1` 时使用不可压 N–S 的误差是 `O(Ma²)`
    （Batchelor §3.6）。本项目所有相位都满足此条件。
    """
    return abs(V) / fluid.c_sound


# ---------------------------------------------------------------------
# Regime report
# ---------------------------------------------------------------------

@dataclass(frozen=True)
class PhaseRegime:
    """单个相位的无量纲数快照与假设检验结果。

    Attributes
    ----------
    phase : str
        "aerial" | "impact" | "underwater"
    V : float
        该相位的代表速度 (m s⁻¹)。
    L : float
        该相位的代表长度 (m)。
    Re : float
    Fr : float
    We : float | None
        只在存在自由表面或两相界面时有意义。空中与纯水下阶段返回 None。
    Ma : float
    assumptions_ok : dict[str, bool]
        把理论文档里的假设 → 当前数值是否满足（bool）。
    """

    phase: str
    V: float
    L: float
    Re: float
    Fr: float
    We: float | None
    Ma: float
    assumptions_ok: dict[str, bool]

    def as_text(self) -> str:
        lines = [
            f"[{self.phase}]  V = {self.V:.2f} m/s, L = {self.L*1e3:.1f} mm",
            f"   Re = {self.Re:.2e}",
            f"   Fr = {self.Fr:.2f}",
            f"   We = {self.We:.2e}" if self.We is not None else "   We = (N/A)",
            f"   Ma = {self.Ma:.4f}",
        ]
        for name, ok in self.assumptions_ok.items():
            tag = "OK " if ok else "!! "
            lines.append(f"   {tag}{name}")
        return "\n".join(lines)


def aerial_regime(
    V: float,
    bird: BirdMorphology = GANNET,
    fluid: FluidProperties = AIR,
) -> PhaseRegime:
    """空中俯冲段的 regime 报告。长度尺度取 `L_body`。"""
    L = bird.L_body
    Re = reynolds(V, L, fluid)
    Fr = froude(V, L)
    Ma = mach(V, fluid)
    return PhaseRegime(
        phase="aerial",
        V=V, L=L,
        Re=Re, Fr=Fr, We=None, Ma=Ma,
        assumptions_ok={
            "Re > 1e4 (turbulent, C_d ≈ const)": Re > 1e4,
            "Ma^2 << 1 (incompressible)": Ma * Ma < 0.01,
        },
    )


def impact_regime(
    V: float,
    bird: BirdMorphology = GANNET,
    fluid: FluidProperties = WATER,
    sigma: float = SIGMA_AIR_WATER,
) -> PhaseRegime:
    """入水冲击瞬态的 regime 报告。长度尺度取喙基直径 `d_beak`
    （冲击段的主导几何尺度；见 impact.md §2）。"""
    L = bird.d_beak
    Re = reynolds(V, L, fluid)
    Fr = froude(V, L)
    We = weber(V, L, fluid.rho, sigma)
    Ma = mach(V, fluid)
    return PhaseRegime(
        phase="impact",
        V=V, L=L,
        Re=Re, Fr=Fr, We=We, Ma=Ma,
        assumptions_ok={
            "Fr^2 >> 1 (gravity negligible during impact)": Fr * Fr > 100.0,
            "We >> 1 (surface tension negligible)": We > 100.0,
            "Ma^2 << 1 (incompressible water)": Ma * Ma < 0.01,
            "Re > 1e4 (viscous BL thin, potential-flow core)": Re > 1e4,
        },
    )


def underwater_regime(
    V: float,
    bird: BirdMorphology = GANNET,
    fluid: FluidProperties = WATER,
) -> PhaseRegime:
    """水下减速段的 regime 报告。长度尺度取 `L_body`。"""
    L = bird.L_body
    Re = reynolds(V, L, fluid)
    Fr = froude(V, L)
    Ma = mach(V, fluid)
    return PhaseRegime(
        phase="underwater",
        V=V, L=L,
        Re=Re, Fr=Fr, We=None, Ma=Ma,
        assumptions_ok={
            "Re > 1e5 (post-critical, C_d,u ≈ const)": Re > 1e5,
            "Ma^2 << 1 (incompressible water)": Ma * Ma < 0.01,
        },
    )


def gannet_regime_report(
    V_aerial: float = 17.0,
    V_impact: float = 17.0,
    V_underwater: float = 16.4,
) -> list[PhaseRegime]:
    """三相位的数值快照。默认速度来自 H=15m 端到端链（见 full pipeline 图）。

    调用方可以传入实测 V_imp 重新评估。
    """
    return [
        aerial_regime(V_aerial),
        impact_regime(V_impact),
        underwater_regime(V_underwater),
    ]
