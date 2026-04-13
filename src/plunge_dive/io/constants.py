"""全局物理常数与默认参数。

所有物理常数的**唯一定义点**。算法代码、脚本、测试都必须从这里 import，
严禁就地硬编码同名常数（见 CLAUDE.md §5、§6）。

单位一律 SI。符号与 `docs/notation.md` 保持一致。

修改本文件中任何默认值都必须在 commit message 中注明：
  - 新值
  - 依据（文献或实测）
  - 对已有结果的影响评估
"""

from __future__ import annotations

from dataclasses import dataclass


# ---------------------------------------------------------------------
# 重力
# ---------------------------------------------------------------------

G: float = 9.81
"""重力加速度 g (m s⁻²)。取标准值 9.81。"""


# ---------------------------------------------------------------------
# 流体性质 @ 常温常压 (T ≈ 20 °C, P ≈ 1 atm)
# ---------------------------------------------------------------------

@dataclass(frozen=True)
class FluidProperties:
    """牛顿流体的宏观物性。单位一律 SI。"""

    rho: float  # 密度 kg m⁻³
    mu: float   # 动力粘度 Pa s

    @property
    def nu(self) -> float:
        """运动粘度 ν = μ / ρ (m² s⁻¹)。"""
        return self.mu / self.rho


AIR = FluidProperties(rho=1.225, mu=1.81e-5)
"""干燥空气 @ 15 °C 海平面。来源：ISA 标准大气。"""

WATER = FluidProperties(rho=1000.0, mu=1.00e-3)
"""纯水 @ 20 °C。来源：CRC Handbook。若要模拟海水，需在调用处显式传入。"""

SIGMA_AIR_WATER: float = 0.0728
"""空气-水表面张力 σ (N m⁻¹) @ 20 °C。"""


# ---------------------------------------------------------------------
# 研究对象：北方塘鹅 (Morus bassanus)
# ---------------------------------------------------------------------

@dataclass(frozen=True)
class BirdMorphology:
    """鸟体宏观形态参数。

    所有几何参数都是"刚体+旋转对称"近似下的等效量；详细假设见
    `docs/theory/aerial.md` 与 `docs/theory/impact.md` 的假设清单。
    """

    species: str
    L_body: float          # 体长 (m)
    m_body: float          # 质量 (kg)
    d_beak: float          # 喙基直径 (m)，入水瞬态的特征尺度
    R_head: float          # 头部等效半径 (m)，加质量模型用
    A_front: float         # 正面投影面积 (m²)，空中阻力用
    Cd_aerial: float       # 空中典型阻力系数 (量纲 1)，参考文献平均值


GANNET = BirdMorphology(
    species="Morus bassanus",
    L_body=0.95,
    m_body=3.0,
    d_beak=0.035,
    R_head=0.045,
    A_front=0.012,
    Cd_aerial=0.30,
)
"""北方塘鹅默认参数。

数据来源（初版，2026-04 填写，待二次校核）：
- 体长、质量：Nelson, *The Atlantic Gannet* (2nd ed., 2002)
- 喙部、头部几何：初版估计，待高分辨率视频测量校核
- Cd_aerial：沿用流线型旋转体典型值，后续用实测终速度反推校核
"""


# ---------------------------------------------------------------------
# 便捷查询
# ---------------------------------------------------------------------

def default_fluid(medium: str) -> FluidProperties:
    """按介质名返回流体物性。

    Parameters
    ----------
    medium : str
        "air" 或 "water"。

    Returns
    -------
    FluidProperties
    """
    key = medium.strip().lower()
    if key == "air":
        return AIR
    if key == "water":
        return WATER
    raise ValueError(f"未知介质 {medium!r}；目前仅支持 'air' / 'water'。")
