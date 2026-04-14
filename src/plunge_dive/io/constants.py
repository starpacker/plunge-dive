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

    rho: float   # 密度 kg m⁻³
    mu: float    # 动力粘度 Pa s
    c_sound: float  # 声速 (m s⁻¹)，用于判定不可压假设

    @property
    def nu(self) -> float:
        """运动粘度 ν = μ / ρ (m² s⁻¹)。"""
        return self.mu / self.rho


AIR = FluidProperties(rho=1.225, mu=1.81e-5, c_sound=340.0)
"""干燥空气 @ 15 °C 海平面。ρ, μ 取自 ISA 标准大气；c_sound 来自 γRT 估计。"""

WATER = FluidProperties(rho=1000.0, mu=1.00e-3, c_sound=1481.0)
"""纯水 @ 20 °C。ρ, μ 取自 CRC Handbook；c_sound=1481 m/s 同上。"""

SIGMA_AIR_WATER: float = 0.0728
"""空气-水表面张力 σ (N m⁻¹) @ 20 °C。"""


# ---------------------------------------------------------------------
# 研究对象：北方塘鹅 (Morus bassanus)
# ---------------------------------------------------------------------

@dataclass(frozen=True)
class BirdMorphology:
    """鸟体宏观形态参数。

    所有几何参数都是"刚体+旋转对称"近似下的等效量；详细假设见
    `docs/theory/{aerial,impact,underwater}.md` 的假设清单。
    """

    species: str
    L_body: float          # 体长 (m)
    m_body: float          # 质量 (kg)
    d_beak: float          # 喙基直径 (m)，入水瞬态的特征尺度
    R_head: float          # 头部等效球半径 (m)，入水冲击加质量用
    A_front: float         # 正面投影面积 (m²)，空中阻力用
    Cd_aerial: float       # 空中典型阻力系数 (量纲 1)

    # --- 水下段专属 (docs/theory/underwater.md) ------------------------
    rho_body: float        # 鸟体等效密度 (kg m⁻³)，决定浮力方向与大小
    A_under: float         # 水下正面投影面积 (m²)，可与 A_front 不同
    Cd_under: float        # 水下阻力系数 (量纲 1)
    Cm_under: float        # 水下加质量系数 (量纲 1)，m_a = Cm · ρ_w · V_bird

    @property
    def V_body(self) -> float:
        """体积 V_bird = m_body / rho_body (m³)。"""
        return self.m_body / self.rho_body


GANNET = BirdMorphology(
    species="Morus bassanus",
    L_body=0.95,
    m_body=3.0,
    d_beak=0.035,
    R_head=0.045,
    A_front=0.012,
    Cd_aerial=0.30,
    rho_body=900.0,
    A_under=0.012,
    Cd_under=0.10,
    Cm_under=0.10,
)
"""北方塘鹅默认参数。

数据来源（初版，2026-04 填写，待二次校核）：
- L_body, m_body：Nelson, *The Atlantic Gannet* (2nd ed., 2002)
- d_beak, R_head：初版估计，待高分辨率视频测量校核
- Cd_aerial：流线型旋转体典型值，后续用实测终速度反推校核
- rho_body=900：含羽毛滞留空气的等效密度，略小于水 → 入水后浮力主导
- A_under=A_front：首版假设一致，实测里头+颈+身首穿越时应重估
- Cd_under=0.10：长径比 ~5:1 的流线型旋转体低估值
- Cm_under=0.10：prolate spheroid 轴向运动的加质量系数（Lamb §121）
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
