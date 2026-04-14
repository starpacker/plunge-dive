# 理论第二章：入水冲击瞬态 (Impact Transient)

> 本文档遵守 CLAUDE.md §2 的全部硬要求。符号与 [`notation.md`](../notation.md)
> 严格一致。与第一章的衔接在 §11 显式给出。

---

## 1. 问题陈述

鸟在 `t = 0` 时刻以速度 `V_imp` 垂直击中静水面，其头部最前端首先接触水面。
定义"入水冲击瞬态"为头部自水面侵入开始、直到头部（等效球体，半径 `R_head`）
完全没入水面以下的过程。以**侵入深度**

$$ s(t) \equiv z_\text{bird-tip}(t) - 0 $$

为自然参数，`s(0) = 0`，冲击瞬态结束于 `s = s_\text{end} \equiv R_\text{head}`
（详见 §11 与 §12）。

本章求：
- `V(s)`：速度-侵入深度关系
- `t(s)`：时间-侵入深度关系
- `V_exit ≡ V(R_head)`：交接给第三章（水下减速段）的初速度
- `Δt_impact`：冲击总时长，用于与"重力/阻力/浮力是否可忽略"的数量级判据交叉核对
- `a_peak`：瞬态峰值减速度（与生物力学损伤判据有关）

---

## 2. 假设清单 (Assumption List)

本章假设**继承**第一章 §2 的 A1–A8，并新增 B1–B9：

| # | 假设 | 说明 | 预期影响 |
|---|------|------|----------|
| B1 | 鸟头部近似为半径 `R_head` 的刚性球体 | 本项目默认 45 mm（见 constants.py） | 影响加质量系数，不改变标度律 |
| B2 | 水为不可压、牛顿流体、无限大半空间 | `V_imp ≪ c_w ≈ 1500` m s⁻¹ → `Ma ~ 10⁻²` | O(Ma²) ~ 10⁻⁴，可忽略 |
| B3 | 自由表面初始平坦，无风浪 | 实测视频挑选 | 需人工过滤 |
| B4 | **冲击瞬态内重力、浮力、粘性/摩擦阻力均可忽略**，仅保留惯性与加质量反作用 | 见 §3 的数量级判据 | 偏差 O(10⁻³)，数量级判据给出 |
| B5 | 流动不可压且在鸟体尺度下无空化 | 需要事后验证 `C_p_min > −1` | 高速入水可能破坏，章末讨论 |
| B6 | 空气夹带 (air entrainment) 不改变入水初段的加质量标度 | 气泡质量 ≪ 水加质量 | Korobkin (1988) §4 讨论 |
| B7 | 鸟体轴对称、沿对称轴入水 (θ = 0) | 与 A2 一致 | 姿态偏离留待推广 |
| B8 | 入水过程中鸟体不发生塑性变形 | 塘鹅颈椎强化是生物学事实，Chang+ 2016 PNAS | 对本模型的刚体假设是直接支撑 |
| B9 | 冲击瞬态内**动量守恒**（而非能量守恒） | 这是 von Kármán (1929) 的核心假设；pile-up 区做功带走部分动能 | 允许闭式解；见 §4 |

**重要**：B4 与 B9 是本章最关键的假设，如果其中任一在某个极端工况（极小鸟、
极浅水、极高速）下失效，必须回本文档扩展，而不是在代码里加特判。

---

## 3. 数量级判据：为什么可以把 g、浮力、粘性扔掉？

定义特征时间 `T_imp ≡ R_head / V_imp`。以塘鹅 `R_head = 4.5 cm`、`V_imp = 17 m/s`：

$$ T_\text{imp} \approx 2.6 \times 10^{-3}\ \text{s}. $$

**重力项 vs 惯性项**：

$$
\frac{m_b g \cdot T_\text{imp}}{m_b V_\text{imp}}
\;=\; \frac{g\, T_\text{imp}}{V_\text{imp}}
\;\approx\; 1.5 \times 10^{-3}.
$$

**浮力项**：最大浸入体积 `~ R_head³`，浮力 `~ ρ_w g R_head³ ≈ 0.9` N；
与冲量比：`(浮力 · T_imp) / (m_b V_imp) ≈ 4 × 10⁻⁵`。

**粘性摩擦**：高 Re (`V_imp R_head / ν_w ~ 7.6 × 10⁵`) 下层流边界层切应力
$\tau_w \sim \mu V / \delta$，`δ ~ R/√Re ~ 5×10⁻⁵` m，`τ_w · A_wet · T_imp / 冲量 ~ 10⁻⁴`。

**结论**：三项相对冲击惯性的贡献均 ≲ 10⁻³。B4 成立。

---

## 4. Von Kármán 动量守恒模型

### 4.1 侵入几何

头部球心起始位置位于 `z = −R_head`（水面上方一倍半径），球心在 `t` 时刻的
位置为 `z_c(t) = s(t) − R_head`。**几何湿润半径**（球与水面截交圆的半径）：

$$
c_\text{geom}(s) \;=\; \sqrt{R_\text{head}^2 - (R_\text{head} - s)^2}
                 \;=\; \sqrt{2 R_\text{head} s - s^2},
\qquad 0 \le s \le R_\text{head}.
$$

**量纲检查**：`[c_geom] = [√(m·m)] = m`。✓
**边界**：`c_geom(0) = 0`，`c_geom(R) = R`。✓

### 4.2 湿润圆盘的加质量

参考 Lamb, *Hydrodynamics* §102，无限半空间中半径 `c` 的圆盘做平面法向振动
时的加质量为

$$
m_a^{\text{disk}} \;=\; \tfrac{2}{3}\, \rho_w\, c^3 \cdot \kappa(s)^3,
$$

其中 `κ(s)` 是无量纲的 "pile-up" 修正系数：

- **Von Kármán (1929)**：`κ ≡ 1`，即用几何湿润半径。
- **Wagner (1932) 球体自相似解**：在 `s ≪ R` 的自相似阶段，自由表面被推高
  使得有效湿润半径放大为 `c_W = √(π/2) · c_geom`（3-D 自相似解，
  Howison–Ockendon–Wilson 1991，Korobkin 1988 §3）。本项目取

$$
\kappa_\text{Wagner}(s) \;=\; \sqrt{\pi/2} \;\approx\; 1.2533
$$

  作为整段冲击瞬态的常数 —— 这是在 `s ≪ R` 严格有效、在 `s → R` 为一阶
  近似的选择；章末对这个选择的偏差做一次性 O(1) 估计。

统一记为

$$
m_a(s) \;=\; \tfrac{2}{3}\, \rho_w\, \bigl[\kappa\, c_\text{geom}(s)\bigr]^3.
\tag{4.1}
$$

### 4.3 动量守恒

B9 + B4 下，系统动量

$$
P(s) \;=\; \bigl[m_b + m_a(s)\bigr] \, V(s)
$$

在冲击瞬态内守恒（重力、浮力、摩擦阻力的冲量都在 §3 的数量级判据下被扔掉）。
以 `s = 0`, `V = V_imp` 作初始条件：

$$
\boxed{\;
V(s) \;=\; \frac{m_b}{m_b + m_a(s)}\, V_\text{imp}
\;=\; \frac{V_\text{imp}}{1 + \dfrac{2 \kappa^3 \rho_w\, c_\text{geom}^3(s)}{3\, m_b}}.
\;} \tag{4.2}
$$

引入**无量纲质量比**

$$
\varepsilon \;\equiv\; \frac{m_b}{\rho_w\, R_\text{head}^3},
$$

则 `V(s)/V_imp = 1 / (1 + (2κ³/(3ε)) · (c_geom/R)³)`，这是一个单参数族。

**量纲检查**：`[m_a] = (kg·m⁻³)(m³) = kg`，`P` 单位正确。✓

### 4.4 时间 `t(s)`

由定义 `V = ds/dt`，得

$$
t(s) \;=\; \int_0^s \frac{\mathrm{d}s'}{V(s')}
\;=\; \frac{1}{V_\text{imp}} \int_0^s
      \left[1 + \frac{m_a(s')}{m_b}\right] \mathrm{d}s'. \tag{4.3}
$$

(4.3) 有闭式原函数但表达式冗长（`c_geom³` 积分涉及 `s²`、`s^{3/2}` 混合），
本项目选择**数值积分**（辛普森法或 `scipy.integrate.quad`），并用它与解析
动量守恒 (4.2) 做双轨对比（CLAUDE.md §2.6）。

### 4.5 峰值减速度 `a_peak`

由 `P = const` 微分：

$$
\frac{\mathrm{d}}{\mathrm{d}t}\bigl[(m_b + m_a) V\bigr] = 0
\;\Longrightarrow\;
(m_b + m_a)\frac{\mathrm{d}V}{\mathrm{d}t}
\;=\; -\frac{\mathrm{d}m_a}{\mathrm{d}t}\, V
\;=\; -\frac{\mathrm{d}m_a}{\mathrm{d}s}\, V^2.
$$

减速度（**负**号表示减速，取绝对值作为载荷大小）

$$
|a(s)| \;=\; \frac{V^2}{m_b + m_a}\, \frac{\mathrm{d}m_a}{\mathrm{d}s}. \tag{4.4}
$$

对 (4.1)：

$$
\frac{\mathrm{d}m_a}{\mathrm{d}s}
= 2 \kappa^3 \rho_w\, c_\text{geom}^2\,
  \frac{\mathrm{d}c_\text{geom}}{\mathrm{d}s}
= 2 \kappa^3 \rho_w\, c_\text{geom}^2 \cdot \frac{R - s}{c_\text{geom}}
= 2 \kappa^3 \rho_w\, c_\text{geom}\, (R - s).
$$

在 `s → 0` 极限下 `c_geom ≈ √(2Rs)`，故 `dm_a/ds ∝ √s`，减速度从零开始
上升。峰值位置通过数值搜索 `argmax |a(s)|`。

---

## 5. 极限情形退化 (CLAUDE.md §2.5 硬要求)

**M1 — 入口匹配 (`s = 0`)**：由 (4.2) 得 `V(0) = V_imp`，与第一章交接 ✓。

**M2 — 极重鸟 (`ε → ∞`，等价 `ρ_w → 0`)**：加质量可忽略，`V(s) → V_imp`
恒定。物理意义：质量无限的"石头"入水不会被减速。✓

**M3 — 极轻鸟 (`ε → 0`，等价 `m_b → 0`)**：`V(s)/V_imp → 0` 对任何 `s > 0`。
物理意义：零质量不能把水推开，"一入水就停住"。✓

**M4 — 零入水速度 (`V_imp = 0`)**：`V(s) = 0` 对所有 s。动量守恒退化为恒等式。
✓

**M5 — Von Kármán ↔ Wagner 相容 (`κ → 1`)**：`m_a_Wagner = (π/2)^{3/2} · m_a_Karman`，
比值恒为 `≈ 1.968`。在单元测试里验证这个恒比。✓

**M6 — 动量守恒自洽**：对 `s` 求导 (4.2) 得 `d[(m_b + m_a)V]/ds = 0`，
数值测试里计算这个导数并要求其相对量级 `≲ 1e-10`。✓

以上 6 条全部在 [`tests/theory/test_impact_limits.py`](../../tests/theory/test_impact_limits.py) 中实现。

---

## 6. 默认参数下的数值结果

以 `GANNET` + `WATER` + `V_imp = 17 m/s`，`R_head = 0.045 m`：

| 量 | 值 |
|---|---|
| `ε = m_b / (ρ_w R³)` | ≈ 32.92 |
| `T_imp = R/V_imp` | ≈ 2.65 × 10⁻³ s |
| `m_a(s=R) / m_b`（von Kármán） | ≈ 0.0203 |
| `m_a(s=R) / m_b`（Wagner） | ≈ 0.0399 |
| `V_exit / V_imp`（von Kármán） | ≈ 0.9801 |
| `V_exit / V_imp`（Wagner） | ≈ 0.9616 |
| `Δt_impact`（von Kármán, 数值积分） | ≈ 2.68 × 10⁻³ s |
| `\|a_peak\|`（von Kármán） | ≈ 191 m s⁻² ≈ 19 g |
| `\|a_peak\|`（Wagner） | ≈ 369 m s⁻² ≈ 38 g |
| `s_peak`（Wagner） | ≈ 12 mm（约 `R/4`） |

**物理解读**：对塘鹅的参数组合，冲击瞬态只损失速度的 2–4%。但**峰值减速度**
达到约 **40 g**，这正是 Chang et al. (2016) 关心的颈部载荷来源（他们用
屈曲判据把这个载荷下的颈椎稳定性直接算出来）。速度几乎没变不代表冲击
不重要 —— 冲击决定**峰值载荷**而非**速度损失**。

在我们的整段轨迹（空中+冲击+水下）里，冲击段的作用近似为"一个损失 ~4% 速度
的瞬时界面"；但在力学损伤与流体-结构耦合的讨论里，它是主角。本项目后续可视化
将把冲击段单独分面放大（CLAUDE.md §3.8）。

---

## 7. 本模型不包括的内容

- 非零攻角入水（头部偏离对称轴）
- 空气夹带形成的气腔与气腔塌陷（pinch-off）
- 鸟头部真实几何（非球）的形状修正
- 颈部/身体接力进入水面（仅建模前 `R_head` 段）
- 空化（需在事后验证 `Cp_min > -1`）
- 水面初始曲率与风浪的影响

每一条都会在"理论 vs 实测"对比图 caption 中作为建模误差来源列出。

---

## 8. 数值-解析双轨策略 (CLAUDE.md §2.6)

1. (4.2) 是**纯解析**的速度-位置关系，作为"解析基线"。
2. `scipy.integrate.solve_ivp` 对原 ODE

   $$ \frac{\mathrm{d}}{\mathrm{d}t}\bigl[(m_b + m_a(s))V\bigr] = 0,\quad \frac{\mathrm{d}s}{\mathrm{d}t} = V $$

   做 RK45 积分，得 `V(s)` 的数值曲线。
3. 要求数值曲线与 (4.2) 的最大相对偏差 `≲ 1e-6`。测试在 §5 M6 已给出。

---

## 9. 时间常量 `τ_impact` 与量纲归一化

令 `V̂ = V/V_imp`, `ŝ = s/R`。代入 (4.2)：

$$
\hat V(\hat s) \;=\; \frac{1}{1 + \frac{2 \kappa^3}{3 \varepsilon}\, (2\hat s - \hat s^2)^{3/2}}.
$$

这是一个**单参数族**（参数为 `κ³/ε`），意味着所有鸟、所有水密度下的冲击
瞬态在以 `(V_imp, R)` 为单位后完全由一个数决定。可视化时所有个体实测点
可以折叠到这一张图上，作为 §1 项目目标"理论 vs 实测吻合"的核心图之一。

---

## 10. 参考文献

- von Kármán Th., *The Impact on Seaplane Floats During Landing*, NACA TN-321 (1929).
- Wagner H., *Über Stoß- und Gleitvorgänge an der Oberfläche von Flüssigkeiten*,
  ZAMM 12 (1932).
- Lamb H., *Hydrodynamics*, 6th ed., §102 (disk added mass).
- Korobkin A.A., Pukhnachov V.V., *Initial Stage of Water Impact*,
  Annu. Rev. Fluid Mech. 20 (1988) 159–185. *主参照，Wagner 修正的 3-D 形式.*
- Howison S.D., Ockendon J.R., Wilson S.K., *Incompressible water-entry problems
  at small deadrise angles*, J. Fluid Mech. 222 (1991) 215–230.
- Chang B., Croson M., Straker L. et al., *How seabirds plunge-dive without
  injuries*, PNAS 113 (2016) 12006–12011. *生物学背景：颈部强化与峰值载荷*.

---

## 11. 与前后章节的匹配

- **入口 (aerial → impact)**：
  `V(s = 0) = V_imp`，其中
  `V_imp = aerial.impact_velocity_from_height(H, V_t, ell, V_0)`。

- **出口 (impact → underwater)**：
  `V_exit ≡ V(s = R_head)`，作为第三章的初始速度 `V_0`。
  `t_exit = t(R_head)`，作为时间零点偏移。

匹配条件在代码里由 `impact.impact_exit_state(...)` 函数显式返回，供第三章
直接消费，避免手工搬运。

---

## 12. 待定 (Open)

- [ ] 以 `s = R_head` 作为冲击段终点是粗略约定。更精细的定义应是
      "d m_a / ds 首次由正转负的点"，但对球模型这两者恰好重合。
      一旦替换为更真实的鸟头几何，两者会分离。
- [ ] 是否把 shoulder/颈部的二次入水作为"冲击 Ⅱ 段"单独建模？塘鹅实测视频
      可能显示两段减速。
- [ ] Wagner 修正是否应在 `s → R` 附近退回 κ → 1？目前取常数 `√(π/2)`，
      末段偏差 O(5%)，属可接受范围；若实测显示不可接受再加 `κ(s)` 包络。
