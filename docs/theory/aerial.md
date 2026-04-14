# 理论第一章：空中俯冲段 (Aerial Descent)

> 本文档遵守 CLAUDE.md §2 的所有硬要求：从基本方程出发、显式列假设、
> 标注近似阶、量纲检查、极限退化、数值/解析双轨、误差分解、符号统一。

---

## 1. 问题陈述

一只刚进入俯冲姿态的海鸟（本项目默认北方塘鹅 *Morus bassanus*）
从高度 `H` 处，以竖直速度 `V₀` 开始下落，在空气中单调加速直到入水。
给定鸟体宏观参数、空气物性、重力加速度，求：

- `V(t)`：速度时间演化
- `z(t)`：位置时间演化（`z` 向下为正，`z(0) = 0`）
- `V(z)`：速度-位置关系（便于在不知道 t 的情况下，用拍摄到的高度差反推）
- `V_imp = V(z = H)`：入水瞬时速度

符号与单位严格遵循 [`docs/notation.md`](../notation.md)。

---

## 2. 假设清单 (Assumption List)

本模型的全部假设——未列在此处的假设，一律视为未引入。

| # | 假设 | 说明 | 预期影响 |
|---|------|------|----------|
| A1 | 鸟体为刚体，质量 `m_b` 常值 | 忽略翅膀收展带来的惯量变化 | 小幅低估初段加速度 |
| A2 | 俯冲方向与重力共线（θ = 0） | 先做一维模型，水平分量留待扩展 | 对塘鹅的高角度俯冲吻合；翠鸟需扩展 |
| A3 | 空气为不可压、牛顿流体、密度 `ρ_a` 常值 | `V_imp ≪ c_sound`，`V/c ~ 0.07` | O(Ma²) ≲ 0.5% 的偏差，可忽略 |
| A4 | 空气阻力取二次律 `F_D = ½ ρ_a C_d A V²`，且 `C_d` 为常数 | 塘鹅俯冲 Re ~ 10⁶，远离 drag-crisis 的过渡区 | 允许闭式解；`C_d(Re)` 的修正留待 §7 |
| A5 | 升力 `F_L ≡ 0` | 头先入水、翅膀收拢 → 低升阻比 | 对本阶段合理；对持续翱翔无效 |
| A6 | 重力加速度 `g` 常值 | 高度变化 ≪ 地球半径 | 偏差 O(H/R_⊕) ~ 10⁻⁶，忽略 |
| A7 | 鸟与环境间无风、无阵风 | 视频中已尽量挑选无风条件 | 实测需人工确认 |
| A8 | 忽略空气加质量 `m_a^{(air)} = C_m ρ_a V_body` | `ρ_a / ρ_bird ~ 10⁻³` → `m_a/m_b ~ 10⁻³` | O(10⁻³)，忽略；入水段则必须恢复 |

若 A1–A8 中任一条在新数据下站不住，应当先在本文档追加推广推导，
再改代码，而**不是在代码里做特判**。

---

## 3. 控制方程的推导

### 3.1 从牛顿第二定律出发

刚体鸟在一维竖直坐标系（`z` 向下为正）下的运动方程：

$$
m_b \frac{\mathrm{d}V}{\mathrm{d}t}
= \underbrace{m_b g}_{\text{重力}}
\;-\; \underbrace{\tfrac{1}{2}\,\rho_a\, C_d\, A_\text{front}\, V^2}_{\text{空气阻力 } F_D}
\;+\; \underbrace{0}_{\text{升力 (A5)}}
\;-\; \underbrace{0}_{\text{空气加质量 (A8)}} .
$$

### 3.2 引入弹道特征系数

定义

$$
k \;\equiv\; \frac{\rho_a\, C_d\, A_\text{front}}{2\,m_b}\,, \qquad [k] = \mathrm{m^{-1}}.
$$

**量纲检查（§2.4）**：`[ρ_a][A]/[m_b] = (kg·m⁻³)(m²)/kg = m⁻¹`。✓

方程化简为

$$
\frac{\mathrm{d}V}{\mathrm{d}t} = g - k V^2 . \tag{3.1}
$$

### 3.3 终速度与时间尺度

令 `dV/dt = 0` 得终速度

$$
V_t \;=\; \sqrt{\dfrac{g}{k}}
       \;=\; \sqrt{\dfrac{2\,m_b\,g}{\rho_a\,C_d\,A_\text{front}}}.
$$

**量纲检查**：`[√(g·m)] = √(m²/s²) = m/s`。✓

气动时间尺度

$$
\tau \;\equiv\; \dfrac{V_t}{g}\,, \qquad [\tau] = \mathrm{s}.
$$

弹道特征长度（阻力在此长度上将动能变化量级改变 O(1)）

$$
\ell \;\equiv\; \dfrac{1}{2k} \;=\; \dfrac{m_b}{\rho_a\,C_d\,A_\text{front}} \,, \qquad [\ell] = \mathrm{m}.
$$

### 3.4 无量纲化

取 `V̂ ≡ V/V_t`, `t̂ ≡ t/τ`, `ẑ ≡ z/ℓ`。代入 (3.1):

$$
\frac{\mathrm{d}\hat V}{\mathrm{d}\hat t} = 1 - \hat V^2 . \tag{3.2}
$$

方程 (3.2) 是无参数的，意味着**所有鸟、所有空气密度下的空中俯冲形态在
以 `(V_t, τ, ℓ)` 作单位后完全重合**。这是本章最重要的结构性结论，
也是后续可视化时把实测数据折叠到同一张图上的理论依据（§3 可视化章程）。

---

## 4. 解析解

### 4.1 `V(t)`

分离变量积分 (3.2)，取 `V̂(0) = V̂₀`：

$$
\hat V(\hat t) \;=\; \tanh\!\bigl(\hat t + \operatorname{arctanh}\hat V_0\bigr).
$$

还原为量纲形式：

$$
\boxed{\;
V(t) \;=\; V_t\,\tanh\!\Bigl(\tfrac{t}{\tau} + \operatorname{arctanh}\tfrac{V_0}{V_t}\Bigr)\,.
\;} \tag{4.1}
$$

特别地，若 `V_0 = 0`：`V(t) = V_t · tanh(t/τ)`。

### 4.2 `z(t)`

对 (4.1) 积分，取 `V_0 = 0`、`z(0) = 0`：

$$
z(t) = \int_0^t V(t')\,\mathrm{d}t'
     = V_t\,\tau\,\ln\!\cosh(t/\tau)
     = \dfrac{V_t^2}{g}\,\ln\!\cosh(g t / V_t). \tag{4.2}
$$

一般初速度的版本放在 §4.4。

### 4.3 `V(z)`

由 (3.1) 用链式法则 `dV/dt = V · dV/dz`：

$$
V\,\frac{\mathrm{d}V}{\mathrm{d}z} = g - kV^2
\;\Longrightarrow\;
\frac{\mathrm d}{\mathrm d z}(V^2) = 2(g - kV^2).
$$

令 `u ≡ V²`，得线性一阶 ODE `u' + 2k u = 2g`，解为

$$
V^2(z) = V_t^2 + (V_0^2 - V_t^2)\,e^{-z/\ell}. \tag{4.3}
$$

特别地，若 `V_0 = 0`：

$$
\boxed{\;
V^2(z) = V_t^2\bigl(1 - e^{-z/\ell}\bigr),
\qquad
V_\text{imp} = V_t\sqrt{1 - e^{-H/\ell}}.
\;} \tag{4.4}
$$

### 4.4 观测尺度上的等效加速度（drag-fit Taylor 展开）

实测轨迹的下落跨度 `Δz ~ 10 m`，远小于弹道特征长度 `ℓ ≈ 680 m`。
对 (4.3) 在观测区间的顶端 `z_top` 处做 Taylor 展开（取 `V₀ = 0` 简化）：

$$
V^2(z) = V_t^2(1 - e^{-z/\ell})
\;\approx\; V_t^2\!\left(\frac{z}{\ell}\right)
         - V_t^2\!\left(\frac{z^2}{2\ell^2}\right) + O\!\left(\frac{z^3}{\ell^3}\right).
$$

取增量 `Δz = z − z_top` 并保留一阶：

$$
V^2(z) \;\approx\; V^2(z_\text{top}) \;+\; 2\,g_\text{eff}\,\Delta z,
\qquad
g_\text{eff} \;\equiv\; g\!\left(1 - \frac{V_\text{mid}^2}{V_t^2}\right),
\tag{4.5}
$$

其中 `V_mid` 是观测区间中部的代表速度。**余项**为
$O\!\bigl(g\,(V_\text{mid}/V_t)^4\bigr)$，对塘鹅
$(V/V_t)^2 \lesssim 2\%$，故余项 $< 4 \times 10^{-4}\,g$，完全可忽略。

等价地在时间空间里写作

$$
z(t) \;\approx\; z_0 + v_0\,t + \tfrac{1}{2}\,g_\text{eff}\,t^2, \tag{4.6}
$$

这就是 `analysis/drag_fit.py` 里对 `(time_to_impact, z_above_water)` 做二次
OLS 回归的理论依据：拟合系数 `c₂ = −g_eff`（`z` 向上为正时取负号）。

**物理判据**：

- `g_eff ≈ g` → 准自由落体，空气阻力在观测尺度上不可分辨
- `g_eff < g − O(0.3 m s⁻²)` → 阻力系数显著高于默认 `C_d = 0.30`
- `g_eff > g` → 鸟在主动扑翼/俯冲加速，有非重力能量注入

**量纲检查**：`g_eff` 的量纲为 `[g] = m s⁻²`；`V²/V_t²` 无量纲。✓

### 4.5 一般初速度的时间解

用 `u ≡ V²` 代入 (3.1) 并积分即得 (4.1) 的等价形式；鉴于实际工程中
`V(z)` 用得更多（实测里高度 `H` 比时间 `t` 更容易准确），我们把 `V(t)`
的一般初速度版本留在代码里实现，文档里不再展开。

---

## 5. 极限情形退化（CLAUDE.md §2.5 的硬要求）

**L1 — 无阻力 (`k → 0`, 等价 `ρ_a → 0`)**：

此时 `V_t → ∞`, `ℓ → ∞`, `τ → ∞`。对 (4.1) 取 `t/τ → 0`：
`tanh x ≈ x + O(x³)`，故 `V(t) ≈ V_t · t/τ = g t`。自由落体，✓。

对 (4.4)，`e^{−z/ℓ} ≈ 1 − z/ℓ`，于是 `V² ≈ V_t² · z/ℓ = 2gz`，即 `V = √(2gz)`，
Torricelli 公式，✓。

**L2 — 长时 (`t → ∞`)**：

`tanh(∞) = 1`，故 `V → V_t`。✓

**L3 — 初速度等于终速度 (`V_0 = V_t`)**：

代 (4.1)，利用 `arctanh(1) = ∞`，需用 (3.1) 直接验证：
`dV/dt = g − k V_t² = g − g = 0`。恒定，✓。

**L4 — 深阱 (`H ≫ ℓ`)**：

`V_imp → V_t`。物理意义：高到足够让阻力完全主导时，入水速度被气动终速度
限死；这是"为什么更高不一定更快"的来源。✓

**L5 — 浅阱 (`H ≪ ℓ`)**：

`V_imp² ≈ V_t² · (H/ℓ) = 2gH`，回到自由落体。✓

这 5 条退化检验在 [`tests/theory/test_aerial_limits.py`](../../tests/theory/test_aerial_limits.py)
里逐一写成单元测试，CI 每次提交必须通过。

---

## 6. 数量级估计与"阻力重要吗？"的判据

以本项目默认的 gannet 参数（`io/constants.py::GANNET`）：

| 量 | 数值 | 备注 |
|---|---|---|
| `m_b` | 3.0 kg | |
| `A_front` | 0.012 m² | 翅收拢头先入水的正面投影 |
| `C_d` | 0.30 | 流线型旋转体典型值 |
| `k` | ≈ 7.4 × 10⁻⁴ m⁻¹ | |
| `ℓ` | ≈ 6.8 × 10² m | **远大于任何实际俯冲高度** |
| `V_t` | ≈ 116 m s⁻¹ | 纯理论值，实际远不到 |
| `τ` | ≈ 11.8 s | |

判据：**只要 `H ≪ ℓ`，阻力的相对修正为 `O(H/ℓ)`**。对 `H = 15 m` 的俯冲：
`H/ℓ ≈ 2%`。入水速度 `V_imp ≈ 17 m s⁻¹`，比自由落体 17.2 m s⁻¹ 低约 1%。

**这意味着**：在塘鹅典型俯冲高度下，空中段几乎是自由落体；空气阻力的
主要作用是**设定一个高度上限**，防止 `V_imp` 无限增大。但阻力仍然必须写
进模型，因为：

1. 翠鸟等小体型鸟 `ℓ` 也小一个量级，`H/ℓ` 可达 10%。
2. 误差的一致量化（§2.7）需要阻力项的量级作为建模误差下限。
3. 与水下段的衔接需要 `V_imp` 的闭式表达式。

**注意**：`V_t ≈ 116 m/s` 显然高于任何文献报道的实际俯冲速度；这不是
理论错误，而是说明**气动终速度从未被达到**。若未来实测拟合出的 `C_d·A/m`
显著不同，要回 `io/constants.py` 更新默认值并在 commit message 里写明
依据——而**不是在算法里**改。

---

## 7. 本模型不包括的内容（诚实声明）

- `C_d = C_d(Re)` 的修正，特别是过渡区行为。
- 水平速度分量与非零攻角。
- 鸟体形变（翅膀在俯冲过程中的渐进收拢）。
- 空气加质量与空气粘性边界层在鸟表的演化。
- 环境风。

以上每一条都会在"理论 vs 实测"对比图的 caption 中作为建模误差来源
之一列出（CLAUDE.md §2.7）。

---

## 8. 验证计划

1. **极限退化**：5 条 L-tests（§5），`pytest` 强制通过。
2. **数值–解析双轨**：对 (3.1) 做 RK4 数值积分，与 (4.1)/(4.4) 的解析解
   比较，相对误差上限 `1e-6`（在 `tests/theory/test_aerial_limits.py` 中实现）。
3. **与实测对比**：当三段管线全部就位后，在 `notebooks/validate_aerial.ipynb`
   里用 `data/raw/tracks/` 的 CSV 拟合 `C_d·A_front/m_b`，与文献交叉核对。
   该步骤产出的图必须走 `viz/style.py`，并带 caption 文件。

---

## 9. 参考文献

- Landau L.D., Lifshitz E.M., *Fluid Mechanics* (2nd ed.), §24 (阻力的量纲分析).
- Batchelor G.K., *An Introduction to Fluid Dynamics*, §5.11–5.13.
- Ropert-Coudert Y., Grémillet D., Kato A., *Gannets can dive deep in groups
  but fish ahead on their own*, Anim. Behav. 72 (2006). （俯冲高度/速度的实测）
- Chang B., Croson M., Straker L., et al., *How seabirds plunge-dive without
  injuries*, PNAS 113 (2016). （入水冲击，第二章引用）
