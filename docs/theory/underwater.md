# 理论第三章：水下减速段 (Underwater Deceleration)

> 本文档遵守 CLAUDE.md §2 的全部硬要求。符号与 [`notation.md`](../notation.md)
> 严格一致，与第二章的衔接在 §10 显式给出。

---

## 1. 问题陈述

冲击瞬态结束后，鸟体头部已完全没入水面下方 `s = R_head` 处，此时速度为
`V_exit`（来自 `impact.impact_exit_state`）。本章求鸟在水下**完全浸没**
状态下的运动：

- `V(z)`、`V(t)`：速度的位置/时间依赖
- `z_stop`：鸟停止下潜所达到的**最大深度**（对浮力型鸟，如塘鹅）
- `t_stop`：到达最大深度所需时间
- 与前一章的匹配关系

采用**局部坐标**：`z` 自冲击结束点向下为正，`z(0) = 0`；`t` 自冲击结束时
起计时。可视化层负责把 `(t, z)` 偏移回全局坐标。

---

## 2. 假设清单

继承 A1–A8（第一章）与 B1–B9（第二章），并新增 C1–C8：

| # | 假设 | 说明 | 预期影响 |
|---|------|------|----------|
| C1 | 鸟体完全浸没，无自由表面效应 | 忽略波动与 Froude 数修正 | 在近水面浅深度偏差最大，~5% |
| C2 | 鸟体刚体、轴对称、沿对称轴下潜 | 继承 A1/B7 | |
| C3 | 加质量为常数 `m_a = C_m ρ_w V_bird` | 完全浸没后不再变化 | 精确；C_m 取 Lamb §121 的长椭球轴向值 |
| C4 | 二次阻力 `F_D = ½ ρ_w C_d,u A_u V²`，`C_d` 常数 | Re ~ 10⁶ 远离过渡区 | O(10⁻²) |
| C5 | 浮力按恒定体积 `V_bird = m_b / ρ_body` 计算 | 忽略深度-压缩（羽毛滞留空气被压） | 潜 10 m 处空气体积变 ~0.5 倍，属明显误差，见 §8 |
| C6 | 鸟体姿态恒定，不做扑击动作 | 实测中确实基本成立 | |
| C7 | 水静止无流 | | |
| C8 | 重力、浮力、阻力之外无其他力 | 忽略拍翅、羽毛-水相互作用 | 拍翅在到达目标鱼时才发生，不在本章范围 |

C5 是本章**最弱**的假设，章末 §8 给出一次性 O(1) 修正估计。

---

## 3. 控制方程

### 3.1 力平衡

水下阶段，`z` 向下为正、`V > 0` 表示向下。

$$
M\,\frac{\mathrm dV}{\mathrm dt}
= \underbrace{m_b g}_{\text{重力}}
\;-\; \underbrace{\rho_w\,V_\text{bird}\,g}_{\text{浮力}}
\;-\; \underbrace{\tfrac{1}{2}\,\rho_w\,C_{d,u}\,A_u\,V^2}_{\text{阻力 }F_D}
$$

其中有效质量

$$
M \;\equiv\; m_b + m_a \;=\; m_b + C_m\,\rho_w\,V_\text{bird}
  \;=\; m_b\bigl(1 + C_m\,\rho_w / \rho_\text{body}\bigr).
$$

记净静力（正 = 向下）

$$
f_\text{net} \;\equiv\; \bigl(m_b - \rho_w V_\text{bird}\bigr) g
  \;=\; m_b g\,\Bigl(1 - \tfrac{\rho_w}{\rho_\text{body}}\Bigr),
$$

阻力系数

$$
D \;\equiv\; \tfrac{1}{2}\,\rho_w\,C_{d,u}\,A_u \qquad [D] = \mathrm{kg\,m^{-1}}.
$$

方程 (3.1)：

$$
M\,\frac{\mathrm dV}{\mathrm dt} = f_\text{net} - D\,V^2. \tag{3.1}
$$

**量纲检查**：`[f_net] = N = kg·m·s⁻²`；`[DV²] = (kg/m)·(m²/s²) = kg·m/s² = N`。✓

### 3.2 三种动力学模式（基于密度比）

定义**密度比**

$$
\sigma \;\equiv\; \frac{\rho_w}{\rho_\text{body}}.
$$

- **模式 I — 浮力主导** (`σ > 1`，`f_net < 0`)：鸟比水轻。向下运动时重力与浮力的
  合力 + 阻力**同向减速**。减速到 `V = 0` 后反向上浮。本章的**主要情形**，对塘鹅
  （`ρ_body ≈ 900` kg m⁻³）适用。
- **模式 II — 重力主导** (`σ < 1`，`f_net > 0`)：鸟比水重，向下运动时合力加速、阻力减速。
  存在水下终速度 `V_{t,u} = √(f_net/D)`。
- **模式 III — 中性** (`σ = 1`，`f_net = 0`)：仅阻力减速，速度单调趋零但永不为零。

**结构性观察**：把 (3.1) 改写为

$$
M\,\frac{\mathrm dV}{\mathrm dt} = -D\bigl(V^2 - V_{t,u}^2\bigr),
\qquad V_{t,u}^2 \equiv \frac{f_\text{net}}{D}.
$$

模式 II 的 `V_{t,u}²` 正实数，方程与第一章空中段结构相同。
模式 I 的 `V_{t,u}²` 为负（形式上）。模式 III 的 `V_{t,u}² = 0`。

### 3.3 特征长度

弹道特征长度（同一章：`dV/dz` 在此长度上将 `V²` 改变 O(1)）

$$
\ell_u \;\equiv\; \frac{M}{2D} \;=\; \frac{m_b + C_m \rho_w V_\text{bird}}{\rho_w C_{d,u} A_u}.
$$

**量纲检查**：`[M/D] = kg / (kg/m) = m`。✓

---

## 4. `V(z)` 的统一解析解

由 (3.1) 经链式 `dV/dt = V·dV/dz`，令 `u = V²`：

$$
\frac{M}{2}\,\frac{\mathrm du}{\mathrm dz} + D\,u = f_\text{net}.
$$

以 `V²(0) = V_0²` 为初值（其中 `V_0 ≡ V_\text{exit}` 来自第二章）：

$$
\boxed{\;
V^2(z) \;=\; V_{t,u}^2 + \bigl(V_0^2 - V_{t,u}^2\bigr)\,e^{-z/\ell_u}.
\;} \tag{4.1}
$$

**这是本章最重要的公式**。它对三种模式统一成立，只是 `V_{t,u}²` 的符号不同：

- **模式 I** (`V_{t,u}² < 0`)：括号内系数 `V_0² − V_{t,u}² = V_0² + |V_{t,u}²| > V_0²`，
  `V²` 随 `z` 单调递减，存在有限 `z_stop` 使 `V² = 0`。
- **模式 II** (`V_{t,u}² > 0`)：
  - 若 `V_0 > V_{t,u}`：系数 `V_0² − V_{t,u}² > 0`，`V²` 衰减至 `V_{t,u}²`（从上方）。
  - 若 `V_0 < V_{t,u}`：系数 `< 0`，`V²` 上升至 `V_{t,u}²`（从下方）。
- **模式 III** (`V_{t,u}² = 0`)：`V²(z) = V_0² e^{−z/ℓ_u}`，单调衰减但永不归零。

**结构性结论**：本章的 (4.1) 与第一章的 `V²(z) = V_t² + (V_0² − V_t²) e^{−z/ℓ}`
（aerial.md 式 4.3）**形式完全一致**。所有水下减速的可视化可以**直接复用**
空中章的 `V²` vs `z` 图，只要换 `(V_t, ℓ)` 即可。

### 4.1 最大深度 (模式 I)

令 (4.1) 中 `V² = 0`：

$$
\bigl(V_0^2 + |V_{t,u}^2|\bigr)\,e^{-z_\text{stop}/\ell_u} = |V_{t,u}^2|.
$$

解得

$$
\boxed{\;
z_\text{stop} \;=\; \ell_u\,\ln\!\Bigl(1 + \frac{V_0^2}{|V_{t,u}^2|}\Bigr).
\;} \tag{4.2}
$$

---

## 5. `V(t)` 的三种模式

对 (3.1) 直接对时间积分，每种模式得不同的初等函数：

### 5.1 模式 I（浮力主导，`V_{t,u}² = −V_b² < 0`）

令 `V_b² ≡ |f_net|/D > 0`，`Ω ≡ √(|f_net|·D)/M = D V_b / M`。

$$
V(t) \;=\; V_b\,\tan\!\bigl(\arctan(V_0/V_b) - \Omega\,t\bigr), \qquad 0 \le t \le t_\text{stop}, \tag{5.1}
$$

$$
t_\text{stop} \;=\; \frac{1}{\Omega}\,\arctan\!\Bigl(\frac{V_0}{V_b}\Bigr). \tag{5.2}
$$

`V_b` 是**不等速下潜**下浮力与阻力平衡的特征速度（没有物理对应的终速度，
因为无法达到稳态）。`Ω` 为特征角频率；`V_c/Ω = M/D = ℓ_u·2` 与 `V_b` 无直接关系。

### 5.2 模式 II（重力主导，`V_{t,u} > 0`）

与空中章 (aerial.md 4.1) 形式相同：

$$
V(t) \;=\; V_{t,u}\,\tanh\!\Bigl(\tfrac{t}{\tau_u}
    + \operatorname{arctanh}(V_0/V_{t,u})\Bigr),
\qquad \tau_u \equiv \frac{M}{D\,V_{t,u}}. \tag{5.3}
$$

当 `V_0 > V_{t,u}` 时需用 `arccoth`、`coth`。本项目此分支仅作极限测试，
不单独优化。

### 5.3 模式 III（中性）

$$
V(t) \;=\; \frac{V_0}{1 + t/\tau_n},
\qquad \tau_n \equiv \frac{M}{D\,V_0}. \tag{5.4}
$$

位置：`z(t) = 2ℓ_u · ln(1 + t/τ_n)` — 对数发散。

---

## 6. 极限情形退化（CLAUDE.md §2.5）

**U1 — 入口匹配 (`z = 0`)**：由 (4.1)，`V²(0) = V_0²`，与第二章的 `V_exit` 衔接。✓

**U2 — 零阻力 (`D → 0`)**：`ℓ_u → ∞`，`|V_{t,u}²| → ∞`，但比值 `V_{t,u}²/ℓ_u →
f_net/(M/2) = 2f_net/M`。展开 (4.1) 到一阶：

$$
V^2(z) \approx V_0^2 + \frac{2 f_\text{net}}{M}\,z
\;\Longrightarrow\;
\tfrac{1}{2} M V^2 - \tfrac{1}{2} M V_0^2 = f_\text{net}\,z,
$$

即做功–动能定理。✓

**U3 — 零浮力 (`ρ_body → ∞`)**：`f_net → m_b g`（与空中一致）。方程退化为
aerial.md (3.1) 中 `k → ρ_w C_d A / (2 m_b)` 的水下版本，解为空中章 `V(z)`
（模式 II）。✓

**U4 — 中性鸟纯阻力 (`σ = 1`)**：`V²(z) = V_0² e^{−z/ℓ_u}`，对 `z → ∞`
趋零。`z_stop = ∞`。✓

**U5 — 零初速度 (`V_0 = 0`)**：(4.1) 给出 `V²(z) = V_{t,u}²(1 − e^{−z/ℓ_u})`。
- 模式 I：`V² < 0` 对 `z > 0`，无意义 → 物理上鸟在 `z = 0` 处反向上浮。
  代码中必须对 `V_0 ≤ 0` 显式报错，见 §9。
- 模式 II：`V²(z) = V_{t,u}²(1 − e^{−z/ℓ_u})`，从静止释放后加速到 `V_{t,u}`。✓

**U6 — 第一章结构一致性**：(4.1) 与 aerial.md (4.3) 形式逐项对应，但含义不同：
`V_{t,u}²` 可以取负。单元测试通过令 `ρ_body → ∞` 验证两章数值吻合。✓

**U7 — 数值-解析双轨 (CLAUDE.md §2.6)**：对 (3.1) 用 `scipy.solve_ivp` 的
RK45 直接积分，与 (4.1) 比较相对误差 `≲ 1e-6`。

---

## 7. 默认参数下的数值结果

`GANNET` (`ρ_body = 900`) + `WATER` + `V_0 = V_exit_Wagner ≈ 16.35 m/s`：

| 量 | 值 |
|---|---|
| `V_bird = m_b/ρ_body` | 3.33 × 10⁻³ m³ |
| `m_a = C_m ρ_w V_bird` | 0.333 kg |
| `M = m_b + m_a` | 3.33 kg |
| `f_net = (m_b − ρ_w V_bird) g` | −3.27 N（负 = 浮力主导） |
| `D = ½ ρ_w C_d,u A_u` | 0.600 kg m⁻¹ |
| `\|V_{t,u}^2\|` | 5.45 m² s⁻² |
| `V_b = √\|V_{t,u}^2\|` | 2.33 m s⁻¹ |
| `ℓ_u = M/(2D)` | 2.78 m |
| `V_0²/V_b²` | ≈ 49 |
| `z_stop` | ≈ 10.9 m |
| `Ω = D V_b/M` | 0.420 s⁻¹ |
| `t_stop` | ≈ 3.40 s |

**对照文献**：Ropert-Coudert 等 (2009) 给出塘鹅典型捕食潜深 5–15 m，最大记录
22 m。本模型 `z_stop ≈ 11 m` 落在典型范围内；超深记录属于奋力拍水阶段
（C8 排除了），不在本章讨论。

---

## 8. 不包括的内容 & C5 的修正估计

**本模型忽略**：

- 羽毛滞留空气的深度-压缩（C5）
- 拍翅主动游动（C8）
- 完全浸没前的过渡（`0 ≤ s ≤ R_head` 由第二章接管）
- 漂浮弹性 / 鸟体轻微变形
- 颈部与身体的姿态调整

**C5 的一次性估计**：空气在 10 m 水深处压缩至 ~50%。若鸟体中空气占 `ρ_air/ρ_body`
的体积分数 `~ 10%`，则随深度变化使 `ρ_body(z)` 从 900 变到 ~950。对应
`|V_{t,u}²|` 缩小 ~30%，`z_stop` 增大 `ln(1 + V_0²/V_b²_new) − ln(1 + V_0²/V_b²_old)` 
量级约 10%。因此 **C5 的误差量级为 `z_stop` 的 ~10%**，会作为建模误差下限
列入"理论 vs 实测"图的 caption（CLAUDE.md §2.7）。

---

## 9. 代码 API 概要

- `underwater_scales(bird, fluid, g)` → `UnderwaterScales(M, D, f_net, V_tu_squared, ell_u, mode)`
- `velocity_of_depth(z, V_0, scales)` → (4.1)
- `stop_depth(V_0, scales)` → (4.2)，仅模式 I / 模式 II 下 `V_0 > V_{t,u}` 合法
- `velocity_of_time(t, V_0, scales)` → (5.1)/(5.3)/(5.4)，按 mode 派发
- `stop_time(V_0, scales)` → (5.2)，仅模式 I 返回有限值
- 输入校验：`V_0 ≤ 0` 在模式 I 下直接报错（§5 M5 讨论）

---

## 10. 与前章的匹配

第二章的 `impact.impact_exit_state(...)` 返回 `V_exit`。第三章的入口：

```
V_0 = ex.V_exit        # 速度
z_0_global = R_head    # 在全局坐标系下的起点
t_0_global = ex.t_duration  # 全局时间偏移
```

可视化层调用 `velocity_of_depth(z_local, V_0=V_exit, scales=...)`，
再把 `z_local` 加上 `R_head` 即得全局深度。

---

## 11. 参考文献

- Lamb H., *Hydrodynamics*, 6th ed., §121（长椭球加质量系数）.
- Batchelor G.K., *An Introduction to Fluid Dynamics*, §5.11.
- Ropert-Coudert Y., Daunt F., Kato A. et al., *Diving response of three gannet
  species to contrasting prey distributions*, Mar. Ecol. Prog. Ser. (2009).
- Lovvorn J.R., Jones D.R., *Biomechanical conflicts between adaptations for
  diving and aerial flight in estuarine birds*, Estuaries 17 (1994).
