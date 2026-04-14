**Figure: Full-chain theoretical prediction $V(z)$ for a gannet released
from $H$ = 15 m.**

Three segments, all sharing the same $V$ axis:

- **Aerial** (orange, $z < 0$): analytic $V(z) = \sqrt{V_t^2 +
  (V_0^2 - V_t^2)\,e^{-z/\ell}}$ with $V_0 = 0$, giving
  $V_{\mathrm{imp}} = 17.06$ m s$^{-1}$ at the water surface
  (vs free-fall $\sqrt{2gH} = 17.16$ m s$^{-1}$, grey dashed).
- **Impact** (red, $0 \le z \le R_{\mathrm{head}}$): Wagner model
  momentum conservation $V(s) = V_{\mathrm{imp}}\,m_b / (m_b + m_a(s))$.
  The transient bleeds off $\Delta V = 0.65$ m s$^{-1}$
  in $\approx 2.7$ ms, with peak deceleration
  $\approx 372$ m s$^{-2}$ ($\approx 38\,g$).
- **Underwater** (blue): buoyant-mode decay
  $V^2(z) = V_{t,u}^2 + (V_0^2 - V_{t,u}^2)\,e^{-z/\ell_u}$
  with $\ell_u = 2.78$ m,
  $|V_{t,u}^2| = 5.45$ m$^2$ s$^{-2}$,
  coming to rest at $z_{\mathrm{stop}} = 10.89$ m after
  $t_{\mathrm{stop}} = 3.40$ s — within the 5–15 m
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
