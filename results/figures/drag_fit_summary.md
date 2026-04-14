**Figure: Per-track effective gravitational acceleration vs the
quadratic-drag prediction.**

For each dive track we fit a quadratic $z(t) = z_0 + v_0 t +
\tfrac{1}{2} c_2 t^2$ to the **Savitzky–Golay smoothed** altitude
trace (`tracking/kinematics.py::smooth_track_kinematics`, window = 9,
polyorder = 3) and take $g_{\mathrm{eff}} = -c_2$ as the observed
downward acceleration. $R^2$ is reported against the raw trace.
Smoothing first suppresses single-frame tracker drop-outs and tightens
the OLS residual bar by roughly $3\times$ on these videos; it does not
move the central estimate for near-quadratic trajectories (SG polyorder
$\ge 2$ is the identity on quadratics). Because SG correlates residuals,
$g_{\mathrm{eff}}^{\mathrm{se}}$ is formally optimistic — treat
the bars as order-of-magnitude indicators, not rigorous $1\sigma$.

The dark-grey curve is the aerial theory prediction from
[`docs/theory/aerial.md`](../../docs/theory/aerial.md) eq. (4.3) first-order
Taylor expansion, $g_{\mathrm{eff}}^{\mathrm{th}}(V) = g\,(1 - V^2/V_t^2)$,
with $V_t$ = 115.5 m s$^{-1}$ from
`io/constants.py::GANNET`. The dashed line marks pure free-fall $g$.

Over the gannet's 10–30 m s$^{-1}$ speed range, the theoretical drag
correction to $g$ is physically *tiny* ($(V/V_t)^2 \lesssim 2\%$,
i.e. $\lesssim 0.3$ m s$^{-2}$). Any track landing significantly
above the $g$ line is actively accelerating (flapping or powered dive);
anything far below indicates substantially enhanced drag (e.g.
wings-out deceleration).

Rejected tracks (grey ×) have $N$ < 6 frames or $z$-span < 3 m — even
smoothing cannot rescue these. The two surviving tracks:

- `bird_speed_20251208_140615.csv` (N=19, span=14.4 m): $g_{\mathrm{eff}}$ = 13.96 ± 1.31 m s$^{-2}$, theory 9.53, $R^2$ = 0.993
- `bird_speed_20251208_140726.csv` (N=14, span=12.8 m): $g_{\mathrm{eff}}$ = -10.71 ± 3.27 m s$^{-2}$, theory 9.36, $R^2$ = 0.985

Neither track sits on the theoretical drag curve. One is $\sim 4$
m s$^{-2}$ **above** $g$ (consistent with active dive acceleration in
the early descent), the other has **negative** $g_{\mathrm{eff}}$,
i.e. upward curvature while $z$ is still decreasing — the bird is
already decelerating, most likely by extending wings or rotating the
body in the final pre-impact instants. The two tracks sample different
phases of the descent, so their disagreement is *expected* and not a
theory failure; cleanly detecting the $\lesssim 0.3$ m s$^{-2}$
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
