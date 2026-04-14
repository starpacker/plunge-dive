**Figure: Observed descent speed vs theoretical $V(t)$ curves from a
family of release heights.**

Dark-grey curves are the analytic aerial solution
$V(t) = V_t \tanh(t/\tau)$ (docs/theory/aerial.md eq. 3.1) for release
heights $H \in \{5, 10, 15, 20, 25\}$ m, each shifted so that $t = 0$
coincides with the moment of impact. Gannet parameters from
`io/constants.py::GANNET`: $V_t$ = 115.5 m s$^{-1}$,
$\tau$ = 11.8 s, $\ell$ = 680 m.

Dark blue lines are the per-video descent speeds obtained by **Savitzky–
Golay smoothing of the pixel-altitude trace $z(t)$** followed by analytic
first-derivative (`tracking/kinematics.py::smooth_track_kinematics`,
window = 9, polyorder = 3). The CSV `speed_mps` column is not used
directly because per-frame displacement / $\Delta t$ is extremely
sensitive to occasional tracker drop-outs (zero-speed frames alternating
with ~30 m s$^{-1}$ frames); smoothing position and differentiating
analytically is standard kinematics practice (Winter, *Biomechanics and
Motor Control of Human Movement*, 4th ed., §3.4).

The observed impact velocities fall in the 15–30 m s$^{-1}$ band,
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
