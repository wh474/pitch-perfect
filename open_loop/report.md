# Open-Loop Analysis: Elevator-to-Pitch Dynamics

*MAE 3260 Final Group Work, "Pitch Perfect" — section by Weiyi Huang*

This section characterises the **uncontrolled** aircraft using four models: the group's **official 737-800 team model** (Lisa Chen's, corrected), plus three published models used to check it: the 3-state CTMS tutorial model, an Etkin & Reid Boeing 747, and a NASA/Boeing 737 cruise model. It covers the transfer function from elevator deflection $\delta_e$ to pitch angle $\theta$, its poles and zeros, the short-period and phugoid modes, the response to a 1° elevator step, the frequency response, and three standard simplifications of the team model (Section 6). It is the baseline the feedback controller will be compared against. No controller is designed here.

All numbers below come either from the cited sources or from `open_loop_analysis.m` (MATLAB R2026a, Control System Toolbox) and `verify.py` (Python 3.9, numpy 2.0.2, scipy 1.13.1), both run end to end.

**Files:** `model_params.m` (models), `open_loop_analysis.m` (figures and tables), `verify.py` (independent check), `results/tables.md`, `results/verify_results.md`, `results/matlab_results.json` (generated).

**Team model link:** `model_params.m` has `USE_TEAM_MODEL = true`, which calls `../lisa_model/pitch_model.m` directly. Any later change to Lisa's model flows into every figure, table and check on the next `matlab -batch "open_loop_analysis"`. Her own checks, the change log and the before/after comparison are in `../lisa_model/`.

---

## 1. Models

### 1.1 Baseline: 3-state CTMS "Aircraft Pitch" model

Source: Control Tutorials for MATLAB (CTMS), *Aircraft Pitch: System Modeling* [1]. Data are "from one of the Boeing's commercial aircraft". The flight condition is steady cruise at constant altitude and speed, and the speed perturbation is assumed to be zero. With airspeed held fixed, the model **cannot show a phugoid mode**.

$$
\dot{x} = A x + B\,\delta_e,\qquad \theta = C x + D\,\delta_e,\qquad
x = \begin{bmatrix}\alpha\\ \hat q\\ \theta\end{bmatrix}
$$

$$
A = \begin{bmatrix} -0.313 & 56.7 & 0\\ -0.0139 & -0.426 & 0\\ 0 & 56.7 & 0\end{bmatrix},\quad
B = \begin{bmatrix}0.232\\ 0.0203\\ 0\end{bmatrix},\quad
C = \begin{bmatrix}0 & 0 & 1\end{bmatrix},\quad D = 0
$$

| State / signal | Meaning | Unit |
|---|---|---|
| $\alpha$ | angle-of-attack perturbation | rad |
| $\hat q$ | pitch-rate perturbation, **non-dimensional** $\hat q = q\bar c/(2U_0)$ | – |
| $\theta$ | pitch-angle perturbation | rad |
| $\delta_e$ | elevator deflection | rad |
| $t$ | time | s |

*Why is $\dot\theta = 56.7\,\hat q$?* CTMS does not say. We note that $2U_0/\bar c = 2(235.9)/8.324 = 56.679$ for the Etkin & Reid 747 cruise condition used in Model 2 (computed in `open_loop_analysis.m`). This matches 56.7, so $\hat q$ is the non-dimensional pitch rate and $56.7\,\hat q$ is $q$ in rad/s. The short-period roots of the CTMS and 747 models also agree to 0.2% (Section 3). Both facts suggest the CTMS numbers come from the same 747 cruise data. That is our inference; CTMS does not state it.

*Elevator sign convention:* CTMS does not define one. Its $B$ has $b_1>0$ and $b_2>0$, so a positive $\delta_e$ **raises** $\alpha$ and the pitch rate (nose-up moment). For an aft tail, that corresponds to **trailing-edge-up positive**, the reverse of the usual trailing-edge-down convention. We kept the published numbers unchanged so they match the class tutorial, and record `de_sign = +1` (nose-up) in `model_params.m`.

### 1.2 Phugoid model: 4-state Boeing 747 longitudinal model

This is the textbook **Boeing 747** jet transport from Etkin & Reid [2, p. 166], as coded in MIT OCW 16.333 [3]. It is kept as a well-documented reference alongside the 737 model in Section 1.3.

- **Flight condition:** level flight, Mach 0.8, 40,000 ft, $U_0 = 235.9$ m/s (774 ft/s), $\rho = 0.3045$ kg/m³, $\theta_0=0$, $S = 511$ m², $\bar c = 8.324$ m, $W = 2.83176\times10^6$ N, $I_{yy} = 0.449\times10^8$ kg·m².
- **Elevator derivatives:** $C_{X_{\delta_e}} = -3.818\times10^{-6}$, $C_{Z_{\delta_e}} = -0.3648$, $C_{m_{\delta_e}} = -1.444$ (per rad).
- **Sign convention (Etkin):** $\delta_e$ positive is **trailing-edge down**. $C_{m_{\delta_e}}<0$, so a positive $\delta_e$ gives a **nose-down** moment (`de_sign = −1`).

The dimensional derivatives (SI) enter the standard longitudinal equations [2, 3]:

$$
A=\begin{bmatrix}
\frac{X_u}{m} & \frac{X_w}{m} & 0 & -g\cos\theta_0\\[2pt]
\frac{Z_u}{m-Z_{\dot w}} & \frac{Z_w}{m-Z_{\dot w}} & \frac{Z_q+mU_0}{m-Z_{\dot w}} & \frac{-mg\sin\theta_0}{m-Z_{\dot w}}\\[2pt]
\frac{1}{I_{yy}}\!\left[M_u+\frac{M_{\dot w}Z_u}{m-Z_{\dot w}}\right] & \frac{1}{I_{yy}}\!\left[M_w+\frac{M_{\dot w}Z_w}{m-Z_{\dot w}}\right] & \frac{1}{I_{yy}}\!\left[M_q+\frac{M_{\dot w}(Z_q+mU_0)}{m-Z_{\dot w}}\right] & \cdot\\[2pt]
0&0&1&0\end{bmatrix},\qquad
B=\begin{bmatrix}\frac{X_{\delta_e}}{m}\\ \frac{Z_{\delta_e}}{m-Z_{\dot w}}\\ \frac{1}{I_{yy}}\!\left[M_{\delta_e}+\frac{M_{\dot w}Z_{\delta_e}}{m-Z_{\dot w}}\right]\\0\end{bmatrix}
$$

Numerically (from `results/matlab_results.json`, 4 significant figures):

$$
A=\begin{bmatrix}
-0.006866 & 0.01394 & 0 & -9.81\\
-0.09050 & -0.3149 & 235.9 & 0\\
0.0003891 & -0.003362 & -0.4282 & 0\\
0 & 0 & 1 & 0\end{bmatrix},\quad
B=\begin{bmatrix}-5.726\times10^{-5}\\ -5.508\\ -1.157\\ 0\end{bmatrix},\quad
C=\begin{bmatrix}0&0&0&1\end{bmatrix},\ D=0
$$

| State | Meaning | Unit |
|---|---|---|
| $u$ | forward-speed perturbation | m/s |
| $w$ | vertical-speed perturbation ($\alpha \approx w/U_0$) | m/s |
| $q$ | pitch rate | rad/s |
| $\theta$ | pitch angle | rad |
| $\delta_e$ | elevator deflection | rad |

**Units consistency (check 7).** Rows 1–2 of $A$ give m/s², row 3 gives rad/s², and row 4 gives rad/s. $B$ is in (m/s² or rad/s²) per rad. Mass is $m = W/g$ in kg. No degrees appear inside either model; the 1° step is applied as $\pi/180$ rad. `verify.py` rebuilds the 747 from the source's separate **English-unit** data (ft, slug, lbf). It gets the same poles (relative difference $4.7\times10^{-4}$) and the same $G(j\omega)$ (relative difference $1.1\times10^{-3}$). These residuals come from the 4-significant-figure rounding of the source; a unit error would give an O(1) difference.

### 1.3 Boeing 737 model: NASA TSRV at cruise

Source: NASA CR-4268 [4], written by Boeing Commercial Airplane Co. for NASA Langley, Appendix A p. 82, "Nominal flight condition for cruise controller design".

- **Aircraft:** NASA Langley's Transport Systems Research Vehicle (TSRV), a Boeing 737. The flight envelope was taken from the 737-200 operations manual [4, §4.0].
- **How the matrices were made:** Boeing linearised its TSRV simulation with the program MATGEN [4, §4.4], which trims the aircraft and perturbs each state and surface.
- **Flight condition:** condition #159, Mach 0.78, 35,000 ft, $V_{TAS} = 758.85$ ft/s, $V_{CAS} = 264.53$ kt, $W = 110{,}000$ lb, c.g. at 30% MAC, flaps 0, gear up, trim $\alpha_0 = 3.3496°$, dynamic pressure 246.54 lb/ft². This is the condition Boeing chose for its cruise autopilot design.

The matrices are printed in feet and **degrees** ("units are feet and degrees where appropriate" [4]). The states are $U$ (ft/s, body-axis forward speed), $\alpha$ (deg), $Q$ (deg/s), $\theta$ (deg) and $H$ (ft), and the input is $\delta_e$ (deg).

The printed $H$ column of $A$ is identically zero, so altitude feeds nothing back. We drop it; keeping it would only add a pole at $s = 0$ that is unobservable from $\theta$ and would cancel. The printed rigid-body block and the elevator column are

$$
A_{\deg}=\begin{bmatrix}
-0.0422307 & -0.391491 & -0.775813 & -0.560582\\
-0.00279749 & -0.542493 & 0.999048 & 2.47901\times10^{-6}\\
0.0686186 & -2.07439 & -0.907272 & 1.70303\times10^{-4}\\
0 & 0 & 1 & 0\end{bmatrix},\qquad
B_{\deg}=\begin{bmatrix}-0.0661506\\ -0.0321807\\ -2.97967\\ 0\end{bmatrix}
$$

To keep units consistent with the other models, we convert the angles to radians. With $T = \text{diag}(1, d, d, d)$ and $d = \pi/180$: $A = T A_{\deg} T^{-1}$, $B = T B_{\deg}/d$. Because $\Theta/\Delta_e$ is dimensionless, $G(s)$ is unchanged; this is verified to $3\times10^{-15}$.

| State | Meaning | Unit (as analysed) |
|---|---|---|
| $u$ | forward-speed perturbation (body axis) | ft/s |
| $\alpha$ | angle-of-attack perturbation | rad |
| $q$ | pitch rate | rad/s |
| $\theta$ | pitch angle | rad |
| $\delta_e$ | elevator deflection | rad |

**How the units were verified (check 7).**

- *Angles are in degrees.* The gravity term must satisfy $-A_{14} = g\cos\theta_0$. With the printed number taken per degree, $0.560582 \times 180/\pi = 32.1190$ ft/s², and $g\cos(3.3496°) = 32.1190$ ft/s² (relative difference $1.6\times10^{-6}$).
- *Altitude row is consistent.* The printed $H$ row gives $-A_{52}\times 57.3 = 13.2435 \times 57.3 = 758.85$ ft/s, which is $V_{TAS}$.
- *Which source was checked.* All digits were read from the scanned page and cross-checked against the source's own structure: the gust inputs in $B$ are exactly $-A_{:,1}$ (UG) and $-A_{:,2}$ (ALFG).

**Sign convention.** $B_{3} = -2.97967$ (deg/s²)/deg $< 0$, so a positive $\delta_e$ produces a nose-down pitch acceleration. That is **trailing-edge-down positive**, the standard convention (`de_sign = −1`).

### 1.4 Official model: Boeing 737-800 team model (L. Chen, corrected)

Source: `../lisa_model/pitch_model.m` [5]. This is Lisa Chen's model with the corrections documented in `../lisa_model/CHANGES.md`.

- **Construction.** Dimensional derivatives from Nelson's formulas [6], with mass, inertia and geometry from the Wolfram System Modeler Boeing737800 model.
- **Flight condition.** Cruise at Mach 0.78, 10,668 m (35,000 ft), ISA, $U_0 = 231.3$ m/s, $\rho = 0.3796$ kg/m³, $m = 66{,}361$ kg, $I_y = 3{,}394{,}953$ kg·m².
- **States and input.** $x = [u, w, q, \theta]^T$ in m/s, m/s, rad/s and rad; $\delta_e$ in rad.
- **Sign convention.** Trailing-edge-down positive, so a positive $\delta_e$ gives a nose-down moment ($M_{\delta_e} < 0$, `de_sign = −1`).

$$
A=\begin{bmatrix}
-0.005770 & 0.02593 & 0 & -9.81\\
-0.1507 & -0.3326 & 231.3 & 0\\
6.835\times10^{-5} & -0.009398 & -0.5662 & 0\\
0 & 0 & 1 & 0\end{bmatrix},\qquad
B=\begin{bmatrix}0\\ -8.2554\\ -2.6131\\ 0\end{bmatrix},\qquad
C=\begin{bmatrix}0&0&0&1\end{bmatrix},\ D=0
$$

**What the corrections changed.** The original script left out three things Nelson includes, and computed η_H with the wrong formula:

- *Compressibility term* $C_{L_u} = M^2/(1-M^2)\,C_{L_0}$ in $Z_u$ was missing.
- *Downwash-lag term* $M_{\dot w}$ (from $C_{m_{\dot\alpha}}$) was missing from the pitch equation.
- *Tail efficiency* $\eta_H$ was computed from an Oswald span-efficiency fit. It is now an explicit assumption, $\eta_H = 1.0$.

**Units consistency (check 7).** The model is SI throughout. It passes these checks:
- $U_0 = M\,a_{ISA}(h) = 231.30$ m/s
- $\rho = \rho_{ISA}(h) = 0.3796$ kg/m³
- $-A_{14} = g$
- $A_{23} = U_0$

**Caveats.**
- Several aerodynamic coefficients ($C_{D_0}$, $C_{L_\alpha}$, $C_{D_\alpha}$, $C_{m_\alpha}$, $C_{m_M}$, the tail lift slope) and $\eta_H$ are still unsourced. They are listed in `CHANGES.md`.
- The drag-vs-speed derivative $C_{D_u}$ is set to 0 until it is sourced.

The NASA 737 model (Section 1.3) is at the same Mach and altitude, which makes it a useful cross-check (Section 3.2).

---

## 2. Transfer function $G(s) = \Theta(s)/\Delta_e(s) = C(sI-A)^{-1}B + D$

### 2.1 Symbolic derivation (3-state model)

Write $A$ with symbols $a_{ij}$ and $B = [b_1,\, b_2,\, 0]^T$. The Laplace-domain equations, with zero initial conditions, are

$$
(s-a_{11})\,\alpha - a_{12}\,\hat q = b_1\,\delta_e,\qquad
-a_{21}\,\alpha + (s-a_{22})\,\hat q = b_2\,\delta_e,\qquad
s\,\theta = a_{32}\,\hat q .
$$

Solve the first two equations for $\hat q$ by Cramer's rule:

$$
\frac{\hat q(s)}{\delta_e(s)} = \frac{b_2\,s + (a_{21}b_1 - a_{11}b_2)}{(s-a_{11})(s-a_{22}) - a_{12}a_{21}} .
$$

Then $\theta = (a_{32}/s)\,\hat q$ gives

$$
\boxed{\,G(s) = \frac{a_{32}\left[b_2\,s + (a_{21}b_1 - a_{11}b_2)\right]}{s\left[s^2 - (a_{11}+a_{22})\,s + (a_{11}a_{22} - a_{12}a_{21})\right]}\,}
$$

Substituting the numbers:

- $a_{32}b_2 = 56.7(0.0203) = 1.15101$
- $a_{32}(a_{21}b_1 - a_{11}b_2) = 56.7\left[(-0.0139)(0.232) + (0.313)(0.0203)\right] = 0.177420$
- $-(a_{11}+a_{22}) = 0.739$
- $a_{11}a_{22} - a_{12}a_{21} = 0.133338 + 0.78813 = 0.921468$

$$
G_{\text{CTMS}}(s) = \frac{1.15101\,s + 0.177420}{s^3 + 0.739\,s^2 + 0.921468\,s}
= \frac{1.15101\,(s + 0.154143)}{s\,(s^2 + 0.739\,s + 0.921468)}
$$

This agrees with MATLAB's `tf(ss(A,B,C,D))` to $2.5\times10^{-15}$ (check 1). The coefficients CTMS prints ($1.151,\ 0.1774;\ 1,\ 0.739,\ 0.921,\ 0$) are this result rounded to 3–4 significant figures (largest relative difference $5.1\times10^{-4}$).

### 2.2 Numerical (all four models)

For any SISO model with $D=0$, $\det(sI-A+BC) = \det(sI-A)\,[1 + C(sI-A)^{-1}B]$. So the numerator is $\text{poly}(A-BC)-\text{poly}(A)$ and the denominator is $\text{poly}(A)$. This route is independent of `tf()`. It matched `tf()` to $6\times10^{-16}$ (CTMS) and $2\times10^{-14}$ (747).

$$
G_{747}(s) = \frac{-1.156922\,s^2 - 0.353750\,s - 0.0038642}{s^4 + 0.749944\,s^3 + 0.934199\,s^2 + 0.0094482\,s + 0.0041864}
$$

$$
= \frac{-1.156922\,(s+0.294424)(s+0.0113443)}{(s^2 + 0.743367\,s + 0.924782)\,(s^2 + 0.0065778\,s + 0.0045269)}
$$

$$
G_{737}(s) = \frac{-2.97967\,s^2 - 1.680068\,s - 0.0641632}{s^4 + 1.491996\,s^3 + 2.677798\,s^2 + 0.205903\,s + 0.0241174}
$$

$$
= \frac{-2.97967\,(s+0.522642)(s+0.0412016)}{(s^2 + 1.41683\,s + 2.56189)\,(s^2 + 0.0751654\,s + 0.00941392)}
$$

**Official team model (737-800):**

$$
G_{738}(s) = \frac{-2.613101\,s^2 - 0.806608\,s - 0.0147928}{s^4 + 0.904608\,s^3 + 2.371155\,s^2 + 0.0161023\,s + 0.0141182}
$$

$$
= \frac{-2.613101\,(s+0.289097)(s+0.0195817)}{(s^2 + 0.900068\,s + 2.36109)\,(s^2 + 0.00454043\,s + 0.00597952)}
$$

For this model the det-formula coefficients match `tf()` to $1.8\times10^{-15}$.

The leading minus signs of $G_{747}$, $G_{737}$ and $G_{738}$ reflect the trailing-edge-down convention: a positive $\delta_e$ pitches the nose down. For the 737, the det-formula numerator and denominator match `tf()` to $4.3\times10^{-15}$.

---

## 3. Poles, zeros and modes

| Model | Poles [rad/s] | Zeros [rad/s] |
|---|---|---|
| CTMS 3-state | $0,\ -0.3695 \pm 0.885967j$ | $-0.154143$ |
| 747 4-state | $-0.371683 \pm 0.886924j,\ -0.00328889 \pm 0.067202j$ | $-0.294424,\ -0.0113443$ |
| 737 4-state (NASA) | $-0.708415 \pm 1.43528j,\ -0.0375827 \pm 0.0894509j$ | $-0.522642,\ -0.0412016$ |
| **737-800 team** | $-0.450034 \pm 1.46920j,\ -0.00227022 \pm 0.077294j$ | $-0.289097,\ -0.0195817$ |

`eig(A)` equals `pole(G)` to $\le 8\times10^{-16}$ for all four models. `minreal` removes no pole, so there are **no pole-zero cancellations**: every mode is both controllable from $\delta_e$ and visible in $\theta$ (check 2). In the 747, the zero at $-0.0113$ lies near the phugoid poles but does not cancel them; they are $0.0677$ rad/s apart (`verify.py`).

![CTMS pole-zero map](figures/ctms3_pzmap.png)

![747 pole-zero map](figures/b747_pzmap.png)

![737 pole-zero map](figures/b737_pzmap.png)

![737-800 team model pole-zero map](figures/b738_pzmap.png)

### 3.1 Mode table

The values of $\omega_n$ and $\zeta$ are computed **by hand** from each quadratic factor $s^2 + 2\zeta\omega_n s + \omega_n^2$ of the characteristic polynomial: $\omega_n = \sqrt{c_0}$, $\zeta = c_1/(2\sqrt{c_0})$. They are then compared with `damp()` (check 3). Other columns: $\omega_d = \omega_n\sqrt{1-\zeta^2}$, period $T = 2\pi/\omega_d$, time to half amplitude $t_{1/2} = \ln 2/(\zeta\omega_n)$.

| Model | Mode | Quadratic factor | $\omega_n$ [rad/s] | $\zeta$ | $\omega_d$ [rad/s] | Period [s] | $t_{1/2}$ [s] |
|---|---|---|---|---|---|---|---|
| CTMS | Short period | $s^2 + 0.739s + 0.921468$ | 0.95993 | 0.38492 | 0.88597 | 7.092 | 1.876 |
| CTMS | Pitch integrator | $s$ | 0 | – | – | – | – (never decays) |
| 747 | Short period | $s^2 + 0.743367s + 0.924782$ | 0.96166 | 0.38650 | 0.88692 | 7.084 | 1.865 |
| 747 | Phugoid | $s^2 + 0.0065778s + 0.0045269$ | 0.06728 | 0.04888 | 0.06720 | 93.497 | 210.75 |
| 737 | Short period | $s^2 + 1.41683s + 2.56189$ | 1.60059 | 0.44260 | 1.43528 | 4.378 | 0.978 |
| 737 | Phugoid | $s^2 + 0.0751654s + 0.00941392$ | 0.09703 | 0.38735 | 0.08945 | 70.242 | 18.443 |
| **737-800 team** | Short period | $s^2 + 0.900068s + 2.36109$ | 1.53658 | 0.29288 | 1.46920 | 4.277 | 1.540 |
| **737-800 team** | Phugoid | $s^2 + 0.00454043s + 0.00597952$ | 0.07733 | 0.02936 | 0.07729 | 81.289 | 305.32 |

The 747 roots reproduce the eigenvalues listed in the source file [3] ($-3.2889\times10^{-3} \pm 6.7202\times10^{-2}j$ and $-3.7168\times10^{-1} \pm 8.8692\times10^{-1}j$) to a relative error of $4.8\times10^{-6}$.

**Why each label.** The modes were labelled from their eigenvectors, normalised as in [3] ($u/U_0$, $\alpha$, $\hat q$, $\theta$, scaled to $|\theta| = 1$):

- **Short period** (747 eigenvector: $|u/U_0| = 0.029$, $|\alpha| = 1.080$; 737: $|u/U_0| = 0.063$, $|\alpha| = 1.105$; team: $|u/U_0| = 0.011$, $|\alpha| = 1.042$). The faster, well-damped pair. Its motion is angle of attack and pitch together, at almost constant speed. This is the aircraft rotating about its centre of gravity, set by the static stability $M_\alpha$ and pitch damping $M_q$. The CTMS model holds speed fixed by assumption, so its single oscillatory pair can only be the short period. It matches the 747 short period to 0.2% in $\omega_n$ and 0.4% in $\zeta$.
- **Phugoid** (747: $|u/U_0| = 0.617$, $|\alpha| = 0.036$; 737: $|u/U_0| = 0.449$, $|\alpha| = 0.157$; team: $|u/U_0| = 0.547$, $|\alpha| = 0.016$). The slow, lightly damped pair. Angle of attack stays almost constant while speed and pitch attitude trade, as kinetic and potential energy exchange. Lanchester's estimate $\omega_p \approx \sqrt2\,g/U_0 = 0.0588$ rad/s (period 106.8 s) has the right order of magnitude (exact: 0.0673 rad/s, period 93.5 s).
- **Pole at $s=0$** (CTMS only). This is not an oscillatory mode. It is the kinematic integrator $\dot\theta = 56.7\,\hat q$. In the 3-state model nothing feeds $\theta$ back into the forces, because there is no gravity term without a speed state. So pitch attitude simply integrates pitch rate.

### 3.2 Sanity ranges (check 6)

| Quantity | Expected (jet transport) | CTMS | 747 | 737 (NASA) | **737-800 team** |
|---|---|---|---|---|---|
| Short-period $\omega_n$ | 1–5 rad/s | 0.960 **FLAG** | 0.962 **FLAG** | 1.601 Pass | 1.537 Pass |
| Short-period $\zeta$ | 0.3–0.8 | 0.385 Pass | 0.387 Pass | 0.443 Pass | 0.293 **FLAG** |
| Phugoid period | 30–120 s | – | 93.5 Pass | 70.2 Pass | 81.3 Pass |
| Phugoid $\zeta$ | < 0.2 | – | 0.049 Pass | 0.387 **FLAG** | 0.029 Pass |

Each flag was investigated by re-checking the source and the units, as required. The ranges were not changed.

**Flag 1: 747 and CTMS short-period $\omega_n$ about 4% below 1 rad/s.**

1. The computed 747 short-period root matches the eigenvalue printed in the source file itself (0.96166 rad/s, 0.3865) to $4.8\times10^{-6}$.
2. The independent English-unit rebuild gives the same root, so this is not a unit error.
3. The CTMS model, built from different published numbers, gives the same 0.960 rad/s.

The low frequency is physical for this flight condition. At 40,000 ft the density is $\rho = 0.3045$ kg/m³, about a quarter of sea level, which scales down $M_\alpha$ and $M_q$. The 747 also has a very large pitch inertia ($I_{yy} = 4.49\times10^7$ kg·m²). Both effects lower $\omega_n \approx \sqrt{-U_0 M_w/I_{yy}}$. The much smaller 737 sits well inside the range (1.60 rad/s), which supports this explanation.

**Flag 2: 737 phugoid $\zeta = 0.387$, above 0.2.**

1. *Not a unit error.* The gravity and altitude checks of Section 1.3 pass to $\le 3.4\times10^{-6}$, and the degree and radian versions give identical $G(j\omega)$.
2. *Not a transcription error.* Every digit was read from the scan and cross-checked against the gust columns of $B$.
3. *Explained by the speed damping $X_u = A_{11} = -0.0422$ s⁻¹.* This is 6.2× the 747's ($-0.00687$ s⁻¹). The classical two-state phugoid approximation $s^2 - X_u s + 2g^2/U_0^2$ gives $\omega_p \approx \sqrt2\,g/U_0 = 0.0600$ rad/s and $\zeta_p \approx -X_u/(2\omega_p) = 0.352$, close to the exact 0.387 (`verify.py`).

So the high damping comes directly from the source's large drag-due-to-speed term. A plausible physical cause is compressibility drag rise at Mach 0.78, but CR-4268 does not discuss it, so this is our interpretation. The value is kept as a documented flag.

**Flag 3: team model short-period $\zeta = 0.293$, about 2% below 0.3.**

1. *Not a coding or unit error.* The model passes the ISA and kinematic unit checks (Section 1.4), and an independent Python rebuild from Nelson's formulas matches it to $4\times10^{-16}$.
2. *It depends on assumed inputs.* With $\eta_H$ = 0.8, 0.9 and 1.0, $\zeta$ = 0.258, 0.275 and 0.293 (`lisa_model/CHANGES.md`). $\eta_H = 1.0$ is already the upper end.
3. *Its pitch damping is tail-only.* $C_{m_q}$ and $C_{m_{\dot\alpha}}$ include only the horizontal-tail contribution (Nelson's tail formulas), and $Z_{\dot w}$ and $Z_q$ are neglected. Wing and fuselage contributions to $C_{m_q}$ normally add damping, so the model likely under-predicts $\zeta$. That is our interpretation, not a sourced value.

The value is kept as a documented flag.

**Cross-check against the NASA 737 at the same Mach and altitude.**

| Quantity | Team | NASA | Agreement |
|---|---|---|---|
| Short-period $\omega_n$ | 1.537 rad/s | 1.601 rad/s | within 4% |
| Short-period $\zeta$ | 0.29 | 0.44 | team lower |
| Phugoid period | 81 s | 70 s | similar |
| Phugoid $\zeta$ | 0.029 | 0.387 | very different |
| Speed damping $X_u$ | −0.00577 s⁻¹ | −0.0422 s⁻¹ | team 7.3× smaller |

- The short-period frequency agrees within 4%, and the phugoid periods are similar.
- The phugoid damping differs by more than 10×. It follows the speed damping: the team model has $C_{D_u} = 0$ because that term is still unsourced.
- The weights also differ (66,361 kg ≈ 146,300 lb vs 110,000 lb), and the airframes do too (737-800 vs the NASA research 737).

So the team model's short-period frequency looks credible. Its damping values, and especially the phugoid damping, depend on the coefficients still to be sourced.

---

## 4. Step response to a +1° elevator step

The input is $\delta_e(t) = (\pi/180)\,\mathbf 1(t)$ rad; plots show $\theta$ in degrees.

### 4.1 CTMS model: pure integrator, no steady state

![CTMS step response](figures/ctms3_step.png)

The pole at $s=0$ means $\Theta(s) = G(s)\,\delta_0/s$ has a **double** pole at the origin. The final value theorem applies to $\theta$ only if $s\Theta(s)$ has all its poles in the open left half-plane, and here it does not. So **there is no steady-state $\theta$**. Instead, apply the final value theorem to the pitch **rate**:

$$
\lim_{t\to\infty}\dot\theta(t) = \lim_{s\to0} s\cdot sG(s)\frac{\delta_0}{s} = \delta_0\,\frac{0.177420}{0.921468} = 0.192541\,\delta_0 \;\;[\text{s}^{-1}]
$$

For $\delta_0 = 1°$, $\theta$ approaches a **ramp of 0.192541 °/s**. A line fit to the simulation over 300–400 s gives 0.192541 °/s (relative error $1.8\times10^{-12}$), and the scipy simulation gives the same (check 5b).

- **Direction (check 5a):** $\theta(2\text{ s}) = +1.269°$. The nose goes **up**, as the CTMS sign convention (positive $\delta_e$ = nose-up) predicts.
- **Early transient:** the short-period wiggle (about 7 s period, $\zeta = 0.385$) is visible over the first 10 s. After that, the response becomes the ramp.
- CTMS itself notes the open-loop response does not meet the design criteria and is "unstable" [1]. Strictly, it is marginally stable: a bounded input gives an unbounded output, so it is not BIBO stable.

### 4.2 747 model: stable, with a final value

![747 step response](figures/b747_step.png)

All four poles are in the open left half-plane, so the final value theorem applies:

$$
\theta_{ss} = \lim_{s\to0} s\,G(s)\frac{\delta_0}{s} = G(0)\,\delta_0 = \frac{-0.0038642}{0.0041864}\,\delta_0 = -0.92302\,\delta_0
$$

For $\delta_0 = 1°$, $\theta_{ss} = -0.92302°$. The simulation at $t = 6000$ s gives $-0.92302°$ (relative error $1.5\times10^{-8}$, check 5b).

- **Direction (check 5a):** $\theta(2\text{ s}) = -1.406°$. The nose goes **down**, as the trailing-edge-down convention predicts.
- **First ~5 s:** the short-period transient. Pitch drops quickly with a small hesitation near 5 s.
- **After that:** the phugoid dominates. $\theta$ overshoots to $-6.14°$ at 22.6 s, swings to $+3.55°$ at 69.3 s, and then oscillates with a 93.5 s period. It halves in amplitude only every 211 s (about 2.25 cycles). The $4/(\zeta\omega_n)$ settling-time estimate is about 1216 s, roughly 20 minutes.

### 4.3 737 model (NASA): stable, well-damped phugoid

![737 step response](figures/b737_step.png)

All poles are in the open left half-plane, so

$$
\theta_{ss} = G(0)\,\delta_0 = \frac{-0.0641632}{0.0241174}\,\delta_0 = -2.66045\,\delta_0 .
$$

For $\delta_0 = 1°$, $\theta_{ss} = -2.66045°$. MATLAB at $t = 6000$ s gives $-2.66045°$ (relative error $2.7\times10^{-14}$), and scipy gives the same (check 5b).

- **Direction (check 5a):** $\theta(2\text{ s}) = -2.106°$. The nose goes **down**, as the trailing-edge-down convention predicts.
- **Short period:** a quicker transient than the 747's (period 4.4 s, half amplitude in 0.98 s).
- **Phugoid:** $\theta$ dips to its minimum of $-5.66°$ at 16.5 s, then oscillates with a 70 s period. Because $\zeta = 0.39$, the oscillation is mostly gone within about two cycles ($4/\zeta\omega_n \approx 106$ s), very different from the 747's 20-minute phugoid.

### 4.4 Official 737-800 team model: stable, lightly damped phugoid

![737-800 team model step response](figures/b738_step.png)

All poles are in the open left half-plane, so

$$
\theta_{ss} = G(0)\,\delta_0 = \frac{-0.0147928}{0.0141182}\,\delta_0 = -1.04778\,\delta_0 .
$$

For $\delta_0 = 1°$, $\theta_{ss} = -1.04778°$. MATLAB at $t = 6000$ s gives $-1.04778°$ (relative error $4.7\times10^{-6}$; the slow phugoid is not quite gone), and scipy gives $-1.047778°$ (check 5b).

- **Direction (check 5a):** $\theta(2\text{ s}) = -1.995°$. The nose goes **down**, as the trailing-edge-down convention predicts.
- **Short period:** a 4.3 s period with a visible overshoot (second-order estimate 38%), halving in 1.5 s.
- **Phugoid:** $\theta$ reaches $-5.22°$ at 20.1 s and $+2.76°$ at 60.8 s, then oscillates with an 81 s period. It halves only every 305 s (3.8 cycles), so the $4/\zeta\omega_n$ settling estimate is about 1760 s, roughly half an hour.

---

## 5. Frequency response and margins

The margins are those of $G$ as the open-loop transfer function in a unity negative-feedback loop on $\theta$, written in the nose-up-positive form ($G$ for CTMS, $-G$ for the 747 and 737).

For the trailing-edge-down models, `margin(G)` returns meaningless results because the negative DC gain starts the phase at ±180°:
- 747: GM 0.70 dB at 0 rad/s, PM 22.3° at 0.0046 rad/s
- 737 (NASA): GM −8.50 dB at 0 rad/s, PM −129.2°
- 737-800 team: GM −0.41 dB at 0 rad/s, PM −143.8°

That is why the Bode plots and the table use $-G$.

| Model | Gain margin | Phase margin | Gain crossover |
|---|---|---|---|
| CTMS, $G$ | ∞ (phase never reaches −180° at finite $\omega$) | 46.92° | 1.267 rad/s |
| 747, $-G$ | ∞ | 39.93° | 1.280 rad/s |
| 737 (NASA), $-G$ | ∞ | 50.82° | 1.970 rad/s |
| **737-800 team, $-G$** | ∞ | 36.15° | 2.060 rad/s |

![CTMS Bode plot](figures/ctms3_bode.png)

![747 Bode plot](figures/b747_bode.png)

![737 Bode plot](figures/b737_bode.png)

![737-800 team model Bode plot](figures/b738_bode.png)

- **CTMS:** the magnitude falls at −20 dB/decade at low frequency because of the integrator, which gives infinite DC gain. The phase starts at −90°. Above the short-period frequency, the slope is −40 dB/decade and the phase tends to −180°.
- **747:** the DC gain is finite ($|G(0)| = 0.923$, −0.70 dB). There is a sharp **+35.3 dB resonant peak at the phugoid frequency (0.0673 rad/s)**, a consequence of $\zeta = 0.049$. Above about 1 rad/s the response matches the CTMS model closely.
- **737:** the DC gain is $|G(0)| = 2.660$ (+8.50 dB). The phugoid peak is a broad, low **+19.05 dB at 0.0953 rad/s**, much smaller than the 747's because the 737 phugoid is far better damped. The short-period break and gain crossover sit higher (about 1.6 and 1.97 rad/s), and the phase margin is the largest of the four.
- **737-800 team:** the DC gain is $|G(0)| = 1.048$ (+0.41 dB). Like the 747, it has a sharp **+37.55 dB phugoid peak at 0.0773 rad/s** ($\zeta = 0.029$). Its phase margin, 36.15° at 2.060 rad/s, is the smallest of the four, because its short period is the least damped.

$|G(j\omega)|$ and $\angle G(j\omega)$ at the check frequencies (MATLAB; `verify.py` agrees to $\le 9\times10^{-15}$ relative and $\le 5\times10^{-13}$°):

| $\omega$ [rad/s] | CTMS $\lvert G\rvert$ | CTMS $\angle G$ [°] | 747 $\lvert G\rvert$ | 747 $\angle G$ [°] | 737 $\lvert G\rvert$ | 737 $\angle G$ [°] | Team $\lvert G\rvert$ | Team $\angle G$ [°] |
|---|---|---|---|---|---|---|---|---|
| 0.01 | 19.29601 | −86.7477 | 1.258919 | −137.9703 | 2.758690 | −170.1922 | 1.197236 | −151.6273 |
| 0.1 | 2.312684 | −61.6618 | 7.155980 | 104.4952 | 8.899467 | 160.8031 | 8.556471 | 102.2523 |
| 1 | 1.567095 | −104.8287 | 1.621548 | 67.5451 | 1.606236 | 112.1745 | 1.677296 | 129.5394 |
| 10 | 0.011586 | −176.6175 | 0.011650 | 2.5771 | 0.030305 | 5.4761 | 0.026663 | 3.5247 |

(747, 737 and team phases are for $G$ as published, trailing-edge-down, wrapped to $(-180°, 180°]$.)

---

## 6. Reduced-order approximations

The team model's two modes are well separated: the short period at 1.54 rad/s is about 20× faster than the phugoid at 0.077 rad/s. That separation justifies three classical simplifications [6]. Each is built automatically from the team model's $A$ and $B$ in `model_params.m` and `open_loop_analysis.m`, so each updates whenever Lisa's model changes.

### 6.1 Short-period approximation ($u \approx 0$)

**Assumption.** Speed hardly changes during the fast pitching motion: in the full model's short-period eigenvector, $|u/U_0| = 0.011$ against $|\alpha| = 1.04$. Deleting the $u$ row and column leaves $x = [w, q, \theta]^T$:

$$
\dot w = Z_w w + U_0 q + Z_{\delta_e}\delta_e,\qquad
\dot q = M'_w w + M'_q q + M'_{\delta_e}\delta_e,\qquad
\dot\theta = q
$$

Here the primes denote the $M_{\dot w}$-augmented entries of the team $A$ and $B$. The $[w, q]$ block gives the closed forms

$$
\omega_{n,sp}^2 = Z_w M'_q - U_0 M'_w = 2.3621,\qquad 2\zeta_{sp}\omega_{n,sp} = -(Z_w + M'_q) = 0.8988 .
$$

These give $\omega_{n,sp} = 1.5369$ rad/s and $\zeta_{sp} = 0.2924$, matching the reduced model's eigenvalues to $4\times10^{-16}$. The transfer function is

$$
G_{sp}(s) = \frac{-2.6131\,(s + 0.3029)}{s\,(s^2 + 0.8988\,s + 2.3621)} .
$$

**Accuracy against the full model.**
- $\omega_n$ within +0.02% and $\zeta$ within −0.2%.
- The step response is indistinguishable for the first ~5 s (θ(2 s) = −1.996° vs −1.995°).
- Phase margin is 36.16° at 2.060 rad/s, against 36.15° at 2.060 rad/s for the full model.

**What it loses.** With $u$ frozen, nothing restores pitch attitude. θ becomes a pure integrator and ramps at −0.335 °/s per degree of elevator, so there is no steady state. This is the same structure as the CTMS model.

**Use it for** pitch-attitude loop design near crossover (~2 rad/s). **Do not use it for** anything slower than about 5 s.

![Short-period approximation step response](figures/b738sp_step.png)

### 6.2 Phugoid approximation

**Assumption.** During the slow motion, the short-period states $w$ and $q$ settle almost instantly ($\dot w \approx 0$, $\dot q \approx 0$). Both equations become algebraic constraints. Solving them for $w$ and $q$ and substituting leaves $x = [u, \theta]^T$:

$$
A_{ph} = A_{11} - A_{12}A_{22}^{-1}A_{21},\qquad B_{ph} = B_1 - A_{12}A_{22}^{-1}B_2
$$

$$
G_{ph}(s) = \frac{-0.33510\,s - 0.006263}{s^2 + 0.006533\,s + 0.005977}
$$

**Accuracy against the full model.**
- Phugoid frequency 0.07731 rad/s (−0.03%) and period 81.3 s (exact to 0.1 s).
- DC gain is exactly the full model's, −1.0478 (relative difference $3\times10^{-15}$). This is a general property of quasi-steady reduction.
- Damping is over-predicted: 0.0423 vs 0.0294.
- The fast dynamics are missing, so θ(2 s) = −0.68° vs −1.995°. Its Bode plot (88° phase margin at 0.35 rad/s) is **not** meaningful for control design above about 0.5 rad/s.

**Nelson's closed-form version** goes further: it holds $\alpha$ constant ($w = 0$) and drops the moment equation. That gives the hand formulas

$$
\omega_p \approx \sqrt{-g Z_u/U_0} = 0.07995\ \text{rad/s}\ (+3.4\%),\qquad \zeta_p \approx -X_u/(2\omega_p) = 0.0361 .
$$

These are a good *mode* estimate. As an *elevator-to-pitch* model, however, Nelson's form fails: with the elevator entering only through $Z_{\delta_e}$, its DC gain is **+0.032**, the wrong sign and 33× too small. The elevator controls pitch through the moment equation, and that is exactly the equation this form discards. This is why the input-output phugoid model above keeps the moment equation as a quasi-steady constraint.

### 6.3 Lanchester estimate

**Assumption.** Lanchester's estimate has no drag ($X_u = 0$) and lift proportional to dynamic pressure with no compressibility ($Z_u = -2g/U_0$). The aircraft then trades kinetic and potential energy with no losses:

$$
\dot u = -g\,\theta,\qquad \dot\theta = \frac{2g}{U_0^2}\,u
\quad\Rightarrow\quad \omega_p = \sqrt2\,\frac{g}{U_0} = 0.05998\ \text{rad/s}\ (T = 104.8\ \text{s}),\quad \zeta_p = 0 .
$$

It is 22% low on frequency, because the corrected team model's compressibility term $C_{L_u}$ stiffens the phugoid, and it predicts no damping. It has no elevator path, so it serves as a back-of-envelope check, not an input-output model.

### 6.4 Comparison

| Model | SP $\omega_n$ [rad/s] | SP $\zeta$ | Phugoid $\omega_n$ [rad/s] | Phugoid $\zeta$ | Phugoid period [s] | $G(0)$ | Phugoid $\omega_n$ error |
|---|---|---|---|---|---|---|---|
| Full 4-state team model | 1.53658 | 0.2929 | 0.07733 | 0.0294 | 81.3 | −1.0478 | – |
| Short-period approximation | 1.53690 | 0.2924 | – | – | – | none (ramp) | – |
| Phugoid approximation (quasi-steady) | – | – | 0.07731 | 0.0423 | 81.3 | −1.0478 | −0.03% |
| Nelson phugoid closed form | – | – | 0.07995 | 0.0361 | 78.6 | +0.032 (invalid) | +3.4% |
| Lanchester estimate | – | – | 0.05998 | 0 | 104.8 | – | −22.4% |

![Reduced-order approximations vs full model](figures/reduced_models.png)

**Takeaway.**
- The short-period approximation is essentially exact for the fast dynamics and is the natural design model for a pitch-attitude controller.
- The quasi-steady phugoid model captures the slow oscillation's frequency and the steady-state gain, but not its damping.
- The Lanchester estimate only gives the order of magnitude of the phugoid frequency.
- Damping is the quantity every simplification gets least right. It is also the quantity that depends most on the team model's unsourced coefficients (Section 3.2).

Generic figures for each reduced model are also generated: `figures/b738sp_{pzmap,bode}.png` and `figures/b738ph_{step,pzmap,bode}.png`.

---

## 7. Open-loop block diagram

![Open-loop block diagram](figures/block_diagram.png)

$$
\Theta(s) = G(s)\left[\Delta_e(s) + D(s)\right]
$$

Turbulence is modelled as an **input disturbance** $d$, an equivalent elevator deflection (rad) that adds to the command before the airframe dynamics. With no feedback path, the disturbance passes to $\theta$ through exactly the same $G(s)$ as the pilot's command. The open-loop aircraft does nothing to attenuate it.

---

## 8. Physical interpretation

Each mode is described for the **official 737-800 team model** first, then compared with the NASA 737 at the same Mach and altitude, and with the 747 at 40,000 ft.

**Short period (team: 4.3 s period, $\zeta = 0.29$; NASA 737: 4.4 s, $\zeta = 0.44$; 747: 7.1 s, $\zeta = 0.39$).** This is what a pilot feels right after a stick input or a gust: the nose pitches and the angle of attack changes, at nearly constant speed.
- *Team model:* a quick, noticeably springy nose bobble. A second-order system with $\zeta = 0.29$ overshoots about 38%, and the motion halves in 1.5 s (0.36 of a cycle).
- *NASA 737:* crisper (about 21% overshoot, half amplitude in under a second).
- *747:* slower and springier (about 27% overshoot, half amplitude in 1.9 s, $\omega_n < 1$ rad/s).

**Phugoid (team: 81 s period, $\zeta = 0.03$; NASA 737: 70 s, $\zeta = 0.39$; 747: 93.5 s, $\zeta = 0.05$).** This is a slow, roller-coaster-like exchange of altitude and speed. The nose rises, the aircraft climbs and slows, then the nose drops and it dives and speeds up again.
- *Team model:* each swing lasts about 1.4 minutes and barely decays (half amplitude after 305 s, about 3.8 swings). Left alone, the aircraft porpoises in pitch, speed and altitude for many minutes. A 1° elevator step causes a −5.2° pitch excursion before settling at −1.05°.
- *747:* similar behaviour (half amplitude after 211 s). A 1° step gives a 6° excursion and settles at −0.92°.
- *NASA 737 at this cruise point:* its strong speed damping makes the phugoid die out within about two swings (half amplitude after 18 s). As Section 3.2 explains, the team model's much lighter phugoid damping comes mainly from its still-unsourced $C_{D_u} = 0$.

**Pitch integrator (3-state model).** With speed frozen, a constant elevator gives a constant pitch rate, and the attitude keeps rotating (0.19 °/s for each degree of elevator). In this model the aircraft has no preferred attitude. Holding $\theta$ needs constant correction.

**Why this aircraft needs feedback control.**

1. *No attitude hold.* In the 3-state model, a constant command or a constant disturbance $d$ makes $\theta$ ramp without bound, so the system is not BIBO stable. In the 4-state models, the steady pitch is set indirectly through speed and flight path: $G(0) = -1.05$ (team), $-2.66$ (NASA 737) and $-0.92$ (747). A fixed elevator position therefore does not give a chosen pitch angle, and any change in trim, thrust or a steady disturbance moves it.
2. *Poor transients.* CTMS's targets are less than 10% overshoot, less than 2 s rise time, less than 10 s settling and less than 2% steady-state error [1].
   - The open-loop short period overshoots 21% (NASA 737) to 38% (team model), missing the overshoot target.
   - The team model's phugoid needs about 1760 s to settle ($4/\zeta\omega_n$), far beyond 10 s.
   - The CTMS model has no steady state at all.
3. *No disturbance rejection.* Turbulence enters through the same $G(s)$ as the command (Section 7). It is amplified near the phugoid frequency (+37.5 dB for the team model, +35 dB for the 747, +19 dB for the NASA 737) and, in the 3-state model, accumulates through the integrator.
4. *Good starting point.* All four models have infinite gain margin, 36–51° phase margin with crossover between 1.27 and 2.06 rad/s, all poles in the closed left half-plane, and minimum-phase zeros. The team model has the smallest phase margin (36.15° at 2.06 rad/s). A feedback loop on $\theta$ (designed by a teammate) can add damping and remove steady-state error without fighting a non-minimum-phase response.

---

## 9. Verification

All checks were run with tools: MATLAB checks in `open_loop_analysis.m` (output in `results/tables.md`), and Python checks in `verify.py` (output in `results/verify_results.md`), which rebuilds all four models independently (the team model from Nelson's formulas, with the inputs re-typed) and reads MATLAB output only for the final comparison.

| Check | Expected | Actual | Pass/Fail |
|---|---|---|---|
| 1 (CTMS) hand-derived $G(s)$ vs `tf(ss)` | rel. err < 1e-6 per coefficient | num 2.50e-15, den 1.50e-16 | Pass |
| 1 (CTMS) det-formula $G(s)$ vs `tf(ss)` | rel. err < 1e-6 | num 6.26e-16, den 0 | Pass |
| 1 (747) det-formula $G(s)$ vs `tf(ss)` | rel. err < 1e-6 | num 2.18e-14, den 0 | Pass |
| 1 (CTMS) closed form vs scipy `ss2tf` (Python) | rel. err < 1e-6 | 2.5e-15 | Pass |
| 2 (CTMS) `eig(A)` vs `pole(G)`; cancellations | equal; none | max diff 2.2e-16; 0 cancelled | Pass |
| 2 (747) `eig(A)` vs `pole(G)`; cancellations | equal; none | max diff 2.8e-16; 0 cancelled | Pass |
| 3 (CTMS) hand $\omega_n,\zeta$ vs `damp()` | diff < 1e-9 | $\omega_n$ 2.2e-16, $\zeta$ 5.6e-17 | Pass |
| 3 (747) hand $\omega_n,\zeta$ vs `damp()` | diff < 1e-9 | $\omega_n$ 2.2e-16, $\zeta$ 1.1e-16 | Pass |
| 4 (CTMS) Python poles vs MATLAB | diff < 1e-4 | 0 | Pass |
| 4 (CTMS) Python $\omega_n$ / $\zeta$ vs MATLAB `damp` | < 1e-4 | 2.3e-16 / 5.6e-17 | Pass |
| 4 (CTMS) $\lvert G(j\omega)\rvert$ at 0.01, 0.1, 1, 10 rad/s | rel. diff < 1e-4 | 2.2e-15 | Pass |
| 4 (CTMS) $\angle G(j\omega)$ at 0.01, 0.1, 1, 10 rad/s | diff < 1e-4° | 5.7e-14° | Pass |
| 4 (CTMS) TF coefficients vs MATLAB | rel. diff < 1e-4 | 2.5e-15 | Pass |
| 4 (747) Python poles vs MATLAB | diff < 1e-4 | 4.7e-16 | Pass |
| 4 (747) Python $\omega_n$ / $\zeta$ vs MATLAB `damp` | < 1e-4 | 6.2e-16 / 2.3e-16 | Pass |
| 4 (747) $\lvert G(j\omega)\rvert$ at 0.01, 0.1, 1, 10 rad/s | rel. diff < 1e-4 | 8.8e-15 | Pass |
| 4 (747) $\angle G(j\omega)$ at 0.01, 0.1, 1, 10 rad/s | diff < 1e-4° | 4.3e-13° | Pass |
| 4 (747) TF coefficients vs MATLAB | rel. diff < 1e-4 | 8.9e-16 | Pass |
| 5a (CTMS) direction of $\theta$ for +1° | up (+), nose-up convention | $\theta(2\,\text{s}) = +1.2689°$ | Pass |
| 5b (CTMS) ramp slope vs pole at 0 (MATLAB) | 0.192541 °/s | 0.192541 °/s (rel. err 1.8e-12) | Pass |
| 5b (CTMS) ramp slope (scipy) | 0.192541 °/s | 0.192541 °/s | Pass |
| 5a (747) direction of $\theta$ for +1° | down (−), trailing-edge-down convention | $\theta(2\,\text{s}) = -1.4059°$ | Pass |
| 5b (747) final value theorem (MATLAB) | −0.92302° | −0.92302° at 6000 s (rel. err 1.5e-8) | Pass |
| 5b (747) final value (scipy) | −0.923022° | −0.923022° | Pass |
| 6 (CTMS) short-period $\omega_n$, $\zeta$ | 1–5 rad/s, 0.3–0.8 | 0.9599 rad/s, 0.3849 | **FLAG** ($\omega_n$ low; source-confirmed, §3.2) |
| 6 (747) short-period $\omega_n$, $\zeta$ | 1–5 rad/s, 0.3–0.8 | 0.9617 rad/s, 0.3865 | **FLAG** ($\omega_n$ low; source-confirmed, §3.2) |
| 6 (747) phugoid period, $\zeta$ | 30–120 s, < 0.2 | 93.50 s, 0.0489 | Pass |
| 7 (747) eigenvalues vs source listing [3] | rel. err < 1e-4 | 4.8e-6 | Pass |
| 7 (747) SI vs English-unit rebuild: poles | rel. diff < 1e-2 (source rounding) | 4.7e-4 | Pass |
| 7 (747) SI vs English-unit rebuild: $G(j\omega)$ | rel. diff < 1e-2 (source rounding) | 1.1e-3 | Pass |
| 7 (747) $U_0$ metric vs English | 774 ft/s = 235.9 m/s | 235.915 m/s | Pass |
| 7 (CTMS) $a_{32} = 2U_0/\bar c$ ⇒ $\hat q$ dimensionless | 56.7 | 56.679 | Pass |
| 1 (737) det-formula $G(s)$ vs `tf(ss)` | rel. err < 1e-6 | num 4.33e-15, den 3.91e-15 | Pass |
| 2 (737) `eig(A)` vs `pole(G)`; cancellations | equal; none | max diff 7.5e-16; 0 cancelled | Pass |
| 3 (737) hand $\omega_n,\zeta$ vs `damp()` | diff < 1e-9 | $\omega_n$ 5.5e-16, $\zeta$ 1.5e-15 | Pass |
| 4 (737) Python poles vs MATLAB | diff < 1e-4 | 9.5e-16 | Pass |
| 4 (737) Python $\omega_n$ / $\zeta$ vs MATLAB `damp` | < 1e-4 | 7.2e-16 / 2.1e-15 | Pass |
| 4 (737) $\lvert G(j\omega)\rvert$ at 0.01, 0.1, 1, 10 rad/s | rel. diff < 1e-4 | 1.0e-15 | Pass |
| 4 (737) $\angle G(j\omega)$ at 0.01, 0.1, 1, 10 rad/s | diff < 1e-4° | 5.7e-14° | Pass |
| 4 (737) TF coefficients vs MATLAB | rel. diff < 1e-4 | 8.9e-16 | Pass |
| 5a (737) direction of $\theta$ for +1° | down (−), trailing-edge-down convention | $\theta(2\,\text{s}) = -2.1063°$ | Pass |
| 5b (737) final value theorem (MATLAB) | −2.66045° | −2.66045° at 6000 s (rel. err 2.7e-14) | Pass |
| 5b (737) final value (scipy) | −2.660454° | −2.660454° | Pass |
| 6 (737) short-period $\omega_n$, $\zeta$ | 1–5 rad/s, 0.3–0.8 | 1.6006 rad/s, 0.4426 | Pass |
| 6 (737) phugoid period, $\zeta$ | 30–120 s, < 0.2 | 70.24 s, 0.3873 | **FLAG** ($\zeta$ high; source-confirmed, explained by $X_u$, §3.2) |
| 7 (737) $-A_{14}$ [rad] $= g\cos\theta_0$ ⇒ printed angles in deg | 32.1190 ft/s² | 32.1190 ft/s² (rel 1.6e-6) | Pass |
| 7 (737) $-A_{52}\times57.3 = V_{TAS}$ (printed $H$ row) | 758.85 ft/s | 758.85 ft/s (rel 3.4e-6) | Pass |
| 7 (737) $G(j\omega)$: printed deg model vs converted rad model | rel. diff < 1e-12 | 2.7e-15 (MATLAB), 0 (Python) | Pass |
| 1 (team) det-formula $G(s)$ vs `tf(ss)` | rel. err < 1e-6 | num 1.76e-15, den 0 | Pass |
| 2 (team) `eig(A)` vs `pole(G)`; cancellations | equal; none | max diff 8.9e-16; 0 cancelled | Pass |
| 3 (team) hand $\omega_n,\zeta$ vs `damp()` | diff < 1e-9 | $\omega_n$ 5.8e-16, $\zeta$ 4.6e-16 | Pass |
| 4 (team) Python poles vs MATLAB | diff < 1e-4 | 4.6e-16 | Pass |
| 4 (team) Python $\omega_n$ / $\zeta$ vs MATLAB `damp` | < 1e-4 | 8.7e-16 / 8.9e-16 | Pass |
| 4 (team) $\lvert G(j\omega)\rvert$ at 0.01, 0.1, 1, 10 rad/s | rel. diff < 1e-4 | 3.1e-15 | Pass |
| 4 (team) $\angle G(j\omega)$ at 0.01, 0.1, 1, 10 rad/s | diff < 1e-4° | 2.0e-13° | Pass |
| 4 (team) TF coefficients vs MATLAB | rel. diff < 1e-4 | 8.5e-16 | Pass |
| 5a (team) direction of $\theta$ for +1° | down (−), trailing-edge-down convention | $\theta(2\,\text{s}) = -1.9954°$ | Pass |
| 5b (team) final value theorem (MATLAB) | −1.04778° | −1.04778° at 6000 s (rel. err 4.7e-6) | Pass |
| 5b (team) final value (scipy) | −1.047783° | −1.047778° | Pass |
| 6 (team) short-period $\omega_n$, $\zeta$ | 1–5 rad/s, 0.3–0.8 | 1.5366 rad/s, 0.2929 | **FLAG** ($\zeta$ low; assumption-dependent, §3.2) |
| 6 (team) phugoid period, $\zeta$ | 30–120 s, < 0.2 | 81.29 s, 0.0294 | Pass |
| 7 (team) $U_0 = M\,a_{ISA}(h)$ | 231.30 m/s | 231.30 m/s (rel 1.5e-5) | Pass |
| 7 (team) $\rho = \rho_{ISA}(h)$ | 0.3796 kg/m³ | 0.3796 kg/m³ (rel 2.3e-5) | Pass |
| 7 (team) $-A_{14} = g$; $A_{23} = U_0$ (SI, rad) | 9.81; 231.3 | 9.81; 231.3 | Pass |
| 1–3 (SP approx.) $G(s)$ coefficients; `eig` vs `pole`; hand $\omega_n,\zeta$ vs `damp` | rel. err < 1e-6; equal; < 1e-9 | 1.26e-15; 2.3e-16; 1.4e-16 | Pass |
| 1–3 (phugoid approx.) $G(s)$ coefficients; `eig` vs `pole`; hand $\omega_n,\zeta$ vs `damp` | rel. err < 1e-6; equal; < 1e-9 | 2.35e-15; 4.3e-19; 6.9e-18 | Pass |
| 4 (SP and phugoid approx.) Python poles, $\omega_n$, $\zeta$, $\lvert G\rvert$, $\angle G$, TF vs MATLAB | < 1e-4 | ≤ 1.0e-15 (angle ≤ 2.8e-14°) | Pass |
| 5a/5b (SP approx.) direction; ramp slope vs pole at 0 | down; −0.335102 °/s | −1.9962° at 2 s; −0.335102 °/s (rel 1.3e-12) | Pass |
| 5a/5b (phugoid approx.) direction; final value | down; −1.04778° | −0.6756° at 2 s; −1.04778° (rel 1.3e-8) | Pass |
| 6 (SP approx.) short-period $\omega_n$, $\zeta$ | 1–5 rad/s, 0.3–0.8 | 1.5369 rad/s, 0.2924 | **FLAG** (inherited from team model) |
| 6 (phugoid approx.) phugoid period, $\zeta$ | 30–120 s, < 0.2 | 81.34 s, 0.0423 | Pass |
| R1 SP approx. eigenvalues = closed form $\sqrt{Z_wM_q - U_0M_w}$, $-(Z_w+M_q)/2\omega_n$ | diff < 1e-12 | 4.4e-16 | Pass |
| R2 Phugoid approx. DC gain = full model (MATLAB and Python) | −1.04778 | −1.04778 (rel 2.8e-15) | Pass |
| R3 Nelson phugoid eigenvalues = $\sqrt{-gZ_u/U_0}$, $-X_u/2\omega_p$ | diff < 1e-12 | 2.1e-17 | Pass |
| R4 Nelson phugoid as elevator model gives wrong-sign $G(0)$ (documented limitation; MATLAB and Python) | sign opposite to −1.048 | +0.0322 | Pass |
| R5 Lanchester: eig$([0, -g; 2g/U_0^2, 0]) = \sqrt2\,g/U_0$ | rel. diff < 1e-12 | 1.2e-16 | Pass |
| 4R Python closed forms (SP, Nelson, Lanchester) vs MATLAB | diff < 1e-4 | ≤ 1.1e-16 | Pass |
| 8 All 20 figures opened and inspected | titles, axis labels with units, legends, visible curves | all present after fixes (see below) | Pass |

**Checks that needed a fix:**

- **Check 8 (figures).** The first run exported every figure in MATLAB R2026a's dark desktop theme. The block diagram text came out light gray on white and was unreadable. Fixed by forcing a light theme on each figure (`newfig` helper), then re-inspected.
- **Bode margins for the 747 and 737.** `margin(G)` on the trailing-edge-down transfer functions reported a crossing at $\omega \approx 0$ caused by the negative DC gain. The Bode figure now shows the nose-up-positive $-G$, and both results are reported in Section 5.
- **Phugoid-model step figure.** Its first panel was titled "short-period transient", but that model has no short period. The panel title is now model-specific.
- **`verify.py`.** numpy 2.0 on macOS Accelerate prints spurious matmul warnings, even on random finite data. They are suppressed only around the scipy step calls, and the outputs are asserted finite.
- **Reading the 737 source.** The NTRS scan's OCR text dropped the fifth matrix column and garbled some exponents. Every value was instead read from the page rendered as an image, and cross-checked against the gust columns of $B$.

No tolerance was loosened. The 1e-2 bound on the SI vs English rebuild is a separate unit check, not check 4; it reflects the source's 4-significant-figure derivatives.

---

## References

1. Control Tutorials for MATLAB & Simulink (CTMS), Univ. of Michigan / Carnegie Mellon / Univ. of Detroit Mercy, "Aircraft Pitch: System Modeling." https://ctms.engin.umich.edu/CTMS/index.php?example=AircraftPitch&section=SystemModeling. Text and MATLAB code verified on the mirror "CTM Example: Modeling Pitch Controller," https://www.ece.ualberta.ca/~tchen/ctm/examples/pitch/Mpitch.html (the umich.edu page blocks automated access).
2. B. Etkin and L. D. Reid, *Dynamics of Flight: Stability and Control*, 3rd ed., Wiley, 1996, p. 166 (Boeing 747 longitudinal derivatives, Mach 0.8, 40,000 ft).
3. J. How, MIT OpenCourseWare 16.333 *Aircraft Stability and Control*, Fall 2004, Lecture 6 supporting file `lecture4.m` ("B747 at Mach 0.8, 40,000ft, level-flight / From Etkin and Reid page 166"). https://ocw.mit.edu/courses/16-333-aircraft-stability-and-control-fall-2004/65d2451d3566ca3a6daa8171040d43d3_lecture4.m
4. I. Kaminer, R. A. Benson, E. E. Coleman, and Y. S. Ebrahimi (Boeing Commercial Airplane Co.), *Design of Integrated Pitch Axis for Autopilot/Autothrottle and Integrated Lateral Axis for Autopilot/Yaw Damper for NASA TSRV Airplane Using Integral LQG Methodology*, NASA CR-4268, Jan. 1990, Appendix A p. 82 ("Nominal flight condition for cruise controller design," condition #159). https://ntrs.nasa.gov/api/citations/19900008323/downloads/19900008323.pdf
5. L. Chen, "Longitudinal pitch dynamics model of the Boeing 737," MAE 3260 group project, 2026. Corrected model `lisa_model/pitch_model.m`, with corrections documented in `lisa_model/CHANGES.md`.
6. R. C. Nelson, *Flight Stability and Automatic Control*, 2nd ed., McGraw-Hill, 1998.
