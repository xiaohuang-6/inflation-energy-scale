# PC-000114: Inflationary Energy-Scale Relation, Exact Signal-Inclusive Variance, and Clipping-Bias Audit for Synthetic B-Mode Tensor Estimation

## Scope and Honest Status

Physics Commons problem **`PC-000114`** (*Energy scale of inflation from primordial gravitational waves*) asks for the true value of the primordial tensor-to-scalar ratio $r = P_t(k_*)/P_s(k_*)$ at a pivot scale such as $k_* = 0.05\,\mathrm{Mpc}^{-1}$ from curl-like CMB $B$-mode polarization (after polarized Galactic foreground separation and gravitational-lensing delensing), and the corresponding inflationary energy scale $\rho_{\mathrm{inf}}^{1/4}$.

This contribution is a **partial, machine-verified analytical and numerical audit**. It establishes:
1. the exact slow-roll GR energy-scale relation calibrated against the BICEP/Keck (BK18) observational upper bound $r_{0.05} < 0.036$ and the proxy prefactor used in the archived simulation code;
2. the exact null-hypothesis Fisher uncertainty $\sigma_F(t, y)$ and **exact signal-inclusive sampling variance** $\mathrm{Var}(\hat{r})$ for the inverse-variance Gaussian recombination-bump estimator across $\ell \in [2, 300]$, demonstrating up to **$26.84\times$ variance inflation** ($5.18\times$ error-bar inflation) when cosmic variance of the tensor signal is neglected;
3. closed-form **positive null-noise rectification bias** and **negative high-SNR Jensen bias** induced by the clipped quarter-power transform $r \mapsto \max(0, r)^{1/4}$; and
4. a full integrity and statistical audit of all **2,048 rows (2,097,152 synthetic realizations)** in `results_0.json.gz`–`results_3.json.gz`, including exact identification of unused-parameter duplication (`noise` is unreferenced in the `PC-114` code branch).

**Explicitly open (not claimed here):** The archived dataset is purely synthetic and contains no observational sky maps, polarized foreground SED separation, or lensing $B$-mode delensing. It does **not** detect primordial gravitational waves or determine the true cosmological value of $r$.

---

## 1. Exact Inflationary Energy-Scale Relation

In natural units ($\hbar = c = 1$) with reduced Planck mass $M_{\mathrm{Pl}} = (8\pi G)^{-1/2} = 2.435363 \times 10^{18}\,\mathrm{GeV}$, vacuum tensor fluctuations in general relativity during quasi-de Sitter inflation yield the primordial tensor power spectrum

$$P_t(k_*) = \frac{2 H_{\mathrm{inf}}^2}{\pi^2 M_{\mathrm{Pl}}^2}.$$

Using the Friedmann equation $\rho_{\mathrm{inf}} = 3 M_{\mathrm{Pl}}^2 H_{\mathrm{inf}}^2$ and the definition $r = P_t(k_*)/P_s(k_*)$ with $A_s \equiv P_s(k_*)$, we obtain

$$\rho_{\mathrm{inf}} = \frac{3\pi^2}{2} M_{\mathrm{Pl}}^4 A_s r, \qquad V_{\mathrm{inf}}^{1/4} \simeq \rho_{\mathrm{inf}}^{1/4} = \left(\frac{3\pi^2}{2} A_s\right)^{1/4} M_{\mathrm{Pl}}\, r^{1/4}.$$

Evaluating at the reference scalar amplitude $A_s = 2.1 \times 10^{-9}$ gives:

$$V_{\mathrm{inf}}^{1/4} = 1.022625 \times 10^{16}\,\mathrm{GeV} \cdot \left(\frac{r}{0.01}\right)^{1/4}.$$

- At the BICEP/Keck (BK18) 95% CL upper limit $r_{0.05} < 0.036$ ([arXiv:2110.00483](https://arxiv.org/abs/2110.00483)):
  $$V_{\mathrm{inf}}^{1/4} < 1.408614 \times 10^{16}\,\mathrm{GeV}.$$
- By comparison, the archived simulation code `solve.cpp.gz` uses the proxy prefactor $E_{\mathrm{proxy}}(r) = 1.06 \times 10^{16}\,\mathrm{GeV} \cdot (r/0.01)^{1/4}$, which corresponds exactly to $A_s = 2.4243 \times 10^{-9}$ (a $+3.65\%$ shift in $V_{\mathrm{inf}}^{1/4}$ relative to $A_s = 2.1 \times 10^{-9}$, yielding $1.4601 \times 10^{16}\,\mathrm{GeV}$ at $r = 0.036$).

---

## 2. Exact Fisher Error and Signal-Inclusive Variance Theorem

In the `id == 114` branch of `solve.cpp.gz`, each realization draws independent multipole bandpowers over $\ell \in \{2, 3, \dots, 300\}$ ($299$ multipoles):

$$\hat{C}_\ell = \bigl(C_\ell^{\mathrm{fid}}(t, y) + r_{\mathrm{in}}\, w(\ell)\bigr)\,\frac{X_\ell}{2\ell+1}, \qquad X_\ell \stackrel{\mathrm{ind.}}{\sim} \chi^2_{2\ell+1},$$

with Gaussian recombination-bump template and fiducial residual floor

$$w(\ell) = 0.05 \exp\!\left[-\frac{1}{2}\left(\frac{\ell-80}{28}\right)^2\right], \qquad C_\ell^{\mathrm{fid}}(t, y) = 2\times 10^{-4}(1+t) + 2\times 10^{-3} y \left(\frac{\ell}{80}\right)^2,$$

for task index $t \in \{0,1,2,3\}$, $x = i/15$ ($i=0,\dots,15$, $r_{\mathrm{in}} = 0.02x$), and $y = j/15$ ($j=0,\dots,15$). The code computes the fixed-fiducial inverse-variance weighted estimator

$$\hat{r} = \frac{1}{F(t,y)} \sum_{\ell=2}^{300} I_\ell^{-1}\, w(\ell)\,\bigl(\hat{C}_\ell - C_\ell^{\mathrm{fid}}(t,y)\bigr), \qquad I_\ell^{-1} = \frac{2\ell+1}{2\bigl(C_\ell^{\mathrm{fid}}(t,y)\bigr)^2},$$

where the null-hypothesis Fisher information and nominal error bar are

$$F(t,y) = \sum_{\ell=2}^{300} \frac{2\ell+1}{2\bigl(C_\ell^{\mathrm{fid}}(t,y)\bigr)^2}\, w(\ell)^2, \qquad \sigma_F(t,y) = \frac{1}{\sqrt{F(t,y)}}.$$

**Proposition 1 (Unbiasedness and Exact Sampling Variance).** Since $\mathbb{E}[X_\ell/(2\ell+1)] = 1$ and $\mathrm{Var}[X_\ell/(2\ell+1)] = 2/(2\ell+1)$ independently across $\ell$, the estimator satisfies:
1. **Exact unbiasedness:** $\mathbb{E}[\hat{r}] = r_{\mathrm{in}} = 0.02x$ for all $(t, x, y)$.
2. **Exact signal-inclusive variance:**
   $$\mathrm{Var}(\hat{r}) = \frac{1}{F(t,y)^2} \sum_{\ell=2}^{300} \frac{2\ell+1}{2\bigl(C_\ell^{\mathrm{fid}}(t,y)\bigr)^2}\, w(\ell)^2 \left(1 + \frac{r_{\mathrm{in}}\, w(\ell)}{C_\ell^{\mathrm{fid}}(t,y)}\right)^2 \;\ge\; \sigma_F(t,y)^2,$$
   with **strict inequality** for every $r_{\mathrm{in}} > 0$. The excess factor arises from tensor-signal cosmic variance omitted in the fixed-fiducial weight $I_\ell^{-1}$.

At the lowest-noise, highest-signal corner $(t=0, y=0, x=1, r_{\mathrm{in}}=0.02)$, exact evaluation gives $\sigma_F = 6.328420 \times 10^{-5}$ while $\sigma_{\mathrm{true}} = 3.278745 \times 10^{-4}$ — a **$26.8426\times$ variance inflation** ($5.181\times$ underestimate of the true standard deviation if $\sigma_F$ is used uncritically).

---

## 3. Clipping Rectification Bias and High-SNR Jensen Bias

The archived code maps each single-draw estimate $\hat{r}$ to the energy proxy $E(\hat{r}) = E_0 \bigl(\max(0, \hat{r})/0.01\bigr)^{1/4}$ with $E_0 = 1.06 \times 10^{16}\,\mathrm{GeV}$.

**Proposition 2 (Asymptotic Bias of the Clipped Quarter-Power Transform).**
1. **Positive null-noise rectification bias ($r_{\mathrm{in}} = 0$):** Under the Gaussian CLT approximation $\hat{r} \sim \mathcal{N}(0, \sigma_F^2)$, substituting $u = z^2/2$ yields
   $$\mathbb{E}\bigl[E(\hat{r})\bigr] = E_0 \left(\frac{\sigma_F}{0.01}\right)^{1/4} \underbrace{\frac{1}{\sqrt{2\pi}} \int_0^\infty z^{1/4} e^{-z^2/2}\,dz}_{c_{\mathrm{clip}}} = E_0 \left(\frac{\sigma_F}{0.01}\right)^{1/4} c_{\mathrm{clip}},$$
   with exact constant
   $$c_{\mathrm{clip}} = \frac{2^{-7/8}\Gamma(5/8)}{\sqrt{\pi}} \approx 0.4412960867.$$
   Even when $r_{\mathrm{in}} = 0$ identically, noise rectification generates a spurious mean energy scale of $1.32 \times 10^{15}\,\mathrm{GeV}$ to $2.52 \times 10^{15}\,\mathrm{GeV}$ across the grid.
2. **Negative high-SNR Jensen bias ($r_{\mathrm{in}} \gg \sigma_{\mathrm{true}}$):** Because $f(u) = u^{1/4}$ is strictly concave on $(0,\infty)$ ($f''(u)/f(u) = -\frac{3}{16}u^{-2}$), a second-order Taylor expansion gives
   $$\frac{\mathbb{E}[E(\hat{r})]}{E(r_{\mathrm{in}})} = 1 - \frac{3}{32}\left(\frac{\sigma_{\mathrm{true}}}{r_{\mathrm{in}}}\right)^2 + O\!\left(\left(\frac{\sigma_{\mathrm{true}}}{r_{\mathrm{in}}}\right)^4\right) < 1.$$

---

## 4. Full Audit of the 2,048-Row Synthetic Dataset

`verify.py` verifies the SHA-256 digests and exact byte sizes of all 6 compressed source artifacts in `data/manifest.json`, then checks all **2,048 rows** ($4\text{ tasks} \times 512\text{ rows} \times 1,024\text{ draws} = 2,097,152$ synthetic realizations):

| Check | Result |
|---|---|
| Manifest artifacts verified | `6 / 6` exact SHA-256 & byte count |
| Total rows / realizations audited | `2,048` rows / `2,097,152` draws |
| Cauchy–Schwarz & moment-bound errors | `0` |
| Max relative error of $\sigma_F$ vs. exact sum | `3.732e-14` |
| Max $\|\bar{r} - r_{\mathrm{in}}\| / (\sigma_{\mathrm{true}}/\sqrt{N})$ | `3.457` (consistent with 2,048 std normals) |
| Max $\|s^2 - \mathrm{Var}_{\mathrm{true}}(\hat{r})\| / \mathrm{SE}(s^2)$ | `3.345` (exact agreement with Prop. 1) |
| Empirical variance inflation $s^2 / \sigma_F^2$ range | `[0.8618, 25.5550]` |
| Null-noise clipping formula rel. error (median / max) | `0.0232` / `0.0877` across all 128 null rows |
| High-SNR Jensen formula rel. error (`x=1, r=0.02`) | `<= 1.083e-3` across all 128 rows |
| Unused `noise` duplication (`r` vs `r+256`) | `1,024 / 1,024` bit-identical $\sigma_F$; `1,024 / 1,024` means within $5\sigma_{\mathrm{true}}$ |
| Fail-closed tamper tests rejected | `12 / 12` |

### Representative Corner Table

| Task $t$ | $y$ | $\sigma_F$ (null) | $\sigma_{\mathrm{true}}(r=0.02)$ | Var. inflation $(\sigma_{\mathrm{true}}/\sigma_F)^2$ | Null clipping bias $E_{\mathrm{null}}$ (GeV) |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.0 | `6.328420e-05` | `3.278745e-04` | `26.8426x` | `1.3193e+15` |
| 0 | 1.0 | `5.963788e-04` | `8.867799e-04` | `2.2110x` | `2.3116e+15` |
| 1 | 0.0 | `1.265684e-04` | `3.901488e-04` | `9.5019x` | `1.5690e+15` |
| 1 | 1.0 | `6.869001e-04` | `9.749697e-04` | `2.0146x` | `2.3947e+15` |
| 2 | 0.0 | `1.898526e-04` | `4.527034e-04` | `5.6858x` | `1.7364e+15` |
| 2 | 1.0 | `7.687506e-04` | `1.054804e-03` | `1.8827x` | `2.4631e+15` |
| 3 | 0.0 | `2.531368e-04` | `5.154360e-04` | `4.1461x` | `1.8658e+15` |
| 3 | 1.0 | `8.461990e-04` | `1.130522e-03` | `1.7849x` | `2.5229e+15` |

### Code Note: Unused `noise` Parameter Duplication

In `solve.cpp.gz`, `noise = 0.1 * (r / 256)` is computed before the problem branch, and is never referenced inside `if (id == 114 || id == 3800)`. Consequently, rows `r` and `r + 256` are independent 1,024-draw Monte Carlo replications of the exact same `(t, x, y)` physical configuration. All `1,024` pairs exhibit bit-identical $\sigma_F$ values and mutually consistent sample means.

---

## 5. Verified References

1. U. Seljak and M. Zaldarriaga, *Signature of Gravity Waves in Polarization of the Microwave Background*, Phys. Rev. Lett. **78**, 2054 (1997), [arXiv:astro-ph/9609169](https://arxiv.org/abs/astro-ph/9609169).
2. M. Kamionkowski, A. Kosowsky, and A. Stebbins, *A Probe of Primordial Gravity Waves and Vorticity*, Phys. Rev. Lett. **78**, 2058 (1997), [arXiv:astro-ph/9609132](https://arxiv.org/abs/astro-ph/9609132).
3. D. Baumann et al., *CMBPol Mission Concept Study: Probing Inflation with CMB Polarization*, AIP Conf. Proc. **1141**, 10 (2009), [arXiv:0811.3919](https://arxiv.org/abs/0811.3919).
4. BICEP/Keck Collaboration (P. A. R. Ade et al.), *BICEP/Keck XIII: Improved Constraints on Primordial Gravitational Waves using Planck, WMAP, and BICEP/Keck Observations through the 2018 Observing Season*, Phys. Rev. Lett. **127**, 151301 (2021), [arXiv:2110.00483](https://arxiv.org/abs/2110.00483).
5. A. S. Chou, M. Soares-Santos, T. M. P. Tait, et al., *Snowmass Cosmic Frontier Report* (2022), [arXiv:2211.09978](https://arxiv.org/abs/2211.09978).
