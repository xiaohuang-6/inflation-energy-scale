# PC-000114: Inflationary Energy-Scale Relation, Exact Signal-Inclusive Variance, and Clipping-Bias Audit for Synthetic B-Mode Tensor Estimation

Partial, machine-verified analytical and numerical audit for Physics Commons problem **`PC-000114`** (*Energy scale of inflation from primordial gravitational waves*).

## Summary of Verified Results

1. **Exact slow-roll GR energy-scale relation:**
   - With $M_{\mathrm{Pl}} = 2.435363 \times 10^{18}\,\mathrm{GeV}$ and $A_s = 2.1 \times 10^{-9}$, $V_{\mathrm{inf}}^{1/4} = 1.022625 \times 10^{16}\,\mathrm{GeV}\cdot(r/0.01)^{1/4}$.
   - At the BK18 95% CL limit $r_{0.05} < 0.036$ ([arXiv:2110.00483](https://arxiv.org/abs/2110.00483)), $V_{\mathrm{inf}}^{1/4} < 1.408614 \times 10^{16}\,\mathrm{GeV}$.
   - The `solve.cpp.gz` proxy prefactor `1.06e16 GeV` at `r = 0.01` corresponds to $A_s = 2.424251 \times 10^{-9}$ ($+3.65\%$ shift in $V_{\mathrm{inf}}^{1/4}$).
2. **Exact Fisher error & signal-inclusive variance (Proposition 1):**
   - For the fixed-fiducial Gaussian recombination-bump estimator across $\ell \in [2, 300]$, $\mathbb{E}[\hat{r}] = r_{\mathrm{in}} = 0.02x$ exactly, while $\mathrm{Var}(\hat{r}) \ge \sigma_F^2$ strictly for every $r_{\mathrm{in}} > 0$ due to tensor-signal cosmic variance.
   - At $(t=0, y=0, x=1)$, true variance exceeds $\sigma_F^2$ by **`26.8426x`** ($5.181\times$ error-bar inflation).
3. **Closed-form clipping & Jensen biases (Proposition 2):**
   - At $r_{\mathrm{in}} = 0$, clipping $\max(0, \hat{r})^{1/4}$ produces positive rectification bias $E_{\mathrm{null}} = E_0(\sigma_F/0.01)^{1/4} c_{\mathrm{clip}}$ with $c_{\mathrm{clip}} = 2^{-7/8}\Gamma(5/8)/\sqrt{\pi} \approx 0.4412960867$ (spurious `1.32e15`–`2.52e15 GeV`).
   - At high SNR, concavity yields negative Jensen bias $-\frac{3}{32}(\sigma_{\mathrm{true}}/r_{\mathrm{in}})^2$.
4. **Full 2,048-row synthetic archive audit:**
   - Verified `6/6` manifest SHA-256 digests and all **2,048 rows** (**2,097,152 realizations**): `0` Cauchy–Schwarz/moment errors, $\sigma_F$ max relative error `3.732e-14`, `max |z_mean| = 3.457`, `max |z_var| = 3.345`.
   - Documented unused `noise` parameter in `solve.cpp.gz` (`1,024/1,024` duplicate pairs have bit-identical $\sigma_F$).
   - **No observational detection or cosmological value of $r$ is claimed.**

## Reproduction

Pure Python 3 standard library only (zero external packages):

```sh
bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `6f4bad74cb9050a10580307b6269322169591e1fcc2a07c0d6f279248dc31a90`

## Repository Contents

- `proof.md` — full derivations, audit tables, scope limits, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `bash verify.sh`
- `candidate.json` — machine-readable summary
- `log.md` — concise verification log
- `data/` — deterministically compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
- `trace/events.jsonl` — sanitized derivation/verification trace
