# PC-004355: Audited 16-Site Extended $t_1$–$t_2$–$J_1$–$J_2$ ED Benchmark, Pinning-Field Response Identities, and Momentum-Doublet Diagnostic

Partial, machine-verified contribution to Physics Commons problem **`PC-004355`** (*Resolution of CDW versus d-wave superconducting order at the hole-doped corners of the extended $t$-$J$ phase diagram*).

## Summary of Verified Results

1. **Exact model, exchange-spectrum, and Hilbert-dimension verification (`Proposition 1`):**
   - Exact rational couplings $t_1 = 1$, $t_2/t_1 = -1/5$, $J_1 = 1/3$, $J_2/J_1 = 1/25$, $J_2 = 1/75$.
   - Projected 2-site exchange operator $h_{ij} = J_{ij}(\mathbf{S}_i\cdot\mathbf{S}_j - n_in_j/4)$ has eigenvalues $-J_{ij}$ (singlet) and $0$ (triplet and hole states).
   - Fixed-particle-number Hilbert dimensions for $L=16$: $D(16,7,7) = 411840$ ($n_h=2, \delta=0.125$) and $D(16,7,6) = 960960$ ($n_h=3, \delta=0.1875$).
2. **Exact structural & pinning-field response bounds (`Theorem 2`):**
   - Verified hole-number conservation row-sum rules ($\sum_j C_{ij} = 0$, max error $4.13 \times 10^{-15}$), binary variance identities ($C_{ii} = n_i(1-n_i)$, max error $9.71 \times 10^{-16}$), PSD connected correlators ($C \succeq 0$), and strictly positive definite $d$-wave singlet-pair Gram matrices ($\lambda_{\min}(P) \ge 0.0653$) across all **16** ED samples.
   - Confirmed exact trapezoidal Hellmann–Feynman consistency (linear-response error $\le 3.26 \times 10^{-6}$), strict concavity of $E_0(h)$, linear-response susceptibility bound $0 < \chi_Q^{\mathrm{fd}} \le 2\,\mathrm{Var}(Q)_0/\Delta_0$, and second-order perturbation-theory energy bounds across all 4 `(geometry, n_h)` families.
3. **Odd-hole momentum-doublet symmetry diagnostic:**
   - Even-hole ($n_h=2$) ground states preserve transverse $y$-translation symmetry to machine precision ($\le 2.51 \times 10^{-14}$).
   - Odd-hole ($n_h=3, S^z=1/2$) ground states break $y$-translation symmetry via real superpositions of degenerate/near-degenerate $\pm k_y$ doublets: pure $k_y = \pi$ modulation ($0.033975$) on $4\times 4$ and pure $k_y = \pi/2$ modulation ($0.058611$) on $2\times 8$, while preserving $x$-reflection symmetry to $\le 6.51 \times 10^{-11}$.
4. **Exact $k_y$-projected ED extension (`ed_tj_ky.cpp.gz`, `ed_ky_ext.json.gz`):**
   - Verified 10 momentum-projected Lanczos ED runs across $4\times 4$ ($n_h=2,3,4$), $2\times 8$ ($n_h=2,3$), $2\times 6$ ($n_h=2$), and 18-site $3\times 6$ ($n_h=2,3,4$, hitting $\delta = 2/18 = 0.1111$ and $h=0.01$ pinning response with Hellmann–Feynman error $1.55\times 10^{-5}$).
   - Confirms exact momentum-sector assignments of `results_0..3.json.gz` ($\max|\Delta E_0| \le 1.13\times 10^{-11}$, $\max|\Delta P| \le 7.77\times 10^{-10}$), exact sector-dimension sums, and residuals $\le 2.98\times 10^{-7}$.
5. **Scope boundary (not resolved by ED):** No thermodynamic ($L_x \to \infty, L_y = 8$) CDW-vs.-$d$-wave superconducting phase determination or decay-exponent fit at $\delta = 0.11, 0.19$ is claimed. Published width-8 benchmarks (Chen–Haldane–Sheng 2025, `arXiv:2311.15092`) require $\mathrm{SU}(2)$-symmetric DMRG with $M = 15000\text{–}20000$ on $32\times 8$ and $50\times 8$ cylinders (~1 year on 24 cores / 400 GB RAM) and still note that much larger $M$ is needed for accurate power-law exponents.

## Reproduction

Pure Python 3 standard library only (zero external packages required; Python 3.6+ compatible):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `e09fc473f335c68990eb34d2b7f2fe207ac099644c31cbf856dd08ca74cf369c`

## Repository Contents

- `proof.md` — full mathematical identities, audited ED benchmark tables, symmetry diagnostic, explicit open scope boundaries, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`, `mtime=0`) source artifacts and `data/manifest.json`
- `trace/events.jsonl` — sanitized verification trace
