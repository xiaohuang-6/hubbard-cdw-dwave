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
4. **Scope boundary:** No thermodynamic ($L_x \to \infty, L_y = 8$) CDW-vs.-$d$-wave superconducting phase determination is claimed from these 16-site ED benchmarks.

## Reproduction

Pure Python 3 standard library only (zero external packages required; Python 3.6+ compatible):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `7526a92c4a17554c30b4e655078b4c1fd6459c0f5585157db3f047f89e685464`

## Repository Contents

- `proof.md` — full mathematical identities, audited ED benchmark tables, symmetry diagnostic, explicit open scope boundaries, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`, `mtime=0`) source artifacts and `data/manifest.json`
- `trace/events.jsonl` — sanitized verification trace
