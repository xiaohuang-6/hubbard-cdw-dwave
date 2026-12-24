# Verification Log — PC-004355

- Compressed 6 source artifacts (`problem.json`, `solve.py`, `results_0.json`–`results_3.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded compressed/uncompressed SHA-256 digests in `data/manifest.json`.
- Omitted internal batch-scheduler scripts, temporary marker files, and unreferenced logs.
- Verified exact rational couplings ($t_1=1$, $t_2/t_1=-1/5$, $J_1=1/3$, $J_2/J_1=1/25$, $J_2=1/75$), 2-site projected exchange spectrum (singlet $-1/3$, triplet/hole $0$), Hilbert space dimensions ($D(16,7,7)=411840$, $D(16,7,6)=960960$), and edge-slice bond-count asymmetry.
- Audited all 16 ED sample records in pure Python 3 stdlib (zero external dependencies): hole-number normalization, connected correlator symmetry, particle-number row-sum rule ($\max|\text{err}| = 4.13 \times 10^{-15}$), binary variance identity ($\max|\text{err}| = 9.71 \times 10^{-16}$), PSD connected correlators, strictly positive definite $d$-wave singlet-pair Gram matrices ($\lambda_{\min}(P) \ge 0.0653$), trapezoidal Hellmann–Feynman consistency, concavity of $E_0(h)$, and second-order perturbation-theory bounds.
- Diagnosed transverse $y$-translation symmetry breaking in both odd-hole ($n_h=3, S^z=1/2$) sectors ($k_y=\pi$ on $4\times 4$, $k_y=\pi/2$ on $2\times 8$) due to unprojected Lanczos picking real superpositions in degenerate/near-degenerate $\pm k_y$ doublets.
- Confirmed byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (`check_output.txt` SHA-256 `7526a92c4a17554c30b4e655078b4c1fd6459c0f5585157db3f047f89e685464`) and 12/12 fail-closed tamper tests rejected.
- Verified all 4 literature references externally against arXiv/journal records.
