# Exact-Diagonalization Benchmark, Structural Identities, and Symmetry Audit of the 16-Site Extended $t_1$–$t_2$–$J_1$–$J_2$ Cylinder

**Problem:** `PC-004355` (*Resolution of CDW versus d-wave superconducting order at the hole-doped corners of the extended $t$-$J$ phase diagram*).

> **Scope notice:** This document presents a **partial**, machine-verified contribution consisting of exact algebraic identities for the projected $t_1$–$t_2$–$J_1$–$J_2$ Hamiltonian and its edge-pinning linear response, together with a complete, independently audited 16-site exact-diagonalization (ED) benchmark on $4 \times 4$ (XC4/YC4) and $2 \times 8$ (YC8) open-end cylinders at $\delta = 2/16 = 0.125$ and $\delta = 3/16 = 0.1875$. It **does not** resolve the thermodynamic ($L_x \to \infty$, $L_y = 8$) competition between static/algebraic CDW and $d$-wave superconductivity at $\delta = 0.11$ and $\delta = 0.19$, which requires large-scale DMRG/tensor-network calculations on long width-8 cylinders [1].

---

## 1. Model Definition and Exact Couplings

Consider the projected spin-$\tfrac{1}{2}$ extended $t$-$J$ Hamiltonian on a square-lattice cylinder of axial length $X$ (open boundary conditions along $x \in \{0, \dots, X-1\}$) and circumference $Y$ (periodic boundary conditions along $y \in \{0, \dots, Y-1\}$), with $L = XY$ sites, restricted to the no-double-occupancy subspace $\mathcal{P}_G$:
$$H_0 = -\sum_{\langle i,j\rangle, \sigma} t_1 \mathcal{P}_G \bigl(c_{i\sigma}^\dagger c_{j\sigma} + \mathrm{H.c.}\bigr)\mathcal{P}_G - \sum_{\langle\!\langle i,j\rangle\!\rangle, \sigma} t_2 \mathcal{P}_G \bigl(c_{i\sigma}^\dagger c_{j\sigma} + \mathrm{H.c.}\bigr)\mathcal{P}_G + \sum_{\langle i,j\rangle} J_1\!\left(\mathbf{S}_i \cdot \mathbf{S}_j - \frac{n_i n_j}{4}\right) + \sum_{\langle\!\langle i,j\rangle\!\rangle} J_2\!\left(\mathbf{S}_i \cdot \mathbf{S}_j - \frac{n_i n_j}{4}\right).$$
With the benchmark ratios specified in `PC-004355`,
$$t_1 = 1, \qquad \frac{t_2}{t_1} = -\frac{1}{5} = -0.20, \qquad \frac{t_1}{J_1} = 3 \;\Longrightarrow\; J_1 = \frac{1}{3}, \qquad \frac{J_2}{J_1} = \left(\frac{t_2}{t_1}\right)^2 = \frac{1}{25} \;\Longrightarrow\; J_2 = \frac{1}{75}.$$

To probe axial charge response, an attractive boundary pinning potential is applied to the left edge column $x = 0$:
$$H(h) = H_0 - h\, Q, \qquad Q = \sum_{y=0}^{Y-1} n_h(0, y), \qquad h \in \{0, 0.002, 0.01, 0.04\},$$
where $n_h(i) = 1 - n_{i\uparrow} - n_{i\downarrow} \in \{0,1\}$ is the hole occupation operator on site $i = x + X(y \bmod Y)$.

### Proposition 1 (Projected Exchange Operator Spectrum and Hilbert Dimensions)

1. In the no-double-occupancy subspace of a single bond $(i, j)$, the operator
   $$h_{ij} = J_{ij}\!\left(\mathbf{S}_i \cdot \mathbf{S}_j - \frac{n_i n_j}{4}\right) = -\frac{J_{ij}}{2}\bigl(n_{i\uparrow} n_{j\downarrow} + n_{i\downarrow} n_{j\uparrow}\bigr) + \frac{J_{ij}}{2}\bigl(S_i^+ S_j^- + S_i^- S_j^+\bigr)$$
   has eigenvalues $-J_{ij}$ (multiplicity $1$, the spin singlet $\frac{1}{\sqrt{2}}(|\uparrow\downarrow\rangle - |\downarrow\uparrow\rangle)$) and $0$ (multiplicity $8$: the three spin-triplet states, the four one-hole states, and the two-hole state).
2. The fixed-particle-number subspace with $\nu_\uparrow$ spin-up electrons and $\nu_\downarrow$ spin-down electrons on $L$ sites (total hole count $n_h = L - \nu_\uparrow - \nu_\downarrow$, hole density $\delta = n_h/L$) has exact dimension
   $$D(L, \nu_\uparrow, \nu_\downarrow) = \binom{L}{\nu_\uparrow}\binom{L - \nu_\uparrow}{\nu_\downarrow}.$$
   For $L = 16$:
   - $n_h = 2$, $(\nu_\uparrow, \nu_\downarrow) = (7, 7)$ ($\delta = 1/8 = 0.125$, $S^z = 0$): $D = \binom{16}{7}\binom{9}{7} = 11440 \times 36 = 411840$.
   - $n_h = 3$, $(\nu_\uparrow, \nu_\downarrow) = (7, 6)$ ($\delta = 3/16 = 0.1875$, $S^z = 1/2$): $D = \binom{16}{7}\binom{9}{6} = 11440 \times 84 = 960960$.

*Proof.* (1) For opposite-spin singly occupied states, $S_i^z S_j^z - \frac{1}{4} n_i n_j = -\frac{1}{4} - \frac{1}{4} = -\frac{1}{2}$, while for parallel-spin states it is $\frac{1}{4} - \frac{1}{4} = 0$. The flip-flop term swaps $|\uparrow\downarrow\rangle \leftrightarrow |\downarrow\uparrow\rangle$ with coefficient $+\frac{J_{ij}}{2}$, giving the $2 \times 2$ block $\frac{J_{ij}}{2}\begin{pmatrix}-1 & 1\\ 1 & -1\end{pmatrix}$ whose eigenvalues are $-J_{ij}$ (antisymmetric singlet) and $0$ (symmetric triplet). All states with at least one hole are annihilated by both terms. (2) Choose $\nu_\uparrow$ sites for spin-up electrons; by the no-double-occupancy constraint, the $\nu_\downarrow$ spin-down electrons must occupy distinct sites among the remaining $L - \nu_\uparrow$ sites. Verified directly by exact rational arithmetic in `verify.py`. $\square$

---

## 2. Exact Structural Identities for Connected Correlators and Pair Gram Matrices

For any normalized ground state $|\psi(h)\rangle$ in a sector of fixed hole number $n_h$:

1. **Hole-density normalization:** $\sum_{i=0}^{L-1} n_i = n_h$, where $n_i = \langle \psi | n_h(i) | \psi \rangle \in [0, 1]$.
2. **Connected hole-hole correlator:** $C_{ij} = \langle n_h(i) n_h(j)\rangle - n_i n_j$. Because $\hat{n}_h(i)$ are commuting projections ($\hat{n}_h(i)^2 = \hat{n}_h(i)$) satisfying $\sum_i \hat{n}_h(i) = n_h$ on $|\psi\rangle$:
   - Symmetry: $C = C^T$.
   - Positive semidefiniteness: $C \succeq 0$ (since $v^T C v = \mathrm{Var}(\sum_i v_i \hat{n}_h(i)) \ge 0$).
   - Conservation row-sum rule: $\sum_{j=0}^{L-1} C_{ij} = \langle \hat{n}_h(i)(n_h - n_h)\rangle = 0$ for every $i$.
   - Binary variance identity: $C_{ii} = \langle \hat{n}_h(i)^2\rangle - n_i^2 = n_i(1 - n_i)$ for every $i$.
3. **Axial-slice $d$-wave singlet-pair Gram matrix:** Define the slice annihilation operator
   $$\Delta_x = \frac{1}{\sqrt{2}\,Y} \sum_{y=0}^{Y-1} \left[\mathbf{1}_{x < X-1}\,\hat{s}_{(x,y),(x+1,y)} - \hat{s}_{(x,y),(x,y+1)}\right],$$
   where $\hat{s}_{i,l} = c_{i\uparrow} c_{l\downarrow} - c_{i\downarrow} c_{l\uparrow}$ removes a nearest-neighbor spin singlet on bond $(i, l)$. The matrix
   $$P_{xy} = \langle \psi | \Delta_x^\dagger \Delta_y | \psi \rangle = \langle \Delta_x \psi | \Delta_y \psi \rangle$$
   is the Gram matrix of the residual $(n_h+2)$-hole state vectors $|\phi_x\rangle = \Delta_x |\psi\rangle$, so it is real symmetric and positive semidefinite ($P \succeq 0$). **Edge-slice asymmetry:** every slice $x \in \{0,\dots,X-2\}$ sums over $2Y$ bonds ($Y$ axial $x$-bonds with sign $+1$ and $Y$ transverse $y$-bonds with sign $-1$), whereas the right-edge slice $x = X-1$ sums over only the $Y$ transverse $y$-bonds (no $x$-bonds). Consequently, even at $h = 0$ where the density profile is strictly reflection-symmetric ($n(x,y) = n(X-1-x,y)$), $P_{xx}$ is not symmetric under $x \leftrightarrow X-1-x$.

---

## 3. Exact Edge-Pinning Response Inequalities

### Theorem 2 (Hellmann–Feynman, Concavity, and Second-Order Perturbation Bounds)

For $H(h) = H_0 - h Q$ with non-degenerate ground state $|\psi(h)\rangle$, ground-state energy $E_0(h)$, first-excited gap $\Delta_0 = E_1(0) - E_0(0) > 0$, and edge hole-number expectation $Q(h) = \langle \psi(h) | Q | \psi(h) \rangle$:

1. **Hellmann–Feynman theorem:** $E_0'(h) = -Q(h)$, so on each interval $[h_{k-1}, h_k]$ the trapezoidal rule satisfies
   $$\frac{E_0(h_k) - E_0(h_{k-1})}{h_k - h_{k-1}} \approx -\frac{Q(h_k) + Q(h_{k-1})}{2}.$$
2. **Concavity of $E_0(h)$:** As a pointwise infimum of affine functions $h \mapsto \langle \phi | H_0 - h Q | \phi \rangle$, $E_0(h)$ is concave in $h$; hence its difference quotients $\frac{E_0(h_k) - E_0(h_{k-1})}{h_k - h_{k-1}}$ are monotonically non-increasing and $Q(h)$ is monotonically non-decreasing.
3. **Second-order perturbation-theory bounds:** Let $\mathrm{Var}(Q)_0 = \langle \psi(0) | (Q - Q(0))^2 | \psi(0) \rangle = \sum_{y,y'} C_{(0,y),(0,y')}(0)$. By standard Rayleigh–Schrödinger second-order perturbation theory and the spectral gap $\Delta_0 > 0$,
   $$0 \le \chi_Q \equiv \left.\frac{dQ}{dh}\right|_{h=0} = 2\sum_{m > 0} \frac{|\langle m | Q | 0\rangle|^2}{E_m(0) - E_0(0)} \le \frac{2\,\mathrm{Var}(Q)_0}{\Delta_0},$$
   and the finite-field energy drop satisfies the variational bound
   $$E_0(h) - E_0(0) + h\,Q(0) \ge -\frac{h^2\,\mathrm{Var}(Q)_0}{\Delta_0} \qquad (\text{to second order in } h).$$

*Remark.* Strict equality holds in the upper bound only if a single excited state at energy $E_1(0)$ exhausts the entire edge-charge fluctuation weight $\mathrm{Var}(Q)_0$. The ratio $\chi_Q^{\mathrm{fd}} / (2\,\mathrm{Var}(Q)_0 / \Delta_0) \ll 1$ observed in the ED archive shows that most of $\mathrm{Var}(Q)_0$ lies at higher excitation energies above the lowest gap $\Delta_0$.

---

## 4. Audited 16-Site Exact-Diagonalization Benchmark (`results_0`–`results_3`)

All 6 source artifacts were compressed deterministically (`gzip -9 -n`, `mtime=0`) into `data/` with SHA-256 digests recorded in `data/manifest.json`. Every one of the **16** `(geometry, n_h, h)` records passed all exact checks in `verify.py` (maximum row-sum error $4.13 \times 10^{-15}$, maximum diagonal variance error $9.71 \times 10^{-16}$, all connected correlators PSD to machine precision, all pair Gram matrices strictly positive definite with $\lambda_{\min}(P) \ge 0.0653$).

| Archive | Geometry $(X\times Y)$ | $n_h$ ($\delta$) | $D$ | $E_0(0)$ | $\Delta_0 = E_1-E_0$ | $P_{0,0}(0)$ | $P_{0,X-1}(0)$ | $\lambda_{\min}(P)$ | $\max |\Delta n_y|$ at $h=0$ | $\max |\Delta n_{x\leftrightarrow X-1-x}|$ | Dominant $k_y$ mode ($|\hat{n}_{k_y}|$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `results_0.json.gz` | $4\times 4$ | $2$ ($0.1250$) | $411840$ | $-9.51076609$ | $0.151768$ | $0.245192$ | $+9.738\times 10^{-5}$ | $0.1513$ | $2.51\times 10^{-14}$ | $1.45\times 10^{-13}$ | none ($0.000000$) |
| `results_1.json.gz` | $4\times 4$ | $3$ ($0.1875$) | $960960$ | $-10.78772869$ | $0.006436$ | $0.160851$ | $+4.421\times 10^{-4}$ | $0.1207$ | **$8.49\times 10^{-3}$** | $9.54\times 10^{-14}$ | $k_y = \pi$ ($0.033975$) |
| `results_2.json.gz` | $2\times 8$ | $2$ ($0.1250$) | $411840$ | $-8.47947178$ | $0.046079$ | $0.102231$ | $-2.015\times 10^{-3}$ | $0.0799$ | $3.05\times 10^{-16}$ | $2.78\times 10^{-16}$ | none ($0.000000$) |
| `results_3.json.gz` | $2\times 8$ | $3$ ($0.1875$) | $960960$ | $-9.89889794$ | $0.000497$ | $0.073672$ | $-4.163\times 10^{-3}$ | $0.0653$ | **$1.33\times 10^{-2}$** | $6.51\times 10^{-11}$ | $k_y = \pi/2$ ($0.058611$) |

### Edge-Pinning Linear Response and Concavity Verification

| Archive | $Q(0)$ | $Q(0.002)$ | Trapezoidal HF error ($[0,0.002]$) | $\chi_Q^{\mathrm{fd}}$ | $2\,\mathrm{Var}(Q)_0/\Delta_0$ | Ratio | Slopes $\Delta E_0/\Delta h$ (strictly decreasing) |
|---|---:|---:|---:|---:|---:|---:|---|
| `results_0.json.gz` | $0.248473$ | $0.249859$ | $8.98\times 10^{-7}$ | $0.6930$ | $3.1269$ | $0.2216$ | $-0.249165 > -0.252671 > -0.266706$ |
| `results_1.json.gz` | $0.710911$ | $0.713455$ | $3.26\times 10^{-6}$ | $1.2721$ | $111.7685$ | $0.0114$ | $-0.712187 > -0.718412 > -0.740354$ |
| `results_2.json.gz` | $1.000000$ | $1.004115$ | $1.82\times 10^{-8}$ | $2.0574$ | $24.3171$ | $0.0846$ | $-1.002057 > -1.012342 > -1.051244$ |
| `results_3.json.gz` | $1.500000$ | $1.502937$ | $3.66\times 10^{-9}$ | $1.4684$ | $2695.4974$ | $0.0005$ | $-1.501468 > -1.508810 > -1.536689$ |

---

## 5. Key Diagnostic Finding: Odd-Hole Momentum Doublets vs. Even-Hole Non-Degenerate States

An unexpected and important diagnostic emerges from the transverse translation audit:

- In both **even-hole** sectors ($n_h = 2$, $S^z = 0$), the ground state is separated by a substantial gap ($\Delta_0 = 0.1518$ on $4\times 4$, $0.0461$ on $2\times 8$) and preserves transverse $y$-translation symmetry to machine precision ($\max|\Delta n_y| \le 2.5\times 10^{-14}$).
- In both **odd-hole** sectors ($n_h = 3$, $S^z = 1/2$), the gap is orders of magnitude smaller ($\Delta_0 = 0.006436$ on $4\times 4$, $0.000497$ on $2\times 8$), and the unprojected real Lanczos solver breaks transverse $y$-translation symmetry at $h = 0$ while preserving axial $x$-reflection symmetry to $\le 6.5\times 10^{-11}$:
  - On $4\times 4$, $n(0, y)$ shows a pure $k_y = \pi$ standing-wave modulation ($|\hat{n}_{k_y=\pi}| = 0.033975$), consistent with a real superposition of degenerate $\pm k_y = \pm \pi/2$ eigenstates ($2k_y \equiv \pi \pmod{2\pi}$).
  - On $2\times 8$, $n(0, y)$ shows a pure $k_y = \pi/2$ modulation ($|\hat{n}_{k_y=\pi/2}| = 0.058611$), consistent with a real superposition of degenerate $\pm k_y = \pm \pi/4$ (or $\pm 3\pi/4$) eigenstates ($2k_y \equiv \pm \pi/2 \pmod{2\pi}$).

Future ED benchmarks in the odd-hole sector should project onto definite transverse momentum $k_y$ (or average over the degenerate doublet) before extracting static CDW order parameters.

---

## 6. Explicit Scope Boundaries and Open Problem

1. **Short axial extent:** $X = 4$ ($4\times 4$) and $X = 2$ ($2\times 8$) cannot resolve algebraic decay exponents $K_{\mathrm{sc}}$ or $K_{\mathrm{cdw}}$, nor distinguish static CDW from quasi-long-range charge correlations in the $X \to \infty$, $Y = 8$ limit.
2. **Sign change of end-to-end $P_{0,X-1}$:** On $4\times 4$, $P_{0,3}$ is small and positive ($+9.74\times 10^{-5}$ at $n_h=2$, $+4.42\times 10^{-4}$ at $n_h=3$); on the length-2 YC8 ring ($2\times 8$), $P_{0,1}$ is negative ($-2.01\times 10^{-3}$ at $n_h=2$, $-4.16\times 10^{-3}$ at $n_h=3$). Because $X=2$ has only adjacent slices and edge slice $x=1$ omits $x$-bonds, this is purely a local short-range benchmark and carries no thermodynamic sign implication.
3. **Thermodynamic resolution remains open:** Determining whether the $L_y = 8$, $L_x \to \infty$ ground states of the $t_1$–$t_2$–$J_1$–$J_2$ model at $\delta = 0.11$ and $\delta = 0.19$ host coexisting uniform $d$-wave superconductivity and CDW, pure algebraic pairing, or dominant charge order requires large-bond-dimension cylinder DMRG/tensor-network calculations [1–4].

---

## 7. Verified References

1. F. Chen, F. D. M. Haldane, and D. N. Sheng, *"Global phase diagram of D-wave superconductivity in the square-lattice $t$-$J$ model"*, *Proc. Natl. Acad. Sci. U.S.A.* **122** (12), e2420963122 (2025); [arXiv:2311.15092](https://arxiv.org/abs/2311.15092).
2. H. Xu, C.-M. Chung, M. Qin, U. Schollwöck, S. R. White, and S. Zhang, *"Coexistence of superconductivity with partially filled stripes in the Hubbard model"*, *Science* **384**, eadh7691 (2024); [arXiv:2303.08376](https://arxiv.org/abs/2303.08376).
3. S. Gong, W. Zhu, and D. N. Sheng, *"Robust $d$-Wave Superconductivity in the Square-Lattice $t$-$J$ Model"*, *Phys. Rev. Lett.* **127**, 097003 (2021).
4. H.-C. Jiang and T. P. Devereaux, *"Superconductivity in the doped Hubbard model and its interplay with next-nearest hopping $t'$"*, *Science* **365**, 1424–1428 (2019); [arXiv:1806.01465](https://arxiv.org/abs/1806.01465).
