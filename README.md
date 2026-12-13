# Five Record Quaternary Hermitian Self-Orthogonal Linear Codes Improving Open Dual-Distance & CRSS Stabilizer Bounds

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25141301.svg)](https://doi.org/10.5281/zenodo.25141301)

This release presents **five explicit $\mathbb{F}_4$-linear Hermitian self-orthogonal codes** $C \subseteq C^{\perp_H}$ over $\mathbb{F}_4 = \mathbb{F}_2[\omega]/(\omega^2 + \omega + 1)$ whose Hermitian dual minimum distances $d(C^{\perp_H})$ strictly improve the open lower bounds recorded in Markus Grassl's online tables (`codetables.de`, accessed 2026-12-13) for the corresponding Calderbank–Rains–Shor–Sloane (CRSS) binary stabilizer parameters $[[n, n - 2m, d(C^{\perp_H})]]_2$.

Every code is given in compact quasi-cyclic / $\omega$-quasi-twisted / bordered quasi-cyclic polynomial form as well as full explicit $m \times n$ generator matrices in [`codes/`](codes/) and [`codes/index.json`](codes/index.json), together with exact complete primal weight enumerators $W_C(x,y)$, exact MacWilliams dual weight enumerators $W_{C^{\perp_H}}(x,y)$, explicit minimum-weight dual witness codewords $v^* \in C^{\perp_H} \setminus C$, a zero-dependency Python verifier ([`verify_hso_codes.py`](verify_hso_codes.py)), and an independent Magma CAS script ([`verify_magma.m`](verify_magma.m)).

## Mathematical Setting

Let $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\}$ with $\omega^2 + \omega + 1 = 0$ and Frobenius conjugation $\bar{x} = x^2$. The Hermitian inner product on $\mathbb{F}_4^n$ is

$$\langle u, v \rangle_H = \sum_{j=0}^{n-1} u_j \bar{v}_j = \sum_{j=0}^{n-1} u_j v_j^2.$$

A linear $[n, m]_4$ code $C$ with full-rank generator matrix $G \in \mathbb{F}_4^{m \times n}$ is **Hermitian self-orthogonal** ($C \subseteq C^{\perp_H}$) if and only if $G G^\dagger = 0_{m \times m}$, where $(G^\dagger)_{j,i} = G_{i,j}^2$. Its Hermitian dual $C^{\perp_H} = \ker(G^{(2)})$ has dimension $n - m$ and minimum distance $d(C^{\perp_H})$.

By Theorem 2 of Calderbank, Rains, Shor, and Sloane (1998), any $\mathbb{F}_4$-linear Hermitian self-orthogonal $[n, m]_4$ code $C$ with $d(C) \ge d(C^{\perp_H}) = d^\perp$ yields a **pure** binary stabilizer code with parameters $[[n, n - 2m, d^\perp]]_2$. All five codes below satisfy $d(C) \ge 2 d(C^{\perp_H})$, so every code is strictly pure ($d(C) > d(C^{\perp_H})$) and every codeword of $C$ has even Hamming weight ($A_{2j+1}(C) = 0$).

## Summary of New Verified Records

All metrics below are generated directly from [`codes/index.json`](codes/index.json) and verified independently by [`verify_hso_codes.py`](verify_hso_codes.py).

| Code ID | Primal HSO $C$ | Hermitian Dual $C^{\perp_H}$ | Dual Kissing $A_{d^\perp}(C^{\perp_H})$ | CRSS Corollary | Live `codetables.de` Prior Bound (Last Mod) | Gain |
|---|---|---|---|---|---|---|
| `hso_33_11_dperp7` | `[33, 11, 14]_4` | `[33, 22, 7]_4` | `2,442` | `[[33, 11, 7]]_2` | `6–8` (`2005-06-29`) | `+1` |
| `hso_34_11_dperp7` | `[34, 11, 14]_4` | `[34, 23, 7]_4` | `2,673` | `[[34, 12, 7]]_2` | `6–8` (`2005-06-29`) | `+1` |
| `hso_36_9_dperp6` | `[36, 9, 18]_4` | `[36, 27, 6]_4` | `6,705` | `[[36, 18, 6]]_2` | `5–7` (`2006-04-06`) | `+1` |
| `hso_55_11_dperp6` | `[55, 11, 28]_4` | `[55, 44, 6]_4` | `5,280` | `[[55, 33, 6]]_2` | `5–8` (`2006-04-03`) | `+1` |
| `hso_90_15_dperp7` | `[90, 15, 44]_4` | `[90, 75, 7]_4` | `15,795` | `[[90, 60, 7]]_2` | `6–10` (`2006-04-03`) | `+1` |

### Notes on Prior Art and Table Entries

- **Baseline source:** Markus Grassl, *Bounds on the minimum distance of linear codes and quantum codes* (`https://www.codetables.de/QECC/`, accessed 2026-12-13). Each of the five entries above carries a `last modified` timestamp from 2005–2006 (`2005-06-29` to `2006-04-06`).
- **Distinction from nearby table entries:** On `codetables.de`, larger-length entries such as `[[35, 13, 7]]_2` (cyclic), `[[56, 34, 6]]_2` ($\mathbb{F}_2$-additive Quantum Construction X with $e = 1$, added 2024-05-14), and `[[93, 63, 7]]_2` (cyclic) exist, while the entries for `(33, 11)`, `(34, 12)`, `(36, 18)`, `(55, 33)`, and `(90, 60)` remain at the lower bounds quoted above because stabilizer shortening $[[n, k, d]]_2 \to [[n-1, k-1, \ge d]]_2$ does not hold unconditionally (e.g., pure `[[5, 1, 3]]_2` exists while `[[4, 0, 3]]_2` does not). Moreover, every code presented here is strictly $\mathbb{F}_4$-linear and pure, without auxiliary additive extensions.
- **No global-optimality claim:** For all five parameter pairs, the newly achieved dual distance strictly improves the best-known lower bound while remaining below the published upper bound (`codetables.de`).

## Explicit Code Specifications

### `hso_33_11_dperp7` — `[33, 11, 14]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 7`)

- **Structure:** 1-generator quasi-cyclic (l=3, m=11, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{11 \times 11}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 11$, systematic prefix $I_{11}$
- **Primal minimum weight & kissing number:** $d(C) = 14$, $A_{14}(C) = 330$ (all $4^{11}$ codewords have even Hamming weight)
- **Hermitian dual minimum weight & kissing number:** $d(C^{\perp_H}) = 7$, $A_{7}(C^{\perp_H}) = 2,442$ (pure: $d(C) = 14 > 7$)
- **CRSS stabilizer corollary:** pure `[[33, 11, 7]]_2` code (improves `codetables.de` lower bound `6` to `7`; upper bound `8`)
- **Matrix file:** [`codes/hso_33_11_dperp7.txt`](codes/hso_33_11_dperp7.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{11} - 1)$:**
  - $a_0(x) = 1$
  - $a_1(x) = w^2 + w^2*x^2 + w*x^3 + w^2*x^4 + w*x^5 + x^7 + w*x^8 + w^2*x^9 + w*x^10$
  - $a_2(x) = 1 + w*x + x^2 + w*x^3 + w*x^4 + w^2*x^7 + w*x^8 + w^2*x^9$
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `7`): `(0: 1), (1: 1), (3: 1), (6: 1), (17: w^2), (21: w^2), (24: w^2)`

### `hso_34_11_dperp7` — `[34, 11, 14]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 7`)

- **Structure:** 1-generator bordered quasi-cyclic (l=3, m=11, twist=1, border=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{11 \times 11}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 11$, systematic prefix $I_{11}$
- **Primal minimum weight & kissing number:** $d(C) = 14$, $A_{14}(C) = 33$ (all $4^{11}$ codewords have even Hamming weight)
- **Hermitian dual minimum weight & kissing number:** $d(C^{\perp_H}) = 7$, $A_{7}(C^{\perp_H}) = 2,673$ (pure: $d(C) = 14 > 7$)
- **CRSS stabilizer corollary:** pure `[[34, 12, 7]]_2` code (improves `codetables.de` lower bound `6` to `7`; upper bound `8`)
- **Matrix file:** [`codes/hso_34_11_dperp7.txt`](codes/hso_34_11_dperp7.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{11} - 1)$:**
  - $a_0(x) = 1$
  - $a_1(x) = x + w*x^2 + w*x^3 + x^4 + w^2*x^6 + x^8 + w^2*x^9 + w^2*x^10$
  - $a_2(x) = w^2 + x^4 + x^5 + w^2*x^6 + w*x^7 + w*x^8 + w^2*x^9 + w*x^10$
  - Border column $n-1 = 33$: all-ones vector $(1, 1, \dots, 1)^T \in \mathbb{F}_4^{11}$
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `7`): `(0: 1), (1: 1), (4: w), (13: 1), (18: w^2), (19: w^2), (33: 1)`

### `hso_36_9_dperp6` — `[36, 9, 18]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 6`)

- **Structure:** 1-generator quasi-cyclic (l=4, m=9, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{9 \times 9}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 9$, systematic prefix $I_{9}$
- **Primal minimum weight & kissing number:** $d(C) = 18$, $A_{18}(C) = 216$ (all $4^{9}$ codewords have even Hamming weight)
- **Hermitian dual minimum weight & kissing number:** $d(C^{\perp_H}) = 6$, $A_{6}(C^{\perp_H}) = 6,705$ (pure: $d(C) = 18 > 6$)
- **CRSS stabilizer corollary:** pure `[[36, 18, 6]]_2` code (improves `codetables.de` lower bound `5` to `6`; upper bound `7`)
- **Matrix file:** [`codes/hso_36_9_dperp6.txt`](codes/hso_36_9_dperp6.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{9} - 1)$:**
  - $a_0(x) = 1$
  - $a_1(x) = w + w^2*x + w^2*x^4 + x^5 + x^7$
  - $a_2(x) = 1 + w*x + w^2*x^2 + x^5 + w^2*x^8$
  - $a_3(x) = w + x + w*x^2 + w*x^3 + x^4 + x^5 + x^6 + w^2*x^7 + w*x^8$
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `6`): `(0: 1), (1: 1), (3: 1), (4: 1), (10: w), (23: w)`

### `hso_55_11_dperp6` — `[55, 11, 28]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 6`)

- **Structure:** 1-generator quasi-cyclic (l=5, m=11, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{11 \times 11}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 11$, systematic prefix $I_{11}$
- **Primal minimum weight & kissing number:** $d(C) = 28$, $A_{28}(C) = 462$ (all $4^{11}$ codewords have even Hamming weight)
- **Hermitian dual minimum weight & kissing number:** $d(C^{\perp_H}) = 6$, $A_{6}(C^{\perp_H}) = 5,280$ (pure: $d(C) = 28 > 6$)
- **CRSS stabilizer corollary:** pure `[[55, 33, 6]]_2` code (improves `codetables.de` lower bound `5` to `6`; upper bound `8`)
- **Matrix file:** [`codes/hso_55_11_dperp6.txt`](codes/hso_55_11_dperp6.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{11} - 1)$:**
  - $a_0(x) = 1$
  - $a_1(x) = w^2*x + w^2*x^2 + x^4 + x^6 + w^2*x^8 + w*x^9 + w*x^10$
  - $a_2(x) = x + w*x^2 + w*x^5 + x^6 + x^10$
  - $a_3(x) = w + w*x + w^2*x^2 + w*x^3 + w^2*x^4 + w^2*x^5 + w^2*x^6 + x^8 + w^2*x^9 + x^10$
  - $a_4(x) = 1 + w^2*x + x^2 + w*x^5 + w^2*x^6 + x^7 + w^2*x^8 + w*x^9 + w*x^10$
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `6`): `(0: 1), (1: 1), (8: w), (13: w^2), (16: 1), (22: 1)`

### `hso_90_15_dperp7` — `[90, 15, 44]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 7`)

- **Structure:** 1-generator omega-quasi-twisted (l=6, m=15, twist=w)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{15 \times 15}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 15$, systematic prefix $I_{15}$
- **Primal minimum weight & kissing number:** $d(C) = 44$, $A_{44}(C) = 90$ (all $4^{15}$ codewords have even Hamming weight)
- **Hermitian dual minimum weight & kissing number:** $d(C^{\perp_H}) = 7$, $A_{7}(C^{\perp_H}) = 15,795$ (pure: $d(C) = 44 > 7$)
- **CRSS stabilizer corollary:** pure `[[90, 60, 7]]_2` code (improves `codetables.de` lower bound `6` to `7`; upper bound `10`)
- **Matrix file:** [`codes/hso_90_15_dperp7.txt`](codes/hso_90_15_dperp7.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{15} - w)$:**
  - $a_0(x) = 1$
  - $a_1(x) = w^2 + w*x + x^2 + w*x^3 + x^5 + x^6 + x^7 + w*x^8 + w*x^9 + x^10 + x^12 + w*x^13 + w*x^14$
  - $a_2(x) = w*x + x^2 + w^2*x^3 + x^4 + w*x^5 + w*x^6 + x^10 + w*x^11 + w*x^12$
  - $a_3(x) = w^2 + w*x + x^2 + x^3 + x^4 + x^6 + w*x^7 + x^9 + x^11 + w*x^12 + x^13 + w^2*x^14$
  - $a_4(x) = 1 + w*x + x^2 + w^2*x^4 + w^2*x^6 + w^2*x^7 + w*x^9 + w^2*x^10 + w*x^12 + x^13 + w*x^14$
  - $a_5(x) = w + x + x^2 + w^2*x^3 + x^4 + w*x^6 + w*x^7 + x^8 + w^2*x^10 + w^2*x^12 + w^2*x^13 + w*x^14$
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `7`): `(1: 1), (2: 1), (7: 1), (30: 1), (33: w^2), (35: w^2), (60: w^2)`


## Independent Verification

### 1. Zero-Dependency Python Verification (~1s)

```bash
python3 verify_hso_codes.py
```

`verify_hso_codes.py` uses only the Python standard library and checks:
1. Exact agreement between `codes/*.txt` and the polynomial descriptions in `codes/index.json`.
2. Full row rank $\operatorname{rank}_{\mathbb{F}_4}(G) = m$ and exact Hermitian self-orthogonality $G G^\dagger = 0_{m \times m}$.
3. Exact unsymmetrized parity-check proof that no nonzero vector in $C^{\perp_H} = \ker(G^{(2)})$ has Hamming weight $< d(C^{\perp_H})$.
4. Exact verification of the explicit minimum-weight dual witness $v^* \in C^{\perp_H} \setminus C$ of weight $d(C^{\perp_H})$.
5. Exact MacWilliams identity verification on the complete primal weight enumerator $W_C(x, y)$ for all five codes (plus live exhaustive enumeration of all $4^9 = 262{,}144$ codewords of `hso_36_9_dperp6`).
6. A must-fail mutation control verifying that perturbing a single entry of $G$ violates $G G^\dagger = 0$.

### 2. Independent Magma CAS Verification

```bash
magma verify_magma.m
```

### 3. File Integrity

```bash
sha256sum -c SHA256SUMS
```

## References

1. A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *"Quantum error correction via codes over GF(4)"*, IEEE Transactions on Information Theory, vol. 44, no. 4, pp. 1369–1387, 1998.
2. M. Grassl, *"Bounds on the minimum distance of linear codes and quantum codes"*, Online available at `https://www.codetables.de`, accessed 2026-12-13.
3. E. M. Rains, *"Nonbinary quantum codes"*, IEEE Transactions on Information Theory, vol. 45, no. 6, pp. 1827–1832, 1999.
4. C. Guan, R. Li, L. Lu, and Y. Yao, *"New Binary Quantum Codes Constructed from Quasi-Cyclic Codes"*, International Journal of Theoretical Physics, vol. 61, art. 172, 2022 (`arXiv:2112.07137`).
5. C. Guan, R. Li, L. Lu, Y. Liu, and H. Song, *"On construction of quantum codes with dual-containing quasi-cyclic codes"*, Quantum Information Processing, vol. 21, art. 263, 2022.
6. M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *"Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes"*, `arXiv:2405.15057`, 2024.
7. M. Gao, Y. Sun, T. Yan, and C. Zhao, *"Construction of Self-Orthogonal Quasi-Cyclic Codes and Their Application to Quantum Error-Correcting Codes"*, `arXiv:2507.17319`, 2025.

## License

MIT License — see [`LICENSE`](LICENSE).
