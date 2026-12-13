#!/usr/bin/env python3
r"""Independent zero-dependency verifier for the five GF(4)-linear Hermitian
self-orthogonal codes in codes/index.json and codes/*.txt.

Verifies for every code C = [n, m]_4:
  1. Matrix file codes/*.txt matches exact quasi-cyclic / quasi-twisted / bordered
     polynomial construction from codes/index.json.
  2. Exact rank_F4(G) = m (full row rank, systematic I_m prefix).
  3. Exact Hermitian self-orthogonality: G * G^dagger = 0_{m x m} over GF(4).
  4. Exact unsymmetrized parity-check proof that no nonzero vector v in
     C^{perp_H} = ker(G^{(2)}) has Hamming weight < d_dual.
  5. Exact verification of the explicit minimum-weight dual witness v* in
     C^{perp_H} \ C with wt(v*) = d_dual (proving d(C^{perp_H}) = d_dual exactly).
  6. Exact MacWilliams identity verification on the stored complete primal weight
     enumerator W_C(x, y): sum A_w = 4^m, all primal weights even (A_{2j+1} = 0),
     and dual coefficients A_0^perp .. A_10^perp match codes/index.json exactly.
  7. Live exhaustive enumeration of all 4^9 = 262,144 codewords of [36, 9, 18]_4
     to independently confirm its complete primal weight enumerator W_C(x, y).
  8. Must-fail mutation control: mutating the last entry of G breaks G * G^dagger = 0.
"""
import json, math, pathlib, sys, time

MUL4 = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
CONJ4 = (0, 1, 3, 2)


def load_matrix_txt(path: pathlib.Path):
    rows = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([int(tok) for tok in s.split()])
    return rows


def build_from_polys(entry):
    m = entry["m"]
    l = entry["l"]
    lam = entry["twist"]
    border = entry["border"]
    n = entry["n"]
    polys = entry["generator_polys_int"]
    G = [[0] * n for _ in range(m)]
    for b in range(l):
        cur = list(polys[b])
        for r in range(m):
            for c in range(m):
                G[r][b * m + c] = cur[c]
            cur = [MUL4[lam][cur[-1]]] + cur[:-1]
    if border == 1:
        for r in range(m):
            G[r][n - 1] = 1
    return G


def is_hermitian_self_orthogonal(G):
    m = len(G)
    n = len(G[0])
    for i in range(m):
        gi = G[i]
        for j in range(i, m):
            gj = G[j]
            acc = 0
            for c in range(n):
                acc ^= MUL4[gi[c]][CONJ4[gj[c]]]
            if acc != 0:
                return False
    return True


def rank_gf4(G):
    m = len(G)
    n = len(G[0])
    M = [list(row) for row in G]
    inv4 = (0, 1, 3, 2)
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv_p = inv4[M[r][c]]
        if inv_p != 1:
            M[r] = [MUL4[x][inv_p] for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] ^ MUL4[f][M[r][j]] for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def prove_dual_distance_ge(G, d_target):
    """Exact unsymmetrized parity-check proof that d(ker(G^{(2)})) >= d_target (for d_target in {6, 7})."""
    m = len(G)
    n = len(G[0])
    cols = []
    for c in range(n):
        v = 0
        for r in range(m):
            v |= (CONJ4[G[r][c]] << (2 * r))
        cols.append(v)

    def scale(vec, sc):
        if sc == 1:
            return vec
        out = 0
        for r in range(m):
            x = (vec >> (2 * r)) & 3
            if x:
                out |= (MUL4[x][sc] << (2 * r))
        return out

    C1 = cols
    C2 = [scale(v, 2) for v in cols]
    C3 = [scale(v, 3) for v in cols]
    C = (None, C1, C2, C3)

    # Weight <= 4 check (all weight 1 and weight 2 syndromes nonzero & pairwise distinct)
    T2 = set()
    for i in range(n):
        if C1[i] == 0:
            return False
        for sc in (1, 2, 3):
            v = C[sc][i]
            if v in T2:
                return False
            T2.add(v)
    for i in range(n):
        for j in range(i + 1, n):
            for s1 in (1, 2, 3):
                v1 = C[s1][i]
                for s2 in (1, 2, 3):
                    v = v1 ^ C[s2][j]
                    if v == 0 or v in T2:
                        return False
                    T2.add(v)

    if d_target <= 5:
        return True

    # Weight 5 check (unsymmetrized: all wt-3 syndromes disjoint from T2)
    for i in range(n):
        vi = C1[i]
        for j in range(i + 1, n):
            for sj in (1, 2, 3):
                vij = vi ^ C[sj][j]
                for k in range(j + 1, n):
                    if (vij ^ C1[k]) in T2 or (vij ^ C2[k]) in T2 or (vij ^ C3[k]) in T2:
                        return False

    if d_target <= 6:
        return True

    # Weight 6 check (unsymmetrized: all canonical wt-3 syndromes pairwise distinct across all scalars)
    T3 = set()
    for i in range(n):
        vi = C1[i]
        for j in range(i + 1, n):
            for sj in (1, 2, 3):
                vij = vi ^ C[sj][j]
                for k in range(j + 1, n):
                    for sk in (1, 2, 3):
                        v = vij ^ C[sk][k]
                        if v in T3:
                            return False
                        T3.add(v)
    for i in range(n):
        for si in (2, 3):
            vi = C[si][i]
            for j in range(i + 1, n):
                for sj in (1, 2, 3):
                    vij = vi ^ C[sj][j]
                    for k in range(j + 1, n):
                        if (vij ^ C1[k]) in T3 or (vij ^ C2[k]) in T3 or (vij ^ C3[k]) in T3:
                            return False
    return True


def krawtchouk(j, i, n):
    s = 0
    for r in range(min(j, i) + 1):
        if j - r <= n - i:
            term = math.comb(i, r) * math.comb(n - i, j - r) * (3 ** (j - r))
            if r & 1:
                s -= term
            else:
                s += term
    return s


def exhaustive_we_small(G):
    """Exact Gray-code enumeration of all 4^m codewords for small m (e.g. m=9)."""
    m = len(G)
    n = len(G[0])
    bit_lo = [0] * (2 * m)
    bit_hi = [0] * (2 * m)
    for r in range(m):
        for sc_idx, sc in enumerate((1, 2)):
            lo = hi = 0
            for c in range(n):
                val = MUL4[G[r][c]][sc]
                if val & 1:
                    lo |= (1 << c)
                if val & 2:
                    hi |= (1 << c)
            bit_lo[2 * r + sc_idx] = lo
            bit_hi[2 * r + sc_idx] = hi
    counts = {}
    cur_lo = cur_hi = 0
    counts[0] = 1
    total = 1 << (2 * m)
    for step in range(1, total):
        lsb = (step & -step).bit_length() - 1
        cur_lo ^= bit_lo[lsb]
        cur_hi ^= bit_hi[lsb]
        w = (cur_lo | cur_hi).bit_count()
        counts[w] = counts.get(w, 0) + 1
    return counts


def main():
    t0 = time.time()
    root = pathlib.Path(__file__).resolve().parent
    idx = json.loads((root / "codes" / "index.json").read_text())
    codes = idx["codes"]
    assert len(codes) == 5, f"Expected 5 codes, got {len(codes)}"

    for entry in codes:
        cid = entry["id"]
        n = entry["n"]
        m = entry["k_hso"]
        d_dual = entry["d_dual"]
        d_primal = entry["d_primal"]

        G_txt = load_matrix_txt(root / entry["file"])
        G_poly = build_from_polys(entry)
        assert G_txt == G_poly, f"{cid}: matrix file disagrees with polynomial construction"
        assert len(G_txt) == m and all(len(row) == n for row in G_txt)
        assert rank_gf4(G_txt) == m, f"{cid}: rank != {m}"
        assert is_hermitian_self_orthogonal(G_txt), f"{cid}: G * G^dagger != 0"

        # Exact unsymmetrized parity-check proof of d(C^{perp_H}) >= d_dual
        assert prove_dual_distance_ge(G_txt, d_dual), f"{cid}: failed d_dual >= {d_dual}"

        # Explicit witness v* in C^{perp_H} of exact weight d_dual
        supp = entry["dual_witness_support"]
        assert len(supp) == d_dual, f"{cid}: witness weight != {d_dual}"
        seen = set()
        for pos, val in supp:
            assert 0 <= pos < n and val in (1, 2, 3) and pos not in seen
            seen.add(pos)
        for r in range(m):
            acc = 0
            for pos, val in supp:
                acc ^= MUL4[CONJ4[G_txt[r][pos]]][val]
            assert acc == 0, f"{cid}: witness not orthogonal to row {r}"
        # Since G has systematic I_m prefix, any nonzero c in C has c[:m] != 0 and wt(c) >= d_primal > d_dual
        assert d_primal > d_dual

        # Exact MacWilliams identity verification
        we = {int(k): int(v) for k, v in entry["primal_weight_enumerator"].items()}
        assert sum(we.values()) == 4 ** m, f"{cid}: sum(A_w) != 4^{m}"
        assert all(w % 2 == 0 for w in we), f"{cid}: odd weight in Hermitian SO code"
        assert min(w for w in we if w > 0) == d_primal
        assert we[d_primal] == entry["A_d_primal"]
        for j in range(11):
            num = sum(cnt * krawtchouk(j, w, n) for w, cnt in we.items())
            assert num % (4 ** m) == 0
            aj_dual = num // (4 ** m)
            assert aj_dual == entry["dual_low_weights"][str(j)], f"{cid}: MacWilliams mismatch at j={j}"
            if 1 <= j < d_dual:
                assert aj_dual == 0
        assert entry["dual_low_weights"][str(d_dual)] == entry["A_d_dual"] > 0

        # Live exhaustive enumeration for m == 9 ([36, 9, 18]_4)
        if m == 9:
            live_we = exhaustive_we_small(G_txt)
            assert live_we == we, f"{cid}: live exhaustive weight enumerator mismatch"

        print(
            f"[PASS] {cid:19s} | HSO [{n:2d},{m:2d},{d_primal:2d}]_4 "
            f"| d_dual={d_dual} (A_{d_dual}^perp={entry['A_d_dual']}) "
            f"| CRSS [[{n:2d},{entry['k_crss']:2d},{d_dual}]]_2 "
            f"(prior {entry['prior_codetables_lb']}-{entry['prior_codetables_ub']})"
        )

    # Must-fail mutation control: mutate last entry of the last code's generator matrix
    G_mut = load_matrix_txt(root / codes[-1]["file"])
    G_mut[-1][-1] ^= 1
    assert not is_hermitian_self_orthogonal(G_mut), "MUTATION CONTROL FAILED: mutated matrix still passed HSO check!"
    print(f"[PASS] Must-fail mutation control rejected single-entry perturbation of {codes[-1]['id']} (G*G^dagger != 0)")
    print(f"ALL {len(codes)} HERMITIAN SELF-ORTHOGONAL CODES VERIFIED IN {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
