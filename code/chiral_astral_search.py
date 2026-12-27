#!/usr/bin/env python3
"""
Computations for "Tangents at roots of unity and the nonexistence of chiral
astral k-configurations for every odd k >= 5".

Reproduces every number reported in Section 5 of the paper.

    python3 chiral_astral_search.py lemma   --mmax 300
    python3 chiral_astral_search.py search  --mmin 7 --mmax 54
    python3 chiral_astral_search.py steps   --mmin 7 --mmax 30
    python3 chiral_astral_search.py control --mmin 5 --mmax 30

Requires Python 3.8+ and NumPy only.

Setup (Section 2 of the paper).  Rotation of order m about 0, w = exp(2 pi i/m).
Point orbits p_i w^a, line orbits {z : Re(conj(u_t w^b) z) = 1}, i,t = 0,1,2.
With z_it = p_i conj(u_t), the point p_i w^a lies on line (t,b) iff
Re(z_it w^(a-b)) = 1.  By Lemma 8 the pairs (i,i) meet once and the six pairs
(i,t), i != t, meet twice, at offsets d1 != d2, so z_it = 2/(w^d1 + w^d2).

Enumeration.  Write delta_e = d2 - d1 for each double pair e.  The rank one
identity z11 z22 z33 = z12 z23 z31 = z13 z21 z32 and the requirement that the
single pairs lie on some tangent at an m-th root of unity give the necessary
modulus conditions
    C(d12) C(d31) / C(d32),  C(d23) C(d12) / C(d13),  C(d31) C(d23) / C(d21)
each equal to C(k) = 2|cos(pi k/m)| for some integer k, and
    C(d13) C(d21) C(d32) = C(d12) C(d23) C(d31),
where C(d) = 2|cos(pi d/m)|.  These are matched with a loose tolerance (1e-7),
so no true solution can be missed; every survivor is then tested directly.
The gauge (relabelling each orbit by a rotation) is fixed by taking the first
offset 0 on the five edges of a spanning tree of the 6-cycle of double pairs;
the sixth edge's first offset x runs over Z_m.
"""
import argparse, itertools, math, collections
import numpy as np

TWO = [(0, 1), (1, 2), (2, 0), (0, 2), (1, 0), (2, 1)]
TREE = [(0, 1), (2, 0), (0, 2), (1, 0), (1, 2)]
LAST = (2, 1)
TOL_MATCH = 1e-7      # loose: used only to generate candidates
TOL_EXACT = 1e-8      # incidence / identity tests on candidates


def solve_ab(z):
    """Factor z_it = a_i b_t along the spanning tree, with a_0 = 1."""
    a = [None] * 3; b = [None] * 3; a[0] = 1 + 0j
    changed = True
    while changed:
        changed = False
        for (i, t) in TREE:
            if a[i] is not None and b[t] is None:
                b[t] = z[(i, t)] / a[i]; changed = True
            if b[t] is not None and a[i] is None:
                a[i] = z[(i, t)] / b[t]; changed = True
    return a, b


def candidates(m):
    """Yield (a, b) for every gauge-fixed offset assignment passing the modulus
    conditions and the consistency of the sixth double pair."""
    w = np.exp(2j * np.pi / m)
    C = lambda d: 2 * abs(math.cos(math.pi * d / m))
    deltas = [d for d in range(1, m) if 2 * d != m]
    L = {d: math.log(C(d)) for d in deltas}
    Cs = [math.log(C(k)) for k in range(m) if 2 * k != m]
    isC = lambda v: any(abs(v - c) < TOL_MATCH for c in Cs)
    S = {}
    for x in deltas:
        for y in deltas:
            l = [zz for zz in deltas if isC(L[x] + L[y] - L[zz])]
            if l:
                S[(x, y)] = l
    for d12, d31, d23 in itertools.product(deltas, repeat=3):
        for d32 in S.get((d12, d31), []):
            for d13 in S.get((d23, d12), []):
                for d21 in S.get((d31, d23), []):
                    if abs(L[d13] + L[d21] + L[d32] - L[d12] - L[d23] - L[d31]) > TOL_MATCH:
                        continue
                    dl = {(0, 1): d12, (2, 0): d31, (1, 2): d23,
                          (2, 1): d32, (0, 2): d13, (1, 0): d21}
                    for x in range(m):
                        vol = {e: (0, dl[e]) for e in TREE}
                        vol[LAST] = (x, (x + dl[LAST]) % m)
                        z = {e: 2 / (w ** vol[e][0] + w ** vol[e][1]) for e in TWO}
                        a, b = solve_ab(z)
                        if abs(a[2] * b[1] - z[LAST]) > TOL_EXACT:
                            continue
                        yield a, b


def is_configuration(a, b, m, k):
    """Direct test: c*m distinct points, c*m distinct lines, exactly k incidences each."""
    c = len(a); w = np.exp(2j * np.pi / m)
    P = np.array([a[i] * w ** j for i in range(c) for j in range(m)])
    U = np.array([np.conj(b[t]) * w ** j for t in range(c) for j in range(m)])
    D = np.abs(P[:, None] - P[None, :]); np.fill_diagonal(D, np.inf)
    E = np.abs(U[:, None] - U[None, :]); np.fill_diagonal(E, np.inf)
    if D.min() < 1e-7 or E.min() < 1e-7:
        return False
    M = np.abs(np.real(np.conj(U)[None, :] * P[:, None]) - 1) < TOL_EXACT
    return bool((M.sum(1) == k).all() and (M.sum(0) == k).all())


def cmd_lemma(args):
    """Lemma 10: z = r e^{i pi q/m} on the tangent at w^{-d} => also at w^{-d'}, d' = -q-d."""
    checked = viol = 0
    for m in range(3, args.mmax + 1):
        w = np.exp(2j * np.pi / m)
        for q in range(2 * m):
            for d in range(m):
                c = math.cos(math.pi * (q + 2 * d) / m)
                if c <= 1e-12:
                    continue
                r = 1 / c; z = r * np.exp(1j * math.pi * q / m); checked += 1
                dp = (-q - d) % m
                ok = abs((z * w ** dp).real - 1) < 1e-9 and ((dp != d % m) == (r > 1 + 1e-12))
                viol += not ok
    print(f"lemma: m=3..{args.mmax}: cases={checked} violations={viol}")


def cmd_search(args):
    for m in range(args.mmin, args.mmax + 1):
        ncand = nvalid = 0
        for a, b in candidates(m):
            ncand += 1
            nvalid += is_configuration(a, b, m, 5)
        print(f"search: m={m} n={3*m} candidates={ncand} valid_configurations={nvalid}", flush=True)


def cmd_steps(args):
    total = collections.Counter()
    for m in range(args.mmin, args.mmax + 1):
        w = np.exp(2j * np.pi / m); cnt = collections.Counter()
        for a, b in candidates(m):
            cnt["candidates"] += 1
            for (i, t) in TWO:
                zz = a[i] * b[t]
                if abs(zz) <= 1 + 1e-12: cnt["VIOLATION |z|<=1 on double pair"] += 1
                if sum(abs((zz * w ** d).real - 1) < TOL_EXACT for d in range(m)) != 2:
                    cnt["VIOLATION double pair without exactly 2 incidences"] += 1
            unimod = 0
            for i in range(3):
                zi = a[i] * b[i]
                qq = np.angle(zi) * m / math.pi
                if abs(qq - round(qq)) > 1e-6: cnt["VIOLATION single pair argument"] += 1
                ni = sum(abs((zi * w ** d).real - 1) < TOL_EXACT for d in range(m))
                cnt[f"single pair incidences={ni}"] += 1
                if ni == 1 and abs(abs(zi) - 1) > TOL_EXACT: cnt["VIOLATION single incidence with |z|!=1"] += 1
                unimod += abs(abs(zi) - 1) < TOL_EXACT
            if unimod == 3: cnt["VIOLATION all three single pairs unimodular"] += 1
            lhs = a[0] * b[0] * a[1] * b[1] * a[2] * b[2]
            rhs = a[0] * b[1] * a[1] * b[2] * a[2] * b[0]
            if abs(lhs - rhs) > TOL_EXACT: cnt["VIOLATION rank one identity"] += 1
        total.update(cnt)
        print(f"steps: m={m} " + " ".join(f"[{k}]={v}" for k, v in sorted(cnt.items())), flush=True)
    print("steps: totals " + " ".join(f"[{k}]={v}" for k, v in sorted(total.items())))


def cmd_control(args):
    """Same method for k=4 with two orbits (every pair meets twice)."""
    E4 = [(0, 0), (1, 0), (1, 1), (0, 1)]
    for m in range(args.mmin, args.mmax + 1):
        w = np.exp(2j * np.pi / m); found = 0
        for dl in itertools.product([d for d in range(1, m) if 2 * d != m], repeat=4):
            C = [2 * abs(math.cos(math.pi * d / m)) for d in dl]
            if abs(C[0] * C[2] - C[1] * C[3]) > 1e-9:
                continue
            for x in range(m):
                vol = {E4[0]: (0, dl[0]), E4[1]: (0, dl[1]), E4[2]: (0, dl[2]), E4[3]: (x, (x + dl[3]) % m)}
                z = {e: 2 / (w ** v[0] + w ** v[1]) for e, v in vol.items()}
                a1 = z[(1, 0)] / z[(0, 0)]; b1 = z[(1, 1)] / a1
                if abs(b1 - z[(0, 1)]) > TOL_EXACT:
                    continue
                found += is_configuration([1, a1], [z[(0, 0)], b1], m, 4)
        print(f"control k=4: m={m} n={2*m} valid_configurations={found}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("task", choices=["lemma", "search", "steps", "control"])
    ap.add_argument("--mmin", type=int, default=7)
    ap.add_argument("--mmax", type=int, default=20)
    args = ap.parse_args()
    {"lemma": cmd_lemma, "search": cmd_search, "steps": cmd_steps, "control": cmd_control}[args.task](args)
