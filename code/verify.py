#!/usr/bin/env python3
"""Verification for "Density and Extremal Bounds for Zeros of Graph Polynomials".

Default run (exact integer and rational arithmetic, standard library only):
  1. Theorem 6, 4 <= n <= 10: generate every tree by leaf addition, remove isomorphic copies
     with canonical rooted encodings, compute the general position polynomial by distance
     equalities on triples, check the candidate W has a root left of -R, check every other
     tree has all roots in |z| < R (Schur-Cohn reduction on Psi_T(Rz)), and check the
     Lipschitz bound that rules out a second exterior root.
  2. Formula (1): acyclic polynomial of J_{m,w,H} by testing every vertex subset.
  3. Formula (2): general position polynomial of the comb T_{m,w,H}.
Optional:  --extended  repeats the maximizer comparison (floating point, needs numpy) for
every tree through 16 vertices and checks the counting lemma a_k <= (n-1) a_{k+1} for d >= 5.
"""
import sys
from fractions import Fraction as Fr
from itertools import combinations
from math import comb

# ---------------------------------------------------------------- trees
def canon_rooted(adj, root, parent=-1):
    return tuple(sorted(canon_rooted(adj, c, root) for c in adj[root] if c != parent))

def canon(adj):
    return min(canon_rooted(adj, r) for r in range(len(adj)))

def trees_up_to(nmax):
    """Yield (n, list of adjacency lists) for n = 1..nmax by leaf addition."""
    level = {canon([[]]): [[]]}
    yield 1, list(level.values())
    for n in range(2, nmax + 1):
        nxt = {}
        for adj in level.values():
            for v in range(n - 1):
                new = [list(a) for a in adj] + [[v]]
                new[v].append(n - 1)
                key = canon(new)
                if key not in nxt:
                    nxt[key] = new
        level = nxt
        yield n, list(level.values())

def distances(adj):
    n = len(adj); D = []
    for s in range(n):
        d = [-1] * n; d[s] = 0; q = [s]
        for x in q:
            for y in adj[x]:
                if d[y] < 0: d[y] = d[x] + 1; q.append(y)
        D.append(d)
    return D

def gp_poly(D):
    """Coefficients of the general position polynomial: no x in S lies on a geodesic
    between two other members, i.e. d(u,x)+d(x,v) != d(u,v) for distinct u,v,x in S."""
    n = len(D)
    on = [[0] * n for _ in range(n)]          # on[u][v]: mask of x strictly between u and v
    for u in range(n):
        for v in range(n):
            if u != v:
                on[u][v] = sum(1 << x for x in range(n)
                               if x != u and x != v and D[u][x] + D[x][v] == D[u][v])
    c = [0] * (n + 1)
    def rec(start, mem, mask, k):
        c[k] += 1
        for x in range(start, n):
            if any(on[x][u] & mask for u in mem):      # some member between x and u
                continue
            if any(on[u][v] >> x & 1 for u, v in combinations(mem, 2)):   # x between members
                continue
            rec(x + 1, mem + [x], mask | 1 << x, k + 1)
    rec(0, [], 0, 0)
    while c[-1] == 0: c.pop()
    return c

def all_roots_in_unit_disk(c):
    """Schur-Cohn reduction with integers: c = ascending coefficients, real."""
    c = list(c)
    while len(c) > 1:
        a, b = c[0], c[-1]
        if abs(a) >= abs(b):
            return False
        j = len(c) - 1
        g = [b * c[i] - a * c[j - i] for i in range(j + 1)]
        assert g[0] == 0
        c = g[1:]
        from math import gcd
        h = 0
        for x in c: h = gcd(h, x)
        c = [x // h for x in c]
    return c[0] != 0

def scaled(c, R):
    """Integer coefficients of q^d * Psi(Rz) with R = p/q."""
    p, q = R.numerator, R.denominator; d = len(c) - 1
    return [c[k] * p**k * q**(d - k) for k in range(d + 1)]

def evalp(c, x):
    return sum(ck * x**k for k, ck in enumerate(c))

def leaves(adj): return sum(1 for a in adj if len(a) == 1)

def is_spider_11(adj):
    n = len(adj)
    br = [v for v in range(n) if len(adj[v]) >= 3]
    if len(br) != 1 or len(adj[br[0]]) != 3: return False
    return sum(1 for u in adj[br[0]] if len(adj[u]) == 1) >= 2 if n > 4 else True

def is_double_comet(adj):
    br = [v for v in range(len(adj)) if len(adj[v]) >= 3]
    return (len(br) == 2 and all(len(adj[v]) == 3 for v in br)
            and all(sum(1 for u in adj[v] if len(adj[u]) == 1) == 2 for v in br))

RTAB = {4: Fr(5), 5: Fr(4), 6: Fr(4), 7: Fr(9, 2), 8: Fr(21, 4), 9: Fr(7), 10: Fr(9)}
TABLE = {4: 1, 5: 2, 6: 5, 7: 10, 8: 22, 9: 46, 10: 105}

def check_theorem6():
    ok = True; total = 0
    print('Theorem 6, 4 <= n <= 10 (exact arithmetic)')
    for n, ts in trees_up_to(10):
        if n in (2, 3):
            assert len(ts) == 1
        if n < 4: continue
        R = RTAB[n]; total += len(ts)
        cands = [t for t in ts if (is_spider_11(t) if n <= 8 else is_double_comet(t))]
        assert len(cands) == 1, n
        cand = cands[0]
        Wc = gp_poly(distances(cand))
        W = ([1, n, comb(n, 2), n - 3] if n <= 8 else [1, n, comb(n, 2), 2 * n - 6, 1])
        okW = Wc == W
        sign = (-1) ** (len(W) - 1) * evalp(W, -R) < 0
        if n <= 8:
            lip = Fr(n) / R**2 + Fr(2) / R**3 < n - 3
        else:
            lip = Fr(comb(n, 2)) / R**2 + Fr(2 * n) / R**3 + Fr(3) / R**4 < 1
        inside = 0
        for t in ts:
            if t is cand: continue
            if all_roots_in_unit_disk(scaled(gp_poly(distances(t)), R)): inside += 1
        good = okW and sign and lip and inside == len(ts) - 1 == TABLE[n]
        ok &= good
        print(f'  n={n:2d} trees={len(ts):3d} R={str(R):>4}  W matches={okW}  '
              f'(-1)^deg W(-R)<0={sign}  Lipschitz<linear={lip}  others inside |z|<R: {inside}/{len(ts)-1}')
    print(f'  trees checked for 4<=n<=10: {total}')
    return ok

# ---------------------------------------------------------------- formula (1)
def join_adj(m, w, H):
    n = H + m * w; adj = [set() for _ in range(n)]
    cen = list(range(H))
    for a, b in combinations(cen, 2): adj[a].add(b); adj[b].add(a)
    for j in range(m):
        cl = list(range(H + j * w, H + (j + 1) * w))
        for a, b in combinations(cl, 2): adj[a].add(b); adj[b].add(a)
        for a in cl:
            for c in cen: adj[a].add(c); adj[c].add(a)
    return [sorted(a) for a in adj]

def acyclic_all_subsets(adj):
    """Test every subset: induced subgraph is a forest iff edges = vertices - components."""
    n = len(adj); nb = [sum(1 << u for u in a) for a in adj]
    c = [0] * (n + 1)
    for S in range(1 << n):
        verts = [v for v in range(n) if S >> v & 1]
        e = sum(bin(nb[v] & S).count('1') for v in verts) // 2
        if e > len(verts) - 1 and verts:
            continue
        seen = 0; comp = 0
        for v in verts:
            if seen >> v & 1: continue
            comp += 1; stack = [v]; seen |= 1 << v
            while stack:
                x = stack.pop(); new = nb[x] & S & ~seen; seen |= new
                while new:
                    b = new & -new; new ^= b; stack.append(b.bit_length() - 1)
        if e == len(verts) - comp:
            c[len(verts)] += 1
    while c[-1] == 0: c.pop()
    return c

def polymul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] += x * y
    return r

def polypow(a, k):
    r = [1]
    for _ in range(k): r = polymul(r, a)
    return r

def polyadd(*ps):
    r = [0] * max(len(p) for p in ps)
    for p in ps:
        for i, x in enumerate(p): r[i] += x
    while len(r) > 1 and r[-1] == 0: r.pop()
    return r

def formula1(m, w, H):
    q = [1, w]; P = [1, w, comb(w, 2)]
    return polyadd(polypow(P, m), [0] + [H * x for x in polypow(q, m)], [0, 0, comb(H, 2)])

def check_formula1():
    print('Formula (1), joins J_{m,w,H}, every vertex subset tested')
    ok = True; subsets = 0; graphs = 0
    for m in range(2, 5):
        for w in range(2, 4):
            for H in range(1, 5):
                adj = join_adj(m, w, H); n = len(adj)
                if n > 16: continue
                good = acyclic_all_subsets(adj) == formula1(m, w, H)
                ok &= good; subsets += 1 << n; graphs += 1
                if not good: print('  MISMATCH', m, w, H)
    print(f'  joins: {graphs}, subsets tested: {subsets:,}, all match: {ok}')
    return ok

# ---------------------------------------------------------------- formula (2)
def comb_adj(m, w, H):
    edges = []; n = 0
    spine = list(range(m)); n = m
    edges += [(i, i + 1) for i in range(m - 1)]
    for i in range(m):
        prev = i
        for _ in range(w):
            edges.append((prev, n)); prev = n; n += 1
    prev = m - 1
    for _ in range(H):
        edges.append((prev, n)); prev = n; n += 1
    adj = [[] for _ in range(n)]
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    return adj

def formula2(m, w, H):
    y = w + 1; N = m * y + H; q = [1, w]
    qm1 = polyadd(polypow(q, m), [-1])                      # q^m - 1, divisible by wz
    t1 = [0] + [Fr(H * y, w) * x for x in qm1]              # (Hy/w) z (q^m - 1)
    t2 = [Fr(y * y, w * w) * x for x in polyadd(qm1, [0, -m * w])]
    base = [1, N, m * comb(y, 2) + comb(H, 2)]
    r = polyadd(base, t1, t2)
    assert all(Fr(x).denominator == 1 for x in r)
    return [int(x) for x in r]

def check_formula2():
    print('Formula (2), combs T_{m,w,H}')
    ok = True; k = 0
    for m in range(2, 7):
        for w in range(2, 4):
            for H in range(1, 8):
                adj = comb_adj(m, w, H)
                if len(adj) > 24: continue
                assert max(len(a) for a in adj) == 3
                good = gp_poly(distances(adj)) == formula2(m, w, H)
                ok &= good; k += 1
                if not good: print('  MISMATCH', m, w, H)
    print(f'  combs: {k}, all match: {ok}')
    return ok

# ---------------------------------------------------------------- extended
def extended(nmax=16):
    import numpy as np
    print(f'Extended (floating point): unique maximizer for every tree through {nmax} vertices')
    ok = True
    for n, ts in trees_up_to(nmax):
        if n < 2: continue
        rows = []
        for t in ts:
            c = gp_poly(distances(t))
            if leaves(t) >= 5:
                ok &= all(c[k] <= (n - 1) * c[k + 1] for k in range(len(c) - 1))
            rows.append((max(abs(np.roots(c[::-1]))), t))
        rows.sort(key=lambda r: -r[0])
        best = rows[0][1]
        if n <= 3: kind = all(len(a) <= 2 for a in best)
        elif n <= 8: kind = is_spider_11(best)
        else: kind = is_double_comet(best)
        gap = rows[0][0] - rows[1][0] if len(rows) > 1 else float('inf')
        ok &= kind and gap > 1e-6
        print(f'  n={n:2d} trees={len(ts):5d} max={rows[0][0]:.6f} expected maximizer={kind} gap={gap:.4f}')
    print(f'  counting lemma and maximizer hold: {ok}')
    return ok

if __name__ == '__main__':
    results = [check_theorem6(), check_formula1(), check_formula2()]
    if '--extended' in sys.argv:
        results.append(extended())
    print('ALL CHECKS PASSED' if all(results) else 'SOME CHECK FAILED')
    sys.exit(0 if all(results) else 1)
