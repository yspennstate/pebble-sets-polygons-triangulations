"""Half-weight variant, counted independently: a mark interior to an open vertex triangle gives it 1,
a mark on the relative interior of one of its sides gives it 1/2; every vertex triangle must receive
exactly 1. Counted up to motion inside the strata of the diagonal arrangement, marks free in number,
at most two marks per stratum. Strata are sampled as in pebble_enum.py. Weights are doubled (2 and 1,
demand 2). Each configuration is counted once: the triangle chosen at each step receives its whole
demand at that step, as one stratum or an unordered pair of strata."""
import itertools, sys
from fractions import Fraction as F
import pebble_enum as pe


def strata_of(V):
    # reuse pebble_enum's sampling by calling analyse internals: replicate minimal parts
    V = [(F(x), F(y)) for x, y in V]
    n = len(V)
    lines = list(itertools.combinations(range(n), 2))
    diags = [(i, j) for i, j in lines if (j - i) % n not in (1, n - 1)]
    tris = list(itertools.combinations(range(n), 3))
    cross, sgn = pe.cross, pe.sgn

    def inside_strict(p):
        return all(cross(V[i], V[(i + 1) % n], p) > 0 for i in range(n))
    pts = {}
    for (a, b), (c, d) in itertools.combinations(diags, 2):
        if len({a, b, c, d}) < 4:
            continue
        q = pe.inter(V[a], V[b], V[c], V[d])
        if q is not None and inside_strict(q):
            pts[q] = 1
    samples = list(pts)
    for a, b in diags:
        on = sorted(set([V[a], V[b]] + [q for q in pts if cross(V[a], V[b], q) == 0]),
                    key=lambda q: (q[0] - V[a][0]) ** 2 + (q[1] - V[a][1]) ** 2)
        samples += [((u[0] + w[0]) / 2, (u[1] + w[1]) / 2) for u, w in zip(on, on[1:])]
    # chamber samples: reuse analyse's sector sampling through a light copy
    import functools
    def half(d):
        return 0 if (d[1] > 0 or (d[1] == 0 and d[0] > 0)) else 1
    def cmp(d1, d2):
        h1, h2 = half(d1), half(d2)
        if h1 != h2:
            return h1 - h2
        c = d1[0] * d2[1] - d1[1] * d2[0]
        return -1 if c > 0 else (1 if c < 0 else 0)
    eps = F(1, 10**6)
    for v in list(pts) + V:
        dirs = []
        for i, j in lines:
            if cross(V[i], V[j], v) == 0:
                dx, dy = V[j][0] - V[i][0], V[j][1] - V[i][1]
                dirs += [(dx, dy), (-dx, -dy)]
        dirs = sorted(dirs, key=functools.cmp_to_key(cmp))
        u = []
        for d in dirs:
            if not u or cmp(u[-1], d) != 0:
                u.append(d)
        for k in range(len(u)):
            d1, d2 = u[k], u[(k + 1) % len(u)]
            n1 = max(abs(d1[0]), abs(d1[1])); n2 = max(abs(d2[0]), abs(d2[1]))
            bx, by = d1[0] / n1 + d2[0] / n2, d1[1] / n1 + d2[1] / n2
            if bx == 0 and by == 0:
                bx, by = -d1[1] / n1, d1[0] / n1
            samples.append((v[0] + eps * bx, v[1] + eps * by))
    S = {}
    for p in samples:
        if inside_strict(p):
            S.setdefault(tuple(sgn(cross(V[i], V[j], p)) for i, j in lines), p)
    strata = list(S.values())

    def weight(p, t):
        a, b, c = (V[i] for i in t)
        s = sgn(cross(a, b, c))
        sides = [(a, b), (b, c), (c, a)]
        vals = [sgn(cross(x, y, p)) for x, y in sides]
        if all(v == s for v in vals):
            return 2
        if vals.count(0) == 1 and all(v == s for v in vals if v != 0):
            return 1
        return 0
    W = [[weight(p, t) for t in tris] for p in strata]
    return strata, W, tris


def count_half(V):
    strata, W, tris = strata_of(V)
    m = len(tris)
    from collections import Counter
    cnt = Counter()
    sup = [[s for s in range(len(strata)) if W[s][k] > 0] for k in range(m)]

    def fits(res, add):
        return all(res[k] - add[k] >= 0 for k in range(m))

    def rec(res, marks, occ_pairs):
        ks = [k for k in range(m) if res[k] > 0]
        if not ks:
            cnt[marks] += 1
            return
        best = None
        for k in ks:
            opts = []
            single = [s for s in sup[k] if W[s][k] == res[k]]
            for s in single:
                if fits(res, W[s]):
                    opts.append((s,))
            if res[k] == 2:
                ones = [s for s in sup[k] if W[s][k] == 1]
                for i, s in enumerate(ones):
                    for t in ones[i:]:
                        add = [W[s][q] + W[t][q] for q in range(m)]
                        if fits(res, add):
                            opts.append((s, t))
            if best is None or len(opts) < len(best[1]):
                best = (k, opts)
                if not opts:
                    return
        for choice in best[1]:
            r2 = list(res)
            for s in choice:
                for q in range(m):
                    r2[q] -= W[s][q]
            rec(r2, marks + len(choice), occ_pairs)

    rec([2] * m, 0, 0)
    return len(strata), dict(sorted(cnt.items()))


if __name__ == "__main__":
    cases = {
        "hexagon (i,i^2) nonconcurrent": [(i, i * i) for i in range(6)],
        "hexagon concurrent": [(2, 0), (1, 2), (-1, 2), (-2, 0), (-1, -2), (1, -2)],
        "pentagon (i,i^2)": [(i, i * i) for i in range(5)],
        "heptagon (i,i^2)": [(i, i * i) for i in range(7)],
    }
    for name, V in cases.items():
        Vf = [(F(x), F(y)) for x, y in V]
        if sum(pe.cross((0, 0), Vf[i], Vf[(i + 1) % len(Vf)]) for i in range(len(Vf))) < 0:
            V = V[::-1]
        ns, c = count_half(V)
        print(name, "strata", ns, "half-weight classes by number of marks", c, "total", sum(c.values()), flush=True)
