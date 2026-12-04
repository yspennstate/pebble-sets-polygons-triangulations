"""Independent count of point sets in a convex polygon with exactly one point in every open vertex
triangle, by number of points, up to motion inside the strata of the diagonal arrangement.

Strata: open chambers, open segments of diagonals between consecutive crossings, crossing points.
Sampling (different from the sign-vector offset method): every crossing point; the midpoint of every
segment between consecutive arrangement points on a diagonal; and, around every arrangement point v
(crossings and polygon vertices), one point in each angular sector between consecutive lines through v,
at a small rational distance. Every chamber has a vertex at an arrangement point, so every chamber is
sampled. Strata are identified by their sign vectors with respect to all diagonal lines; the sampling is
repeated at a smaller distance and must give the same set of sign vectors. Exact rational arithmetic."""
import itertools, sys
from fractions import Fraction as F


def cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def sgn(x):
    return (x > 0) - (x < 0)


def inter(p1, p2, p3, p4):
    d = (p1[0] - p2[0]) * (p3[1] - p4[1]) - (p1[1] - p2[1]) * (p3[0] - p4[0])
    if d == 0:
        return None
    t = ((p1[0] - p3[0]) * (p3[1] - p4[1]) - (p1[1] - p3[1]) * (p3[0] - p4[0])) / d
    return (p1[0] + t * (p2[0] - p1[0]), p1[1] + t * (p2[1] - p1[1]))


def analyse(V, eps_list=(F(1, 10**6), F(1, 10**8))):
    V = [(F(x), F(y)) for x, y in V]
    n = len(V)
    # orient counterclockwise
    area = sum(cross((0, 0), V[i], V[(i + 1) % n]) for i in range(n))
    assert area > 0, "give the vertices counterclockwise"
    diags = [(i, j) for i, j in itertools.combinations(range(n), 2) if (j - i) % n not in (1, n - 1)]
    lines = [(i, j) for i, j in itertools.combinations(range(n), 2)]  # all chords incl. sides for sign vectors
    tris = list(itertools.combinations(range(n), 3))

    def inside_strict(p):
        return all(cross(V[i], V[(i + 1) % n], p) > 0 for i in range(n))

    # crossings of diagonals strictly inside
    pts = {}
    for (a, b), (c, d) in itertools.combinations(diags, 2):
        if len({a, b, c, d}) < 4:
            continue
        # crossing iff ends alternate
        q = inter(V[a], V[b], V[c], V[d])
        if q is not None and inside_strict(q):
            pts[q] = 1
    arr = list(pts) + V
    samples = list(pts)
    # segment midpoints on each diagonal
    for a, b in diags:
        on = [V[a], V[b]] + [q for q in pts if cross(V[a], V[b], q) == 0]
        key = lambda q: (q[0] - V[a][0]) ** 2 + (q[1] - V[a][1]) ** 2
        on = sorted(set(on), key=key)
        for u, w in zip(on, on[1:]):
            samples.append(((u[0] + w[0]) / 2, (u[1] + w[1]) / 2))

    def sign_vec(p):
        return tuple(sgn(cross(V[i], V[j], p)) for i, j in lines)

    def sectors(v, eps):
        # directions of all chords through v
        dirs = []
        for i, j in lines:
            if cross(V[i], V[j], v) == 0:
                dx, dy = V[j][0] - V[i][0], V[j][1] - V[i][1]
                dirs += [(dx, dy), (-dx, -dy)]
        out = []
        # sort directions by angle exactly using half-plane + cross product
        def half(d):
            return 0 if (d[1] > 0 or (d[1] == 0 and d[0] > 0)) else 1
        import functools
        def cmp(d1, d2):
            h1, h2 = half(d1), half(d2)
            if h1 != h2:
                return h1 - h2
            c = d1[0] * d2[1] - d1[1] * d2[0]
            return -1 if c > 0 else (1 if c < 0 else 0)
        dirs = sorted(dirs, key=functools.cmp_to_key(cmp))
        uniq = []
        for d in dirs:
            if not uniq or cmp(uniq[-1], d) != 0:
                uniq.append(d)
        for k in range(len(uniq)):
            d1, d2 = uniq[k], uniq[(k + 1) % len(uniq)]
            # bisector-ish direction: normalised sum (scale-free enough with tiny eps)
            n1 = max(abs(d1[0]), abs(d1[1])); n2 = max(abs(d2[0]), abs(d2[1]))
            bx, by = d1[0] / n1 + d2[0] / n2, d1[1] / n1 + d2[1] / n2
            if bx == 0 and by == 0:  # opposite directions: rotate
                bx, by = -d1[1] / n1, d1[0] / n1
            out.append((v[0] + eps * bx, v[1] + eps * by))
        return out

    results = []
    for eps in eps_list:
        S = {}
        for p in samples + [q for v in arr for q in sectors(v, eps)]:
            if inside_strict(p):
                S.setdefault(sign_vec(p), p)
        results.append(S)
    assert set(results[0]) == set(results[1]), "sampling not stable"
    S = results[0]
    strata = list(S.values())

    def in_open_tri(p, t):
        a, b, c = (V[i] for i in t)
        s = cross(a, b, c)
        return sgn(cross(a, b, p)) == sgn(s) and sgn(cross(b, c, p)) == sgn(s) and sgn(cross(c, a, p)) == sgn(s)

    masks = []
    for p in strata:
        m = 0
        for k, t in enumerate(tris):
            if in_open_tri(p, t):
                m |= 1 << k
        masks.append(m)
    full = (1 << len(tris)) - 1
    empty = sum(1 for m in masks if m == 0)
    # count exact covers by size (strata with empty mask counted separately: they could be added freely)
    from collections import Counter
    cnt = Counter()
    by_tri = [[s for s, m in enumerate(masks) if m >> k & 1] for k in range(len(tris))]

    def rec(cov, used, size):
        if cov == full:
            cnt[size] += 1
            return
        # pick uncovered triangle with fewest options
        best = None
        for k in range(len(tris)):
            if not cov >> k & 1:
                opts = [s for s in by_tri[k] if masks[s] & cov == 0]
                if best is None or len(opts) < len(best[1]):
                    best = (k, opts)
                    if not opts:
                        return
        for s in best[1]:
            rec(cov | masks[s], used, size + 1)

    rec(0, (), 0)
    return len(strata), empty, dict(sorted(cnt.items()))


if __name__ == "__main__":
    cases = {
        "pentagon (i,i^2)": [(i, i * i) for i in range(5)],
        "hexagon (i,i^2) nonconcurrent": [(i, i * i) for i in range(6)],
        "hexagon concurrent": [(2, 0), (1, 2), (-1, 2), (-2, 0), (-1, -2), (1, -2)],
        "quadrilateral": [(0, 0), (2, 0), (3, 2), (0, 1)],
        "heptagon (i,i^2)": [(i, i * i) for i in range(7)],
        "regular-like heptagon with a concurrence": None,
    }
    for name, V in cases.items():
        if V is None:
            continue
        # (i, i^2) for i>=0 is counterclockwise? check orientation and reverse if needed
        Vf = [(F(x), F(y)) for x, y in V]
        a = sum(cross((0, 0), Vf[i], Vf[(i + 1) % len(Vf)]) for i in range(len(Vf)))
        if a < 0:
            V = V[::-1]
        ns, emp, c = analyse(V)
        print(name, "strata", ns, "strata in no open triangle", emp, "covers by size", c, flush=True)
