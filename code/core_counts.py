"""Pebble sets of the parabola n-gon (i, i^2) by number of core points, and the half-weight count (exact arithmetic).
usage: core_counts.py [n ...]  (default 8)
- pebble sets of the parabola n-gon (i, i^2): total and by number of core points, via the triangulation
  bijection (triangulations of the dual polygon by support-3 triples; core = triangles with no boundary side)
- half-weight configurations via dissections (support-3 triangles + quadrilaterals {i-1,i,j-1,j})
- extra-point sets (Theorem 1.2: n>=7 forces pebble sets, so equal to the pebble count)."""
import sys, time
from functools import lru_cache
from collections import Counter
import bijection_check as bc
import half_dissection_check as hd


def core_poly(n, tri):
    tri = set(tri)

    def is_core(a, b, c):
        return not ((b - a) % n == 1 or (c - b) % n == 1 or (a - c) % n == 1)

    @lru_cache(None)
    def H(a, d):
        if d - a < 2:
            return {0: 1}
        out = Counter()
        for b in range(a + 1, d):
            if (a, b, d) in tri:
                w = 1 if is_core(a, b, d) else 0
                for k1, v1 in H(a, b).items():
                    for k2, v2 in H(b, d).items():
                        out[k1 + k2 + w] += v1 * v2
        return dict(out)
    return dict(sorted(H(0, n - 1).items()))


for n in [int(x) for x in sys.argv[1:]] or [8]:
    t0 = time.time()
    V = [(i, i * i) for i in range(n)]
    sup, _ = bc.supports(V)
    tri = [s for p, s in sup if len(s) == 3]
    cp = core_poly(n, tri)
    quads = []
    for i in range(n):
        for j in range(i + 2, n):
            if (j - i) % n in (1, n - 1):
                continue
            quads.append(tuple(sorted({(i - 1) % n, i, (j - 1) % n, j})))
    half = hd.dissections(n, tri, quads)
    print("n", n, "pebble total", sum(cp.values()), "by cores", cp, "half-weight", half,
          "chambers", len(sup), "secs", round(time.time() - t0), flush=True)
