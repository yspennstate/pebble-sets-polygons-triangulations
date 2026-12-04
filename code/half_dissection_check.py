"""Second route to the half-weight counts: dissections of the dual n-gon into available triangles
(edge supports of size three) and decorated quadrilaterals {i-1, i, j-1, j}, one for each diagonal v_i v_j
of P (for n = 4 the same four dual vertices carry two decorations). Compared with the direct counts of
pebble_half.py."""
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
import bijection_check as bc
import pebble_half as ph


def dissections(n, tri, quads):
    tri = set(tri)
    q = Counter(quads)

    @lru_cache(None)
    def T(a, d):
        if d - a < 2:
            return 1
        s = 0
        for b in range(a + 1, d):
            if (a, b, d) in tri:
                s += T(a, b) * T(b, d)
        for (w, x, y, z), mult in q.items():
            if w == a and z == d:
                s += mult * T(a, x) * T(x, y) * T(y, d)
        return s
    return T(0, n - 1)


if __name__ == "__main__":
    for name, V in bc.__dict__.get("CASES", {}).items():
        pass
    cases = {"pentagon (i,i^2)": [(i, i * i) for i in range(5)],
             "hexagon (i,i^2)": [(i, i * i) for i in range(6)],
             "hexagon concurrent": [(2, 0), (1, 2), (-1, 2), (-2, 0), (-1, -2), (1, -2)],
             "heptagon (i,i^2)": [(i, i * i) for i in range(7)],
             "heptagon concurrent+(3,-2)": [(3, 0), (1, 2), (-1, 3), (-3, 0), (-2, -4), (1, -3), (3, -2)],
             "heptagon concurrent+(1/5,13/5)": [(3, 0), (1, 2), (F(1, 5), F(13, 5)), (-1, 3), (-3, 0), (-2, -4), (1, -3)],
             "octagon concurrent+2": [(3, 0), (1, 2), (F(1, 5), F(13, 5)), (-1, 3), (-3, 0), (-2, -4), (1, -3), (3, -2)]}
    for name, V in cases.items():
        sup, n = bc.supports(V)
        tri = [s for p, s in sup if len(s) == 3]
        quads = []
        for i in range(n):
            for j in range(i + 2, n):
                if (j - i) % n in (1, n - 1):
                    continue
                quads.append(tuple(sorted({(i - 1) % n, i, (j - 1) % n, j})))
        d = dissections(n, tri, quads)
        _, hc = ph.count_half(V)
        print(name, "| dissections", d, "| direct half-weight count", sum(hc.values()), flush=True)
