"""Check the triangulation bijection by counting: the number of pebble sets (exact covers, from
pebble_enum) must equal the number of triangulations of the dual n-gon (vertices = edges e_i = v_i v_{i+1})
using only triangles that are the edge support of a chamber with support size three. Also checks that
distinct support-three chambers have distinct supports, and counts the half-weight dissections."""
import itertools
from fractions import Fraction as F
from functools import lru_cache
import pebble_enum as pe
import pebble_half as ph


def supports(V):
    Vf = [(F(x), F(y)) for x, y in V]
    n = len(Vf)
    strata, W, tris = ph.strata_of(V)
    diags = [(i, j) for i, j in itertools.combinations(range(n), 2) if (j - i) % n not in (1, n - 1)]
    chambers = [p for p in strata if all(pe.cross(Vf[i], Vf[j], p) != 0 for i, j in diags)]
    out = []
    for p in chambers:
        es = set()
        for i in range(n):
            # ray from v_i through p exits through the edge e_j whose endpoints lie on opposite sides of the ray
            for j in range(n):
                a, b = Vf[j], Vf[(j + 1) % n]
                if i in (j, (j + 1) % n):
                    continue
                sa, sb = pe.sgn(pe.cross(Vf[i], p, a)), pe.sgn(pe.cross(Vf[i], p, b))
                if sa * sb < 0 or (sa == 0) != (sb == 0):
                    # edge straddles the line; keep the one on the far side of p
                    # the line v_i -> p meets edge j beyond p (parameter t > 1)
                    d = (p[0] - Vf[i][0], p[1] - Vf[i][1])
                    den = d[0] * (b[1] - a[1]) - d[1] * (b[0] - a[0])
                    if den == 0:
                        continue
                    t = ((a[0] - Vf[i][0]) * (b[1] - a[1]) - (a[1] - Vf[i][1]) * (b[0] - a[0])) / den
                    if t > 1:
                        es.add(j)
        out.append((p, tuple(sorted(es))))
    return out, n


def count_triangulations(n, allowed):
    allowed = set(allowed)

    @lru_cache(None)
    def T(a, b):
        if b - a < 2:
            return 1
        return sum(T(a, c) * T(c, b) for c in range(a + 1, b) if (a, c, b) in allowed)
    return T(0, n - 1)


if __name__ == "__main__":
    cases = {"pentagon (i,i^2)": [(i, i * i) for i in range(5)],
             "hexagon (i,i^2)": [(i, i * i) for i in range(6)],
             "hexagon concurrent": [(2, 0), (1, 2), (-1, 2), (-2, 0), (-1, -2), (1, -2)],
             "heptagon (i,i^2)": [(i, i * i) for i in range(7)],
             "heptagon concurrent+(3,-2)": [(3, 0), (1, 2), (-1, 3), (-3, 0), (-2, -4), (1, -3), (3, -2)],
             "octagon concurrent+2": [(3, 0), (1, 2), (F(1, 5), F(13, 5)), (-1, 3), (-3, 0), (-2, -4), (1, -3), (3, -2)]}
    for name, V in cases.items():
        sup, n = supports(V)
        three = [s for p, s in sup if len(s) == 3]
        sizes = sorted(set(len(s) for p, s in sup))
        distinct = len(three) == len(set(three))
        ntri = count_triangulations(n, three)
        _, _, c = pe.analyse(V)
        print(name, "| chambers", len(sup), "support sizes", sizes, "| support-3 chambers", len(three),
              "distinct", distinct, "| triangulations", ntri, "| pebble sets", c.get(n - 2), flush=True)
