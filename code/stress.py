"""Stress tests for the extra-point classification: a non-symmetric hexagon whose three long diagonals
concur, heptagons and an octagon containing it, and the mirror image of the nonconcurrent hexagon."""
from fractions import Fraction as F
import pebble_enum as pe
import pebble_half as ph


def convex_ccw(V):
    n = len(V)
    Vf = [(F(x), F(y)) for x, y in V]
    return all(pe.cross(Vf[i], Vf[(i + 1) % n], Vf[(i + 2) % n]) > 0 for i in range(n))


# long diagonals AD, BE, CF all through the origin
hexc = [(3, 0), (1, 2), (-1, 3), (-3, 0), (-2, -4), (1, -3)]
cases = {
    "hexagon concurrent, non-symmetric": hexc,
    "heptagon = it + (3,-2)": hexc[:6] + [(3, -2)],
    "heptagon = it + (1/5,13/5)": hexc[:2] + [(F(1, 5), F(13, 5))] + hexc[2:],
    "octagon = it + both": hexc[:2] + [(F(1, 5), F(13, 5))] + hexc[2:] + [(3, -2)],
    "hexagon (i,i^2) mirrored": [(-i, i * i) for i in range(6)][::-1],
}
for name, V in cases.items():
    ok = convex_ccw(V)
    if not ok:
        print(name, "NOT convex ccw - skipped", flush=True)
        continue
    ns, emp, c = pe.analyse(V)
    hs, hc = ph.count_half(V)
    print(name, "| strata", ns, "| open-triangle covers by size", c, "| half-weight", hc, flush=True)
