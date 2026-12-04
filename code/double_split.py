"""Minimum-size double covers (two marks in every open vertex triangle, 2(n-2) marks in all) of a
hexagon and a heptagon: enumerate all chamber occupancy vectors, and test whether each is the sum of
two ordinary pebble sets. Reports how many are not."""
import itertools
from fractions import Fraction as F
import pebble_half as ph


def run(V):
    strata, W, tris = ph.strata_of(V)
    ch = [s for s in range(len(strata)) if all(w != 1 for w in W[s])]
    M = [tuple(W[s][t] // 2 for t in range(len(tris))) for s in ch]
    m = len(tris)
    sols = []

    def rec(i, res, vec):
        if i == len(ch):
            if all(r == 0 for r in res):
                sols.append(tuple(vec))
            return
        cap = min((res[t] for t in range(m) if M[i][t]), default=0)
        for x in range(cap + 1):
            rec(i + 1, [res[t] - x * M[i][t] for t in range(m)], vec + [x])
    covers = {}
    for k in (1, 2):
        sols = []
        rec(0, [k] * m, [])
        covers[k] = list(sols)
    peb = covers[1]
    pebset = set(peb)
    bad = []
    for v in covers[2]:
        ok = False
        for p in peb:
            rest = tuple(a - b for a, b in zip(v, p))
            if min(rest) >= 0 and rest in pebset:
                ok = True
                break
        if not ok:
            bad.append(v)
    return len(ch), len(peb), len(covers[2]), len(bad), bad[:2]


if __name__ == "__main__":
    for name, V in {"hexagon (i,i^2)": [(i, i * i) for i in range(6)],
                    "hexagon concurrent": [(2, 0), (1, 2), (-1, 2), (-2, 0), (-1, -2), (1, -2)],
                    "pentagon (i,i^2)": [(i, i * i) for i in range(5)],
                    "heptagon (i,i^2)": [(i, i * i) for i in range(7)]}.items():
        nc, npb, n2, nbad, ex = run(V)
        print(name, "chambers", nc, "pebble sets", npb, "double covers", n2, "not a sum of two pebble sets", nbad, flush=True)
