"""k-fold covers of a pentagon at the minimum total k(n-2): count nonnegative chamber occupancies with
exactly k marks in every open vertex triangle. Chambers are the strata off every diagonal (marks on a
diagonal are impossible at the minimum total). Compares with sum_{c<=k/2} C(k-2c+4,4)."""
import itertools
from math import comb
from fractions import Fraction as F
import pebble_half as ph

V = [(i, i * i) for i in range(5)]
strata, W, tris = ph.strata_of(V)
# chambers: strata lying in no triangle side, i.e. weights never equal 1
ch = [s for s in range(len(strata)) if all(w != 1 for w in W[s])]
M = [[W[s][t] // 2 for t in range(len(tris))] for s in ch]
print("chambers", len(ch))


def count(k):
    m = len(tris)
    res0 = [k] * m
    order = list(range(len(ch)))
    total = 0

    def rec(i, res):
        nonlocal total
        if i == len(order):
            if all(r == 0 for r in res):
                total += 1
            return
        s = order[i]
        cap = min((res[t] for t in range(m) if M[s][t]), default=0)
        if not any(M[s]):
            cap = 0  # a chamber in no triangle would be free; none exist for a pentagon
        for x in range(cap + 1):
            r2 = [res[t] - x * M[s][t] for t in range(m)]
            rec(i + 1, r2)
    rec(0, res0)
    return total


for k in range(1, 8):
    formula = sum(comb(k - 2 * c + 4, 4) for c in range(k // 2 + 1))
    print("k", k, "count", count(k), "formula", formula)
