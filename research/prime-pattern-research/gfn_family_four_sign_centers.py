"""Do twelve neighboring screen outcomes predict actual prime centers?"""

from fractions import Fraction
from math import gcd, prod
from time import process_time

import numpy as np

import gfn_family_four_sign_octants as octants
from gfn_family_four_dual_norm import candidate
from gfn_family_four_sign_support import power
from gfn_family_four_sign_transfer import diagnostics


def line_counts(centers, m):
    screen = prod(q for q in octants.SCREEN if q % (8*m) == 1)
    table = np.zeros((24, 13, 2), dtype=np.int64)
    checks = 0
    for row, (block, s, a, b, sign, prime) in enumerate(centers):
        x, y = power(a, b, m)
        k = x*x-2*y*y
        score = 0
        for other in range(s-6, s+7):
            if other == s:
                continue
            scale = other**m
            t = 2*sign*scale*y
            value = (1+t)**2+(scale*scale*k-t)**2
            passed = gcd(value, screen) == 1
            if row % 97 == 0:
                direct, _, _ = candidate(other, a, b, m, sign)
                assert direct == value and passed == all(direct % q for q in octants.SCREEN)
                checks += 1
            score += passed
        table[block, score] += 1, int(prime)
    print("m, neighbor checks", m, checks)
    return table


def report(centers, m, seed):
    start = process_time()
    table = line_counts(centers, m)
    sizes, primes = table.sum(axis=0).T
    print("CPU seconds scoring with checks", round(process_time()-start, 4))
    print("By density 0-12, centers", *sizes)
    print("By density 0-12, primes", *primes)
    n, h = table.sum(axis=1).T
    assert np.all(n > 0)
    budget = int(n.sum())//2
    above = 0
    for cutoff in range(12, -1, -1):
        tied = int(sizes[cutoff])
        if above+tied >= budget:
            break
        above += tied
    share = Fraction(budget-above, tied)
    picked, positives = table[:, cutoff+1:].sum(axis=1).T
    tie, tie_hits = table[:, cutoff].T
    expected = Fraction(budget*int(h.sum()), int(n.sum()))
    hits = int(positives.sum())+share*int(tie_hits.sum())
    assert int(picked.sum())+share*int(tie.sum()) == budget
    print("Centers, primes, budget, cutoff, tie share", n.sum(), h.sum(), budget, cutoff, share)
    print("Expected hits dense, uniform, recall %, lift %",
          *(round(float(t), 6) for t in (hits, expected, 100*hits/int(h.sum()),
                                          100*(hits/expected-1))))
    diagnostics(n, h, picked, tie, positives+float(share)*tie_hits, float(share), seed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable certificate and neighbor checks")
    first, second = octants.main()
    report(first, 4, 2026122392)
    report(second, 8, 2026122393)
