"""Bound the combined contribution from known parts of Lucas factors of N-1 and N+1."""

from bisect import bisect_left
from fractions import Fraction
from itertools import accumulate

from flint import arb
from principal_pell_family import FIRST, LAST
from principal_window import prime_table

LIMITS = (1 << 10, 1 << 17, 180_000, 1 << 18)
ODD = prime_table(100)[1:]
SEPARATE = 4


def maximum(mask, single_two):
    """Compress the prime support, retaining each exponent and the side's 2-adic type."""
    allowed = [2] + [r for i, r in enumerate(ODD) if i >= SEPARATE or (mask >> i) & 1]
    best = {t: (Fraction(), 0) for t in LIMITS}

    def examine(m, i, values):
        prime = allowed[i]
        weights = [1]
        exponent = 0
        while m*prime <= LAST+1:
            m *= prime
            exponent += 1
            weights.append((prime-1)*prime**(exponent-1))
            if i == 0 and (exponent == 1) != single_two:
                continue
            divisors = sorted(u*v for u in values for v in weights)
            partial = list(accumulate(divisors, initial=0))
            assert partial[-1] == m and len(divisors) <= 1008
            for t in LIMITS:
                split = bisect_left(divisors, (m*t+FIRST-2)//(FIRST-1))
                score = Fraction(partial[split], m) + Fraction((len(divisors)-split)*t, FIRST-1)
                best[t] = max(best[t], (score, m))
            examine(m, i+1, divisors)

    examine(1, 0, [1])
    return best


def run():
    rate = (2+arb(3).sqrt()).log()/arb(2).log()
    assert arb("1.89") < rate < arb("1.9")
    masks = 1 << SEPARATE
    choices = [(maximum(i, True), maximum(masks-1-i, False)) for i in range(masks)]
    for t in LIMITS:
        score, a, b = max((x[t][0]+y[t][0], x[t][1], y[t][1]) for x, y in choices)
        cap = 189*t//100
        # Each side has at most 1008 blocks, each with less than one bit of rounding error.
        # Include the factor 3 and 12p of known order, even if they overlap other terms.
        numerator = 190*(FIRST+1)*score + 100*(2016+2+32)
        ratio = numerator/(189*FIRST-200)
        print("cap in bits, extremal compressed supports, score, certified ratio",
              cap, a, b, float(score), float(ratio))
        if t == 180_000:
            assert ratio < Fraction(1, 4)
        if t == 1 << 18:
            assert ratio < Fraction(1, 3)


if __name__ == "__main__":
    run()
