"""Exact checks of two variance bounds in the independent class-draw model."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from hashlib import sha256
from itertools import product
from math import expm1, fsum, log1p, prod
from operator import or_

from gfn_family_four_tail_classes import classes
from structure import progression_primes


def subset_sums(weights):
    totals = [0]
    for weight in weights:
        totals.extend([value + weight for value in totals])
    return totals


def check(gates, weights, all_sublists):
    """Compare complete enumeration with bounds from single-gate histograms."""
    full = (1 << len(weights)) - 1
    law = Counter(full & ~reduce(or_, draw) for draw in product(*gates))
    trials = prod(map(len, gates))
    odds = [F(1, len(gate) - 1) for gate in gates]
    floor = 1 / prod(1 + d for d in odds)
    alpha = (1 / floor - 1) / sum(odds)
    beta = (1 - prod(1 - d*d for d in odds)) / sum(d*d for d in odds)
    compatible = [sum(gate) for gate in gates]
    survival = []
    for i in range(len(weights)):
        survival.append(prod(1 / (1 + d) for d, mask in zip(odds, compatible)
                             if mask & (1 << i)))
    raw = subset_sums(weights)
    means = subset_sums([w * p for w, p in zip(weights, survival)])
    variance = F(0)
    for selected in range(1 if all_sublists else full, full + 1):
        first = sum(raw[mask & selected] * count for mask, count in law.items())
        second = sum(raw[mask & selected]**2 * count for mask, count in law.items())
        assert F(first, trials) == means[selected]
        variance = F(second, trials) - means[selected]**2
        h = loss = raw_h = raw_loss = F(0)
        coarse = chord = signed = F(0)
        raw_projection = joint = moments = F(0)
        for gate, d in zip(gates, odds):
            k = len(gate)
            masses = [means[c & selected] for c in gate]
            counts = [raw[c & selected] for c in gate]
            squares = sum(m*m for m in masses)
            h += d * squares
            loss += d*d * (sum(masses)**2 - squares)
            count_squares = sum(a*a for a in counts)
            raw_h += d * count_squares / (1+d)**2
            raw_loss += d*d * (sum(counts)**2 - count_squares) * floor**2
            mu = F(sum(counts), k)
            one_gate = F(count_squares, k) - mu**2
            delta = 1 - floor * (1+d)
            t = mu / (1+delta)
            coarse += one_gate + delta * t * mu
            chord += one_gate + (mu-t)**2 + delta * sum(
                a * max(0, 2*t-a) for a in counts) / k
            expected = [m * (1+d) for m in masses]
            signed += sum(a * e for a, e in zip(counts, expected)) / k
            signed -= (sum(expected) / k)**2
            b = delta / 2
            raw_projection += sum(((1-b)*abs(a-mu) + b*a)**2 for a in counts) / k
            moments += one_gate + 2*delta*mu**2 / (3+delta)
            options = [(1-delta)*mu, (3-delta)*mu / (3+delta)]
            joint += one_gate + min((mu-t)**2 + delta/(2*k) * sum(
                a * max(0, 4*t-(3-delta)*a) for a in counts) for t in options)
        diagonal_gap = F(0)
        for i, (weight, p) in enumerate(zip(weights, survival)):
            if selected & (1 << i):
                active = sum(d for d, mask in zip(odds, compatible) if mask & (1 << i))
                diagonal_gap += weight**2 * (alpha * p*p * active - p*(1-p))
        upper = alpha*h - beta*loss
        assert 0 <= h-loss <= variance <= upper-diagonal_gap <= upper
        assert upper <= alpha*raw_h - beta*raw_loss
        assert variance <= signed <= chord <= coarse
        refined = (h-loss+signed) / 2
        assert variance <= refined <= (raw_projection+chord) / 2
        assert refined <= joint <= moments <= coarse
    print("weights", weights, "draws", trials, "full-list variance", variance,
          "projection", h-loss, "pair upper", upper-diagonal_gap,
          "refined upper", refined, "raw joint upper", joint)
    return variance


def bands():
    primes = [q for q in progression_primes(1 << 24, (1 << 40)-1) if q > 1 << 32]
    hashes = {36: "eae162b1403153a030bafc088a32865aaf880af1f7875ad4a460735ece7ac2e1",
              40: "1f86e1c096d566171c868cf1f2ad6e4c365183fd71b2e26a7b7100ca4ef05ac3"}
    previous = 0
    for bits, expected in hashes.items():
        prefix = [q for q in primes if q < 1 << bits]
        assert sha256(b"".join(q.to_bytes(8, "little") for q in prefix)).hexdigest() == expected
        odds = [1 / ((q >> 24)-1) for q in prefix[previous:]]
        log_inv = fsum(log1p(d) for d in odds)
        alpha = expm1(log_inv) / fsum(odds)
        beta = -expm1(fsum(log1p(-d*d) for d in odds)) / fsum(d*d for d in odds)
        print("through", bits, "gates in band", len(odds), "alpha", alpha,
              "beta", beta, "maximum all-gate loss", -expm1(-log_inv))
        previous = len(prefix)


if __name__ == "__main__":
    for n, primes, last in [(2, (97, 113, 193), 23), (4, (97, 193, 257), 98)]:
        inputs = [1, 5, 7, 11, 13, 17, 19, last]
        gates = [classes(n, q, inputs) for q in primes]
        print("N", n)
        check(gates, [1]*8, True)
        check(gates, list(range(1, 9)), False)
    partition = [3, 12]
    assert check([partition, partition], [1]*4, False) == 1
    assert check([partition, [5, 10]], [1]*4, False) == 0
    bands()
