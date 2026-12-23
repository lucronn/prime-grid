"""Independent scalar replay of the two frozen physical overlap panels."""

from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from math import comb, isqrt
from operator import attrgetter

import gmpy2
import numpy as np
from flint import fmpz, fmpz_poly


def primes(limit):
    viable = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if viable[p]:
            start = p*p
            viable[start::p] = bytes(1+(limit-start)//p)
    return [p for p in range(2, limit+1) if viable[p]]


def axes(values, exponent, band, inverse):
    """One bit for an upper-half residue. The second axis uses negative reciprocals."""
    encoded = []
    for seed in values:
        bits = 0
        for i, r in enumerate(band):
            value = pow(4*seed, exponent, r)
            if inverse:
                value = -pow(value, -1, r) % r
            bits |= (value > r//2) << i
        encoded.append((seed, bits))
    return encoded


def costs(band, exponent):
    lookup = [0]
    for r in band:
        k = (r-1)//(2*exponent)
        weight = round((Decimal(k)/(k-1)).ln()*(1 << 32))
        lookup.extend([value+weight for value in lookup])
    return lookup


@dataclass(frozen=True, slots=True)
class Cell:
    x: int
    y: int
    block: int
    score: int
    priority: float
    depth: int

    @property
    def core(self):
        return self.x*self.y


def make_panel(exponent, seeds, table):
    progression = [r for r in table if (r-1) % (2*exponent) == 0]
    early = [r for r in progression if (r-1)//(2*exponent) < 4]
    first = len(early)
    band = progression[first:first+16]
    deeper = progression[first+16:first+32]
    assert len(band) == len(deeper) == 16
    price = costs(band, exponent)
    priorities = iter(np.random.default_rng(20261221620+exponent).random(40960))
    cells = []
    strata = defaultdict(list)
    for block in range(40):
        group = seeds[64*block:64*(block+1)]
        rows = axes(group[::2], exponent, band, False)
        cols = axes(group[1::2], exponent, band, True)
        for x, left in rows:
            for y, right in cols:
                priority = next(priorities)
                base = 16*x*y
                if any(pow(base, exponent, r) == r-1 for r in early):
                    continue
                agreement = 65535 ^ left ^ right
                depth = 2
                for i, r in enumerate(band):
                    if pow(base, exponent, r) == r-1:
                        assert agreement & (1 << i)
                        depth = 0
                if depth and any(pow(base, exponent, r) == r-1 for r in deeper):
                    depth = 1
                cell = Cell(x, y, block, price[agreement], priority, depth)
                cells.append(cell)
                strata[block, (base**exponent+1).bit_length()].append(cell)
    assert next(priorities, None) is None
    assert len({cell.core for cell in cells}) == len(cells)
    selections = defaultdict(list)
    for key in sorted(strata):
        ordered = sorted(strata[key], key=attrgetter("priority"))
        for depth in (0, 1):
            eligible = [cell for cell in ordered if cell.depth >= depth]
            quota = len(eligible)//4
            direct = [cell for cell in eligible if cell.depth > depth]
            selections[depth, "rank"].extend(sorted(eligible, key=attrgetter("score"))[:quota])
            selections[depth, "uniform"].extend(eligible[:quota])
            selections[depth, "direct"].extend(direct[:quota])
    return tuple(cells), {key: tuple(group) for key, group in selections.items()}


def prove(cell, exponent):
    """FLINT composite decisions and Pocklington with F=(xy)^L for every positive."""
    n = (16*cell.core)**exponent+1
    if not fmpz(n).is_probable_prime():
        return False
    assert cell.core**(2*exponent) > n and cell.x != cell.y
    modulus = gmpy2.mpz(n)
    for base in (65537, 257, 17, 5):
        z = gmpy2.powmod(base, (n-1)//cell.core, modulus)
        u = gmpy2.powmod(z, cell.x, modulus)
        v = gmpy2.powmod(z, cell.y, modulus)
        assert gmpy2.powmod(u, cell.y, modulus) == 1
        if gmpy2.gcd((u-1)*(v-1), modulus) == 1:
            return True
    raise AssertionError("unresolved probable prime")


def digest(cells):
    return sha256(b"".join(cell.core.to_bytes(8, "little") for cell in cells)).hexdigest()


def check_sieve_mix(strata, depth, labels, selected):
    """Post-hoc control for how many picks pass the next exact sieve in each stratum."""
    ranked = set(selected)
    matched = direct = Fraction()
    retained = split_ties = 0
    for group in strata.values():
        quota = len(group)//4
        chosen = [cell for cell in group if cell in ranked]
        assert len(chosen) == quota
        if not quota:
            continue
        clear = sum(cell.depth > depth for cell in group)
        assert clear >= quota
        count = sum(cell.depth > depth for cell in chosen)
        # All proved primes pass both sieves. The failed group contributes zero hits.
        rate = Fraction(sum(cell.core in labels for cell in group), clear)
        matched += count*rate
        direct += quota*rate
        retained += count

        cutoff = max(cell.score for cell in chosen)
        tied = [cell for cell in group if cell.score == cutoff]
        if any(cell not in ranked for cell in tied):
            split_ties += 1
            assert len({cell.core in labels for cell in tied}) == 1
    print(depth, "retained / matched expectation / direct expectation / split ties",
          retained, float(matched), float(direct), split_ties)


def exact_tail(exponent, cells, depth, labels, selected):
    """The coefficient of z^h counts stratified draws with exactly h hits."""
    strata = defaultdict(list)
    for cell in cells:
        if cell.depth >= depth:
            height = ((16*cell.core)**exponent+1).bit_length()
            strata[cell.block, height].append(cell)
    check_sieve_mix(strata, depth, labels, selected)
    factors = []
    denominator = 1
    expected = Fraction()
    for group in strata.values():
        n, p = len(group), sum(cell.core in labels for cell in group)
        quota = n//4
        counts = [comb(p, i)*comb(n-p, quota-i) for i in range(min(p, quota)+1)]
        denominator *= comb(n, quota)
        expected += Fraction(quota*p, n)
        factors.append(fmpz_poly(counts))
    # Pair factors by rounds so the largest polynomials are formed only once.
    while len(factors) > 1:
        pairs = [factors[i]*factors[i+1] for i in range(0, len(factors)-1, 2)]
        if len(factors) % 2:
            pairs.append(factors[-1])
        factors = pairs
    hits = sum(cell.core in labels for cell in selected)
    coefficients = factors[0].coeffs()
    assert sum(coefficients) == denominator
    moment = sum(i*c for i, c in enumerate(coefficients))
    assert moment*expected.denominator == denominator*expected.numerator
    tail = int(sum(coefficients[hits:]))
    print(depth, "expected / enrichment / exact upper tail / below .025",
          float(expected), float(hits/expected), tail/denominator, tail*40 < denominator)


def verify(exponent, cells, selections):
    positives = [cell for cell in cells if prove(cell, exponent)]
    labels = {cell.core for cell in positives}
    assert all(cell.depth == 2 for cell in positives)
    print("L", exponent, "survivors", *[sum(cell.depth >= d for cell in cells) for d in range(3)])
    print("Proved primes", len(labels), digest(positives))
    for key, selected in selections.items():
        hits = [cell for cell in selected if cell.core in labels]
        blocks = {cell.block for cell in hits}
        print(*key, len(selected), len(hits), len(blocks), "missed", len(labels)-len(hits), digest(selected))
    for depth in (0, 1):
        exact_tail(exponent, cells, depth, labels, selections[depth, "rank"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable sieve and Pocklington checks")
    table = primes(140000)
    seeds = [p for p in table if p > 65536][:5120]
    assert len(seeds) == 5120
    panels = [(4, *make_panel(4, seeds[:2560], table)), (8, *make_panel(8, seeds[2560:], table))]
    for panel in panels:
        verify(*panel)
