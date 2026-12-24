"""Check a joint screen-survival bound for grid offsets and dyadic zero flags."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, prod

from gfn_family_four_dyadic_cap import CUTOFF, PROGRESSION, QUOTA, check_constants, finite_bound
from prime_thirteen_four_images import QUOTAS, tail, variance


def root_ceiling(square):
    """Round up in units of 10^-24, with integer checks on both sides."""
    scale = 10**24
    value = square * scale**2
    top = isqrt((value.numerator-1)//value.denominator)+1
    assert (top-1)**2 < value <= top**2
    return Fraction(top, scale)


def full_grid():
    check_constants()
    radius = 1 << 29
    sites = 2 * radius
    first = 1 << 60
    assert 536_838_145-1 <= radius and CUTOFF // PROGRESSION >= first
    assert QUOTAS == (Fraction(QUOTA, 4_093_353), Fraction(1, 20))
    assert sites < first - 1
    cap = finite_bound()
    for law, d in (("fixed", 1), ("units", 2)):
        coarse = Fraction(sites, 2*d*(d*(first-1)-sites)**2)
        wheel = tail(first, d, sites)
        assert 0 < wheel < coarse < 1
        p = cap/d
        assert 0 < p < Fraction(889, d*10**9)
        for label, bound in (("all t", coarse), ("wheel", wheel)):
            for f in QUOTAS:
                grid = root_ceiling(bound/(1-bound)) / (2*f)
                joint = p/(1-p) + grid
                assert grid < Fraction(202, 10**15)
                assert joint < Fraction(889, d*10**9)
                print(law, label, f, "grid and joint ppm rounded",
                      f"{float(grid*10**6):.12f}", f"{float(joint*10**6):.12f}")


def observed(q, fixed):
    """Count residues at N=2. In the fixed-sign case keep the center's sign."""
    values = [(pow(4*z**4, 2, q)+1) % q for z in range(1, q)]
    signs = [pow(z, (q-1)//2, q) for z in range(1, q)]
    center_sign, = {s for v, s in zip(values, signs, strict=True) if v == 0}
    zeros = (3**8+1) % q == 0
    assert zeros == (q == 193)
    odd = q-1
    while odd % 2 == 0:
        odd //= 2
    assert (pow(3, (q-1)//odd, q) == 1) == zeros
    counts = Counter()
    for v, sign in zip(values, signs, strict=True):
        if fixed and sign != center_sign:
            continue
        flags = (v == 2, v == 0 and zeros)
        counts[flags, v != 0] += 1
    size = (q-1)//(16 if fixed else 8)
    assert counts.total() == 8*size
    assert sum(n for (_, passed), n in counts.items() if not passed) == 8
    assert sum(n for ((hit, _), _), n in counts.items() if hit) == 8
    return counts, size


def exhaust(fixed):
    """Group CRT tuples by their observed flags before enumerating all subsets."""
    left, n_left = observed(97, fixed)
    exceptional, n_exceptional = observed(193, fixed)
    right, n_right = observed(353, fixed)
    cells = Counter()
    survivors = Counter()
    for parts in product(left.items(), exceptional.items(), right.items()):
        flags = tuple(key[0] for key, count in parts)
        multiplicity = prod(count for key, count in parts)
        cells[flags] += multiplicity
        if all(key[1] for key, count in parts):
            survivors[flags] += multiplicity
    assert len(cells) == 12
    passed = survivors.total()
    total = cells.total()
    clean = sum(n for flags, n in cells.items() if not flags[1][1])
    p = Fraction(1, n_exceptional)
    assert clean == total * (1-p)
    actual = sum(Fraction(n, clean)*(Fraction(survivors[k]*clean, n*passed)-1)**2
                 for k, n in cells.items() if not k[1][1])
    expected = (1+variance(n_left, 1))*(1+variance(n_right, 1))-1
    assert actual == expected
    policies = (1 << len(cells))-1
    for mask in range(1, policies+1):
        included = [k for i, k in enumerate(cells) if mask >> i & 1]
        f = Fraction(sum(cells[k] for k in included), total)
        given_pass = Fraction(sum(survivors[k] for k in included), passed)
        given_clean = Fraction(sum(cells[k] for k in included if not k[1][1]), clean)
        assert given_clean <= f/(1-p)
        assert 4*(given_pass-given_clean)**2 <= actual
    print("Fixed sign, cells, policies, conditional variance", fixed, len(cells), policies, actual)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable enumeration and bound checks")
    for fixed_sign in (False, True):
        exhaust(fixed_sign)
    full_grid()
