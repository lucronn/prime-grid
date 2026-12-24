"""Price and check exact starting powers of the two signed screening lists."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import cache
from math import ceil
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import fmpz

import gfn_family_four_sign_closure as closure
import gfn_family_four_sign_generators as gen
import gfn_family_four_sign_margin as margin


R = 1 << 87
TOP = 356_472_542_425 << 47


@cache
def prefix(a, b):
    """Take exact squares in Z[sqrt(2)] while both coordinates fit."""
    assert 0 < a < R and 0 <= b < R and (a > 1 or b)
    level = 0
    while True:
        x, y = a*a+2*b*b, 2*a*b
        if max(x, y) >= R:
            assert 2 <= level <= 6
            return level, a, b
        a, b = x, y
        level += 1


class Prices(closure.LadderPrices):
    def __init__(self, conversion, rational_product):
        self.conversion = conversion
        self.rational_product = rational_product

    def split(self, p):
        level, _, _ = prefix(*gen.generator(p))
        return 36*(22-level)+2*self.conversion

    def rational(self, p):
        level, _, _ = prefix(p, 0)
        return 18*(22-level)+self.conversion+63

    def bill(self, left, right, tags):
        # Count the actual repeated squares separately from all products.
        common = set(left.bases) & set(right.bases)
        separate = set(right.bases)-common
        squares = 85
        for p in left.bases:
            squares += 2*(22-prefix(*gen.generator(p))[0])
        for p in separate:
            squares += 22-prefix(p, 0)[0]
        products = 83+len(common)+3*len(right.bases)+2*len(tags)+2*len(left.products)
        if self.conversion:
            products += 2*len(left.bases)+len(separate)
        if self.rational_product:
            products += len(right.products)
        return squares+products, 18*squares+21*products


def controls():
    # 2-adic valuation of q-1 is three. These cannot divide either norm.
    for target, step in [(2**73, 16), (2**79, 16), (TOP, -16)]:
        q = target+step//2+1
        while not fmpz(q).is_prime():
            q += step
        assert q % 16 == 9 and 2**73 < q < TOP and 2*q < R
        yield q


def check_starts(q, left, right):
    zeta = gen.census.primitive_root8(q)
    rho = (zeta-zeta**3) % q
    assert rho*rho % q == 2
    scale = R**2 % q
    radical = rho*scale % q
    negate = -pow(q, -1, R) % R

    def redc(t):
        assert 0 <= t < R*q
        full = t+(t*negate % R)*q
        assert full % R == 0 and full < 2*q*R
        return (full//R) % q

    for p in left.bases:
        x, y = gen.generator(p)
        level, a, b = prefix(x, y)
        u, v = redc(a*scale), redc(b*radical)
        for sign in (-1, 1):
            partial = (u+sign*v) % q
            expected = (x+sign*y*rho) % q
            assert partial == pow(expected, 1 << level, q)*R % q
            for _ in range(22-level):
                partial = redc(partial**2)
            assert partial == pow(expected, gen.M, q)*R % q
    for p in right.bases:
        level, a, b = prefix(p, 0)
        assert b == 0 and a == p**(1 << level)
        partial = redc(a*scale)
        stop = 21 if p == 2 else 22
        for _ in range(stop-level):
            partial = redc(partial**2)
        assert partial == pow(p, 1 << stop, q)*R % q
    print("Control prime, checked split and rational outputs", q, 2*len(left.bases), len(right.bases))


def allowances():
    years = Fraction(margin.prime_floor(), margin.YEAR*margin.SERVICE)*margin.RESERVE
    for yield_rate in (Fraction(1), Fraction(99, 100)):
        jobs = ceil(margin.SCALAR_JOBS*675/(683*yield_rate))
        room = margin.SCALAR_BILL-margin.REST*jobs/margin.SCALAR_JOBS
        cap = 3*(ceil(room/(3*years))-1)
        assert cap*years < room <= (cap+3)*years
        print("Yield, jobs, spending room, greatest strictly competitive bill",
              float(yield_rate), jobs, float(room), cap)
    return years


def main(path):
    years = allowances()
    data = gen.inventory(path)
    with TemporaryDirectory() as work:
        folder = Path(work)
        closure.build(folder)
        for prices in (Prices(21, 21), Prices(0, 0), Prices(21, 0)):
            print("Conversion and intermediate scale prices", prices.conversion, prices.rational_product)
            panel = closure.optimize(data, folder, prices=prices, probes=(296, 313, 323))
            calls, _, _, tags, left, right, _, _, _ = panel
            _, units = prices.bill(left, right, tags)
            prior = closure.LadderPrices().bill(left, right, tags)[1]
            squares = (21*calls-units)//3
            assert 18*squares+21*(calls-squares) == units
            print("Prior bill, new bill, saving, squares, products, conditional years",
                  prior, units, prior-units, squares, calls-squares, float(units*years))
            common = set(left.bases) & set(right.bases)
            print("Split prefix levels", sorted(Counter(prefix(*gen.generator(p))[0] for p in left.bases).items()))
            print("Unshared scale levels", sorted(Counter(prefix(p, 0)[0] for p in right.bases if p not in common).items()))
            if prices.rational_product:
                for q in controls():
                    check_starts(q, left, right)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--live", type=Path, help="Verified 38-bit array, recomputed by default")
    main(cli.parse_args().live)
