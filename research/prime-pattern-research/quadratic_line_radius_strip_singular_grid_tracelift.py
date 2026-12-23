"""A scalar 2-isogeny series checked on the lifted parameters of tiny fields."""

from collections import Counter
from fractions import Fraction

from flint import arb, ctx, nmod_poly

from quadratic_line_radius_strip_singular_grid_alltheta import field_rows
from quadratic_line_radius_strip_singular_grid_blocktheta import POLYNOMIALS


BITS = 8
MOD = 1 << BITS


def reduce_fraction(value, modulus):
    return int(value.numerator*pow(value.denominator, -1, modulus) % modulus)


def coefficients(bits):
    modulus = 1 << bits
    # Beyond these cutoffs the valuations exceed the requested precision.
    log5 = sum(Fraction((-4)**(i-1), i) for i in range(1, bits+1))
    logs = [0]+[reduce_fraction(Fraction(3*(-24)**(i-1), i)/log5, modulus)
                for i in range(1, bits+1)]
    t = nmod_poly([0, 1], modulus)
    log_series = nmod_poly(logs, modulus)
    inverse = t
    for _ in range(bits//3):
        inverse = t*(1+24*inverse)**2-8*inverse**2
    assert inverse*(1+8*inverse) == t*(1+24*inverse)**2

    def fold(poly):
        exponent = log_series(poly)
        sums = Counter()
        for j, value in enumerate(exponent):
            if value:
                odd = j//(j & -j)
                sums[odd] += int(value)
        return {j: value % modulus for j, value in sums.items() if value % modulus}

    poly = t
    rows = []
    for h in range(bits-1):
        row = fold(poly)
        assert row[1] % 2 == 1
        assert all(value % (1 << (i.bit_length()+2)) == 0
                   for i, value in row.items() if i != 1)
        if rows:
            previous = rows[-1]
            delta = {i: (row.get(i, 0)-previous.get(i, 0)) % modulus
                     for i in row.keys() | previous.keys()}
            assert all(value % (1 << (h+2)) == 0 for value in delta.values())
            if h >= 2 and h+2 < bits:
                assert [i for i in delta if delta[i] >> (h+2) & 1] == [1+(1 << (h-1))]
        rows.append(row)
        if h+1 < bits-1:
            poly = inverse(poly**2)
    assert rows[-1] == rows[-2]
    actual = {i: (value & -value).bit_length()-1 for i, value in rows[-1].items()}
    expected = {i: i.bit_length()-1+3*(i.bit_count()-1) for i in range(1, 1 << (bits-3), 2)}
    assert actual == {i: v for i, v in expected.items() if v < bits}
    print("Bits, support, largest, three or more bits, coefficient at seven",
          bits, len(actual), max(actual), sum(i.bit_count() > 2 for i in actual), rows[-1].get(7))
    return rows[-1], rows[-3]


def index(poly):
    return sum((int(value) & 1) << i for i, value in enumerate(poly))


def lift_field(n):
    """Lift a polynomial representative to a root of unity, then sum its conjugates."""
    modulus = nmod_poly([(POLYNOMIALS[n] >> i) & 1 for i in range(n+1)], MOD)
    lifts, traces = {}, {}
    for a in range(1, 1 << n):
        if a in traces:
            continue
        unit = nmod_poly([(a >> i) & 1 for i in range(n)], MOD)
        for _ in range(n*((BITS-2)//n+1)):
            unit = unit**2 % modulus
        assert index(unit) == a
        conjugates = [unit]
        for _ in range(n-1):
            conjugates.append(conjugates[-1]**2 % modulus)
        assert conjugates[-1]**2 % modulus == unit
        total = sum(conjugates)
        assert total.degree() <= 0
        for item in conjugates:
            traces[index(item)] = int(total[0])
            lifts[index(item)] = item
    assert len(traces) == (1 << n)-1
    return modulus, lifts, traces


def check(n, full, prior):
    modulus, lifts, traces = lift_field(n)
    stats = Counter()
    # The independent elementary curve count is indexed by b with a=b^3.
    for b, x in enumerate(field_rows(n, Counter()), 1):
        a = lifts[b]**3 % modulus
        square = a**2 % modulus
        terms = {}
        power = a
        for i in range(1, max(full.keys() | prior.keys())+1, 2):
            terms[i] = traces[index(power)]
            power = power*square % modulus

        def evaluate(series):
            exponent = sum(coeff*terms[i] for i, coeff in series.items()) % MOD
            root = pow(5, exponent, 4*MOD)
            correct = (root*root-x*root+(1 << n)) % (4*MOD) == 0
            return exponent, correct

        exact, passed = evaluate(full)
        single, first = evaluate({1: full[1]})
        _, early = evaluate(prior)
        assert passed
        assert (exact-single) % 32 == 16*(terms[3] % 2)
        stats["parameters"] += 1
        stats["first nonlinear"] += terms[3] % 2
        stats["single errors"] += not first
        stats["early errors"] += not early
    print("Degree and independent checks", n, dict(stats))
    return stats


def price():
    # 1.380277569... solves r^4 = r^3+1. Verify a bracket by integer signs.
    ctx.prec = 96
    low, high = 1_380_277_569_097, 1_380_277_569_098
    scale = 10**12
    assert (low-scale)*low**3 < scale**4 < (high-scale)*high**3
    bits = 166_096_398
    print("Target support bounds in bits", (bits-4)*(arb(low)/scale).log()/arb(2).log(),
          bits*(arb(high)/scale).log()/arb(2).log())


if __name__ == "__main__":
    full, prior = coefficients(BITS)
    print("Folded values", sorted(full.items()))
    counts = sum((check(n, full, prior) for n in (3, 5, 7, 9, 11)), Counter())
    assert counts["single errors"] and counts["early errors"]
    print("Totals", dict(counts))
    for width in (10, 12, 15):
        coefficients(width)
    price()
