"""Transpose the cyclic subset expansion and evaluate a full prize-size slice."""

from functools import lru_cache
from math import isqrt
from time import process_time

from flint import ctx, nmod_poly as Poly

from proth_diffusion_fareypool import FIRST, SIZE, U

X = Poly([0, 1], 2)
ONE = Poly([1], 2)


@lru_cache(None)
def cyclotomic(d):
    assert d % 2
    value = ONE+X**d
    for e in range(1, d, 2):
        if d % e == 0:
            value, rem = divmod(value, cyclotomic(e))
            assert not rem
    return value


def multiply(factors):
    while len(factors) > 1:
        paired = [a*b for a, b in zip(factors[::2], factors[1::2])]
        if len(factors) % 2:
            paired.append(factors[-1])
        factors = paired
    return factors[0] if factors else ONE


def multiplicities(r):
    factors = {}
    for j in [*range(2, r+1), r, r+3]:
        power = j & -j
        odd = j//power
        for d in range(1, odd+1, 2):
            if odd % d == 0:
                factors[d] = factors.get(d, 0) + power
    return factors


def decimate(r, offset):
    """Cancel repeated poles as low bits are fixed by the common binary shift."""
    powers = multiplicities(r)
    numerator = ONE
    steps = 0
    while max(powers.values()) > 1:
        extra = multiply([cyclotomic(d) for d, e in powers.items() if e % 2])
        product = numerator*extra
        numerator = Poly(product.coeffs()[(offset >> steps) & 1::2], 2)
        powers = {d: (e+1)//2 for d, e in powers.items()}
        steps += 1
    denominator = multiply([cyclotomic(d) for d in powers])
    assert numerator.degree() < denominator.degree()
    return steps, numerator, denominator, powers.keys()


def periodic_rows(numerator, denominator, orders):
    """Split a proper fraction with simple poles into periodic binary sequences."""
    derivative = denominator.derivative()
    for d in orders:
        factor = cyclotomic(d)
        g, inverse, _ = (derivative % factor).xgcd(factor)
        assert g.is_one()
        residue = ((numerator % factor)*(factor.derivative() % factor)*inverse) % factor
        row = residue*((ONE+X**d)//factor)
        assert row.degree() < d
        yield d, [int(row[i]) for i in range(d)]


def finite_parts(n, m):
    """Terms left after the complete Euler products and Lambert sum collapse."""
    if m == 0:
        return 0
    d = (n-5)//4-m
    assert d >= 0
    t = m*n-1
    cutoff = isqrt(t)
    squares = (cutoff-cutoff//3, cutoff, cutoff//3)[m % 3]
    top = t+3*d+3
    return (int(top % 3 != 2) ^ ((d+1) * (t % 3 != 2)) ^
            squares ^ int(t % 6 < 2)) & 1


def periodic_part(m, u, first=FIRST, probe=None):
    """Generate the sum as tables indexed by candidate label modulo small odd d."""
    tables = {}
    width = total = max_degree = 0
    for r in range(1, 4*m):
        constant = (r+1)*(m-1)-r*(r+1)//2
        steps, num, den, orders = decimate(r, constant)
        exponent = 2*u-1-steps
        assert exponent >= 0 and (4*m-r)*29*first**2*(1 << min(2*u-1, 64))+constant >= 0
        max_degree = max(max_degree, den.degree())
        width = max(width, steps)
        check = 0
        for d, row in periodic_rows(num, den, orders):
            offset = (constant >> steps) % d
            scale = (4*m-r)*29*pow(2, exponent, d) % d
            values = tables.setdefault(d, bytearray(d))
            for i in range(d):
                index = (offset+scale*(first+6*i)**2) % d
                values[i] ^= row[index]
            if probe is not None:
                check ^= row[(offset+scale*(first+12)**2) % d]
            total += 1
        if probe is not None:
            probe.append(check)
    return tables, (total, width, max_degree)


def interval(tables, start, stop):
    """XOR a whole range by counting complete table periods and two tails."""
    answer = 0
    for d, row in tables.items():
        for end in (start, stop):
            q, r = divmod(end, d)
            answer ^= ((q % 2)*sum(row)+sum(row[:r])) & 1
    return answer


def direct(n, m):
    """Literal product expansion of the diagonal at small n."""
    length = (n-5)//4-m
    limit = m*n+3*length+2
    mask = (1 << (limit+1))-1
    series = 1
    value = 0
    for b in range(limit, -1, -1):
        if b <= length:
            for a in range(length-b+1):
                for r in (1, 2):
                    value ^= (series >> (m*n+3*a+r)) & 1
        if b:
            series ^= (series << b) & mask
    return value


def fraction_bit(n, m):
    """Independent calculation of rational coefficients by binary geometric products."""
    d = (n-5)//4-m
    result = finite_parts(n, m)
    for r in range(1, 4*m):
        t = m*n-1-r*(d+2)-r*(r+1)//2
        if t < 0:
            break
        mask = (1 << (t+1))-1
        bits = 1
        for j in [*range(2, r+1), r, r+3]:
            step = j
            while step <= t:
                bits ^= (bits << step) & mask
                step *= 2
        result ^= (bits >> t) & 1
    return result


def controls():
    count = 0
    for n in range(17, 114, 24):
        result = 0
        for m in range((n-5)//4+1):
            value = fraction_bit(n, m)
            assert value == direct(n, m)
            result ^= value
            count += 1
        assert result == int(n in (17, 41, 89, 113))
    print("Direct diagonals checked", count)


def main():
    ctx.threads = 1
    start = process_time()
    controls()
    built = process_time()
    tables, stats = periodic_part(58, U)
    ready = process_time()
    print("Tables, aggregate entries, nonzero rows", len(tables), sum(map(len, tables.values())),
          sum(any(row) for row in tables.values()))
    print("Individual fractions, decimations, max degree", stats)
    print("Whole interval and eighths", interval(tables, 0, SIZE),
          [interval(tables, i*SIZE//8, (i+1)*SIZE//8) for i in range(8)])
    print("First 64", "".join(str(interval(tables, i, i+1)) for i in range(64)))
    print("Setup, table build, total CPU", built-start, ready-built, process_time()-start)


if __name__ == "__main__":
    main()
