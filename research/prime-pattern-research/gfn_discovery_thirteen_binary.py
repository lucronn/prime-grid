"""Four-point weighted return, integer ranges and connected reduced carry tests."""

from collections import Counter
from functools import cache
from math import gcd, prod
from random import Random

from gfn_discovery_odd_fifteen import mul, power
from gfn_discovery_odd_twist import root
from gfn_discovery_smooth_split_price import centered, difference, divide, solve
from gfn_discovery_smooth_square import direct, generator
from gfn_discovery_thirteen_grid import LOWER, UPPER
from gfn_discovery_thirteen_guard import FIELDS, K, PRIMES, R


WORD = 1 << 32
SHIFT = 1 << 30
BANK = FIELDS[:13]
FIRST, SECOND = BANK[:7], BANK[7:]
S, T = prod(FIRST), prod(SECOND)


def shift(x, q):
    assert abs(x) < 1 << 31
    index = ((x >> 29)+1) >> 1
    value = centered(x-(index*q % WORD), WORD)
    assert value == x-((x+SHIFT//2)//SHIFT)*q
    return value


def weighted(x, factor, q):
    """Signed nearest multiplication, computed exactly to audit both word halves."""
    c = centered(factor, q)
    reciprocal = (WORD*c+q//2)//q
    assert abs(x) < 1 << 31 and abs(reciprocal) < 1 << 31
    rounded = (x*reciprocal+WORD//2)//WORD
    result = centered((x*c % WORD)-(q*rounded % WORD), WORD)
    assert abs(result) < 1 << 31 and result == x*c-q*rounded
    return result


def fold_cap(limit, q):
    endpoints = {-limit, limit}
    for j in range(-3, 4):
        jump = j*SHIFT-SHIFT//2
        endpoints.update(x for x in (jump-1, jump) if abs(x) <= limit)
    return max(abs(shift(x, q)) for x in endpoints)


def cap(x, q):
    assert x < 1 << 31
    return (WORD+x)*q//(2*WORD)


def ranges():
    maxima = [0]*4
    for p in BANK:
        first = p-1+cap(p-1, p)
        folded = fold_cap(first, p)
        final = folded+cap(first, p)
        # Center the final forward sums once before the odd layer.
        assert final < 1 << 31 and 2*final < 3*p
        a, d = fold_cap(p-1, p), cap(p-1, p)
        inv = p-1+max(a, d)
        out = cap(inv, p)
        assert 4*out <= 3*p
        maxima = [max(x, y) for x, y in zip(maxima, (first, final, inv, out))]
    print("Range maxima forward pair, terminal, inverse pair and exit", maxima)


@cache
def roots(p):
    eta = root(8, p)
    unit = eta*eta % p
    return eta, unit, eta*unit % p


def forward(row, p):
    x, y, z, w = row
    eta, unit, eta3 = roots(p)
    z = weighted(z, unit, p)
    w = weighted(w, unit, p)
    a, b = shift(x+z, p), shift(x-z, p)
    c = weighted(y+w, eta, p)
    d = weighted(y-w, eta3, p)
    return tuple(centered(v, p) for v in (a+c, a-c, b+d, b-d))


def inverse(row, scale, p):
    u, v, w, z = row
    eta, unit, eta3 = roots(p)
    a, b, c = shift(u+v, p), u-v, w+z
    d = weighted(w-z, -unit, p)
    result = (weighted(a+c, scale, p), weighted(b+d, scale*pow(eta, -1, p), p),
              weighted(a-c, -unit*scale, p), weighted(b-d, scale*pow(eta3, -1, p), p))
    assert all(4*abs(x) <= 3*p for x in result)
    return result


def samples(rng):
    rows = []
    while len(rows) < 31:
        a, b, c = rng.randrange(1, 398), rng.randrange(1, 272), rng.randrange(1, 225)
        odd = 3**a*5**b*7**c
        e = ((LOWER-1)//odd).bit_length()
        if e > 0 and e != a and b != c and gcd(e, a, b, c) == 1:
            assert LOWER <= odd << e < UPPER
            rows.append((odd << e, (e, a, b, c)))
    rows.sort()
    return rows[0], rows[len(rows)//2], rows[-1]


def scale_at(i, powers, gap, r, p):
    error = prod(pow(q, (-(e << gap)*i) % r, p) for q, e in zip(PRIMES, powers))
    return pow(error, pow(r, -1, p-1), p)


def physical(powers, rng, totals):
    positions = [0, 1, R-1, R//2]+[rng.randrange(R) for _ in range(16)]
    for p in BANK:
        eta, _, eta3 = roots(p)
        frequencies = (eta, -eta, eta3, -eta3)
        for i in positions:
            target = i+int(p in FIRST)
            weights = [scale_at(target+j*R, powers, K-2, R, p) for j in range(4)]
            assert len(set(weights)) == 1
            scale = pow(4*R*weights[0], -1, p)
            for values in ((p-1, 1-p, p-1, p-1), tuple(rng.randrange(1-p, p) for _ in range(4))):
                transformed = forward(values, p)
                assert [x % p for x in transformed] == [
                    sum(x*pow(y, j, p) for j, x in enumerate(values)) % p for y in frequencies]
                result = inverse(transformed, scale, p)
                assert [x % p for x in result] == [4*scale*x % p for x in values]
                assert inverse(transformed, -scale, p) != result
                totals["quartets"] += 1


@cache
def odd_matrix(r, p):
    z = generator(r, p)
    powers = [power(z, i, p) for i in range(r)]
    rows = []
    for k in range((r+1)//2):
        rows.append(tuple(zip(*(powers[(i*k) % r] for i in range(r)))))
    return rows


def spectral(row, y, p, t):
    r = len(row)
    output = [0]*r
    for k, (real, imag) in enumerate(odd_matrix(r, p)):
        u = sum(x*z for x, z in zip(row, real)) % p
        v = sum(x*z for x, z in zip(row, imag)) % p
        a, b = mul((u, v), (u, v), p)
        if p in FIRST:
            a, b = divide((a, b), t, (real[1]*y % p, imag[1]*y % p), p)
        # The inverse pairs a frequency with its conjugate.
        for i, (x, z) in enumerate(zip(real, imag)):
            output[i] += (2 if k else 1)*(a*x+3*b*z)
    return [centered(x, p) for x in output]


def transform(digits, square, weights, radices, powers, gap, r, p, totals):
    t = pow(weights[r], pow(r, -1, p-1), p)
    scales = [scale_at(j, powers, gap, r, p) for j in range(r)]
    columns = [[0]*4 for _ in range(r)]
    for i, x in enumerate(digits):
        assert weights[i] % p == scales[i % r]*pow(t, i, p) % p
        columns[i % r][i % 4] = centered((-1)**(i//4)*scales[i % r]*x, p)
    eta, _, eta3 = roots(p)
    rows = zip(*(forward(col, p) for col in columns))
    images = [spectral(row, y, p, t) for row, y in zip(rows, (eta, -eta, eta3, -eta3), strict=True)]
    if p in FIRST:
        reference = solve(square, weights, radices, p)
        factor = pow(S//p, -1, p)
    else:
        reference = square
        factor = WORD*pow(S*(T//p), -1, p) % p
    reply = [0]*len(digits)
    for j, row in enumerate(zip(*images)):
        weight = scales[(j+int(p in FIRST)) % r]
        scale = factor*pow(4*r*weight, -1, p) % p
        for k, v in enumerate(inverse(row, scale, p)):
            i = j+r*((k-j)*pow(r, -1, 4) % 4)
            reply[i] = (-1)**(i//4)*v
    assert all((x-factor*z) % p == 0 for x, z in zip(reply, reference))
    assert any((x-2*factor*z) % p for x, z in zip(reply, reference))
    totals["field words"] += len(reply)
    totals["wrong denominators"] += 1
    return reply, scales


def mont(x, p):
    assert abs(x) < 1 << 63
    low = centered(x*pow(p, -1, WORD), WORD)
    return (x-low*p)//WORD


def fixture(base, powers, gap, r, rng):
    m = 4*r
    weights = [prod(q**(-(-(e << gap)*i//r)) for q, e in zip(PRIMES, powers)) for i in range(m+1)]
    assert weights[-1] == base**(4 << gap)
    modulus = weights[-1]+1
    radices = [v//u for u, v in zip(weights, weights[1:])]
    errors = [tuple((-(e << gap)*i) % r for e in powers) for i in range(m)]
    factors = [[prod(q for q, x, y in zip(PRIMES, a, b) if x+y >= r) for b in errors]
               for a in errors]
    digits = [rng.randint(-(v//2), v//2) for v in radices]
    square, parity = direct(digits, factors)
    return modulus, weights, radices, digits, square, parity


def connected(base, powers, gap, r, rng, totals, *, evaluate=transform):
    m = 4*r
    modulus, weights, radices, digits, square, parity = fixture(base, powers, gap, r, rng)
    assert max(map(abs, square))*100 < 99*S*T

    def value(row):
        return sum(x*w for x, w in zip(row, weights)) % modulus

    assert value(square) == value(digits)**2 % modulus
    data = {p: evaluate(digits, square, weights, radices, powers, gap, r, p, totals) for p in BANK}
    lift = [sum(data[p][0][i]*(S//p) for p in FIRST) for i in range(m)]
    numerators = [x-y for x, y in zip(square, difference(lift, radices))]
    assert all(x % S == 0 for x in numerators)
    divided = [x//S for x in numerators]
    partial = [0]*m
    residues = {}
    for p in SECOND:
        scale = WORD**2*pow(S*(T//p), -1, p)
        factors = [centered(scale*(S//q), p) for q in FIRST]
        projected = [mont(sum(data[q][0][i]*w for q, w in zip(FIRST, factors)), p) for i in range(m)]
        result = []
        for i, radix in enumerate(radices):
            previous = projected[i-1] if i else -projected[-1]
            v = mont(data[p][0][i]+projected[i]*centered(-radix, p)+previous, p)
            assert (v*(T//p)-divided[i]) % p == 0
            assert 4*abs(v) <= 3*p
            result.append(v)
            partial[i] += v*(T//p)
        residues[p] = result
    offsets = []
    for i, y in enumerate(partial):
        bit = (parity[i]+radices[i]*lift[i]+lift[i-1]+y) % 2
        low = (-S*y-radices[i]*lift[i])//(S*T)
        offset = low+(bit-low) % 2
        assert y+offset*T == divided[i]
        offsets.append(offset)
    for scalar in (1, 11, 31, 61):
        u = [(scalar*x+v//2)//v for x, v in zip(divided, radices)]
        out = [scalar*x-y for x, y in zip(divided, difference(u, radices))]
        assert all(16*abs(x) <= 9*v for x, v in zip(out, radices))
        assert value(out) == scalar*value(digits)**2*pow(S, -1, modulus) % modulus
        for i, x in enumerate(out):
            previous = u[i-1] if i else -u[-1]
            for p in BANK:
                scales = data[p][1]
                w = scales[i % len(scales)]
                coefficient = WORD*w
                dot = sum(residues[q][i]*centered(coefficient*scalar*(T//q), p) for q in SECOND)
                dot += offsets[i]*centered(coefficient*scalar*T, p)
                dot += u[i]*centered(-coefficient*radices[i], p)+previous*centered(coefficient, p)
                emitted = mont(dot, p)
                assert abs(emitted) < p and (emitted-w*x) % p == 0
                totals["weighted outputs"] += 1
        totals["updates"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable binary and carry checks")
    rng = Random(20261221989)
    counts = Counter()
    ranges()
    for base, powers in samples(rng):
        physical(powers, rng, counts)
        for r, gap in ((15, 1), (105, 4)):
            connected(base, powers, gap, r, rng, counts)
    print("Verified", dict(counts))
