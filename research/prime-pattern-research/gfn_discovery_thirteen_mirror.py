"""Reflected quartets and phase-only carry coefficients for the thirteen-field square."""

from collections import Counter
from functools import cache
from math import gcd, prod
from random import Random

from gfn_discovery_thirteen_binary import (
    BANK, FIRST, K, PRIMES, R, S, SECOND, T, WORD, cap, centered, connected, fold_cap,
    difference, fixture, forward, mont, roots, samples, scale_at, shift, spectral, transform, weighted,
)
from gfn_discovery_thirteen_precision import paired

SEED = 20261221991
MASS = 3_680_673_524


@cache
def normalization(p, r):
    eta, unit, _ = roots(p)
    factor = pow(S//p, -1, p) if p in FIRST else WORD*pow(S*(T//p), -1, p)
    recovery = factor*pow(4*r, -1, p) % p
    alpha = pow(recovery*pow(210*unit, -1, p), pow(3, -1, p-1), p)
    assert alpha**3*210*unit % p == recovery
    return alpha, recovery


def inverse_constants(j, powers, gap, r, p):
    alpha, recovery = normalization(p, r)
    target = j+int(p in FIRST)
    weight = scale_at(target, powers, gap, r, p)
    sigma = recovery*pow(alpha**2*weight, -1, p) % p
    eta = roots(p)[0]
    return tuple(sigma*pow(eta, -i, p) % p for i in range(4))


def missing(j, powers, r):
    return prod(q for q, e in zip(PRIMES, powers, strict=True) if e*j % r == 0)


def mirrored(j, powers, gap, r, p, totals):
    """Look up the inverse row at the reflected residue. Patch exceptional rows."""
    index = (-j-int(p in FIRST)) % r
    c0, _, c2, _ = inverse_constants(index, powers, gap, r, p)
    alpha, _ = normalization(p, r)
    expected = alpha*scale_at(j, powers, gap, r, p) % p
    unit = roots(p)[1]
    loss = missing(j, powers, r)
    assert (c2, c0) == (loss*expected % p, loss*expected*unit % p)
    if loss > 1:
        assert c2 != expected
        totals["unpatched misses"] += 1
    if p in FIRST:
        wrong = inverse_constants(-j, powers, gap, r, p)[2]
        totals["wrong successor changed"] += wrong != c2
    assert c0 != c2
    totals["reversal changed"] += 1
    # A prepared sparse record replaces both values at an exceptional residue.
    return (c2, c0) if loss == 1 else (expected, expected*unit % p)


def emitted_cap(p):
    # The total absolute mass bounds a dot, rather than one signed input.
    return (WORD+MASS)*p//(2*WORD)


def ranges():
    maxima = [0]*5
    for p in BANK:
        bound = emitted_cap(p)
        double = 2*bound
        assert double < 1 << 31
        terminal = 2*cap(double, p)
        assert terminal < 1 << 31 and 2*terminal < 3*p
        a = fold_cap(p-1, p) if p > 1 << 30 else p-1
        preweight = p-1+max(a, cap(p-1, p))
        final = cap(preweight, p)
        assert preweight < 1 << 31 and 4*final <= 3*p
        maxima = list(map(max, maxima, (bound, double, terminal, preweight, final)))
    assert sum(p > 1 << 30 for p in BANK) == 1
    print("Peaks emitted, pair, precenter, inverse input, exit", maxima)


def mont_product(x, factor, p):
    return -mont(x*centered(-WORD*factor, p), p)


def twisted(row, factors, p, multiply=weighted):
    a, b, c, d = row
    first, other = factors
    assert max(map(abs, row)) <= emitted_cap(p)
    u, v = multiply(a+c, first, p), multiply(a-c, first, p)
    w, z = multiply(b+d, first, p), multiply(b-d, other, p)
    result = (u+w, u-w, v+z, v-z)
    assert all(2*abs(x) < 3*p and abs(x) < 1 << 31 for x in result)
    return tuple(centered(x, p) for x in result)


def recover(row, factors, p, multiply=weighted):
    u, v, w, z = row
    assert max(map(abs, row)) <= p//2
    a = shift(u+v, p) if p > 1 << 30 else u+v
    b, c, d = u-v, w+z, multiply(w-z, -roots(p)[1], p)
    output = tuple(multiply(x, factor, p)
                   for x, factor in zip((a+c, b+d, a-c, b-d), factors, strict=True))
    assert all(4*abs(x) <= 3*p for x in output)
    return output


def evaluate(digits, square, weights, radices, powers, gap, r, p, totals):
    """Compare the new graph with the old weighted transform and integer reference."""
    old, scales = transform(digits, square, weights, radices, powers, gap, r, p, totals)
    alpha, _ = normalization(p, r)
    eta, _, eta3 = roots(p)
    phases = [pow(eta, i, p) for i in range(4*r)]
    columns = [[0]*4 for _ in range(r)]
    baseline = [[0]*4 for _ in range(r)]
    for i, x in enumerate(digits):
        columns[i % r][i % 4] = centered(phases[i]*x, p)
        baseline[i % r][i % 4] = centered((-1)**(i//4)*scales[i % r]*x, p)
    rows = []
    for j, column in enumerate(columns):
        factors = mirrored(j, powers, gap, r, p, totals)
        output = twisted(column, factors, p)
        assert output == twisted(column, factors, p, mont_product)
        assert output == tuple(centered(alpha*x, p) for x in forward(baseline[j], p))
        damaged = [centered(digits[j+r*t], p) for t in range(4)]
        # Load by physical phase-class index once again, this time omitting the phase.
        unphased = [damaged[(k-j)*pow(r, -1, 4) % 4] for k in range(4)]
        totals["missing phase changed"] += twisted(unphased, factors, p) != output
        rows.append(output)
    t = pow(weights[r], pow(r, -1, p-1), p)
    images = [spectral(row, y, p, t) for row, y in zip(zip(*rows), (eta, -eta, eta3, -eta3), strict=True)]
    reply = [0]*(4*r)
    for j, row in enumerate(zip(*images, strict=True)):
        factors = inverse_constants(j, powers, gap, r, p)
        output = recover(row, factors, p)
        other = recover(row, factors, p, mont_product)
        assert output == other
        for k, x in enumerate(output):
            i = j+r*((k-j)*pow(r, -1, 4) % 4)
            reply[i] = (-1)**(i//4)*x
    assert all((x-y) % p == 0 for x, y in zip(reply, old))
    assert any((alpha*x-y) % p for x, y in zip(reply, old))
    totals["linear normalization changed"] += 1
    totals["reflected words"] += len(reply)
    return reply, phases


def exceptions(powers):
    indices = set()
    for e in powers:
        indices.update(range(0, R, R//gcd(e, R)))
    assert len(indices) <= sum(powers) < 636
    return indices


def physical(powers, rng, totals):
    """Test the full-width signed dots including extremes, exceptions and carry wraps."""
    gap = K-2
    special = exceptions(powers)
    positions = sorted(special | {1, R-1, R//2} | {rng.randrange(R) for _ in range(32)})
    for j in positions:
        assert (missing(j, powers, R) != 1) == (j in special)
        radix = prod(q**((-j*(e << gap))//R-(-(j+1)*(e << gap))//R)
                     for q, e in zip(PRIMES, powers))
        for p in BANK:
            eta, _, eta3 = roots(p)
            factors = mirrored(j, powers, gap, R, p, totals)
            alpha = normalization(p, R)[0]
            weight = scale_at(j, powers, gap, R, p)
            for scalar in (1, 11, 31, 61):
                row = [0]*4
                ordinary = [0]*4
                for t in range(4):
                    i = j+R*t
                    phase = pow(eta, i, p)
                    coefficient = WORD*phase
                    values = [rng.randint(-600_000_000, 600_000_000) for _ in SECOND]
                    offset = rng.randint(-972, 972)
                    h, previous = (rng.choice((-22282, 22282)) for _ in range(2))
                    weights = [centered(coefficient*scalar*(T//q), p) for q in SECOND]
                    weights.append(centered(coefficient*scalar*T, p))
                    dot = paired(values+[offset], weights)
                    dot += paired([h, previous], [centered(-coefficient*radix, p), centered(coefficient, p)])
                    e = scalar*(sum(v*(T//q) for v, q in zip(values, SECOND))+offset*T)-radix*h+previous
                    row[i % 4] = mont(dot, p)
                    assert abs(row[i % 4]) <= emitted_cap(p) and (row[i % 4]-phase*e) % p == 0
                    ordinary[i % 4] = (-1)**(i//4)*e
                expected = tuple(centered(alpha*weight*sum(x*pow(y, k, p)
                                  for k, x in enumerate(ordinary)), p) for y in (eta, -eta, eta3, -eta3))
                assert expected == twisted(row, factors, p) == twisted(row, factors, p, mont_product)
                totals["physical dots"] += 4


def corners(base, powers, r, gap, rng, counts):
    _, weights, radices, digits, square, _ = fixture(base, powers, gap, r, rng)
    replies = {p: evaluate(digits, square, weights, radices, powers, gap, r, p, counts)[0]
               for p in BANK}
    if gap == 4:
        assert max(map(abs, square))*100 >= 99*S*T
        counts["above guard"] += 1
        return
    lift = [sum(replies[p][i]*(S//p) for p in FIRST) for i in range(4*r)]
    raw = [x-y for x, y in zip(square, difference(lift, radices))]
    assert all(x % S == 0 for x in raw)
    for multiplier in (1, 11, 31, 61):
        scaled = [multiplier*(x//S) for x in raw]
        carry = [(x+b//2)//b for x, b in zip(scaled, radices)]
        out = [x-y for x, y in zip(scaled, difference(carry, radices))]
        counts["small radix errors"] += sum(16*abs(x) > 9*b for x, b in zip(out, radices))


def run():
    ranges()
    rng = Random(SEED)
    counts = Counter()
    for base, powers in samples(rng):
        print("Physical exponents and exception count", powers, len(exceptions(powers)))
        physical(powers, rng, counts)
        connected(base, powers, 1, 15, rng, counts, evaluate=evaluate)
        corners(base, powers, 15, 4, rng, counts)
        corners(base, powers, 105, 1, rng, counts)
        for gap in (3, 4):
            connected(base, powers, gap, 105, rng, counts, evaluate=evaluate)
    assert counts["updates"] == 36 and counts["above guard"] == 3
    assert counts["linear normalization changed"] == 195 and counts["small radix errors"] > 0
    assert counts["missing phase changed"] == counts["reflected words"]//4
    assert counts["wrong successor changed"] > 0 and counts["unpatched misses"] > 0
    print("Reflected square checks", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable phase and reflection checks")
    run()
