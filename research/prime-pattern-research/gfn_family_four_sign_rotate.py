"""Check a scaled five-by-six carry for quadratic signs and price the added work."""

from fractions import Fraction as F
from math import gcd, prod
from random import Random

from flint import arb, ctx, fmpz

import gfn_family_four_sign_units as units
from gfn_family_four_sign_host import LABELS
from gfn_discovery_direct_short import nonsquare

grid = units.grid
power = units.power
VARIABLE, FIXED = grid.VARIABLE, grid.FIXED
U, V = prod(VARIABLE), prod(FIXED)
M = 1 << 15
FRAC = 53
SPLIT = 24
KAPPA = tuple(nonsquare(q) for q in FIXED)
COFACTORS = tuple(k*(V//q) for k, q in zip(KAPPA, FIXED, strict=True))
ENCODERS = tuple(pow(c*((q-1)//M), -1, q) for c, q in zip(COFACTORS, FIXED, strict=True))


def bounds():
    fields = VARIABLE+FIXED
    assert len(set(fields)) == 11 and U*V == units.Q
    assert all(fmpz(q).is_prime() and q < 2**31 and (q-1) % 2**19 == 0 for q in fields)
    assert max(nonsquare(q) for q in fields) <= 13
    radius = 2*units.HIGH**8
    inverse = F(radius, grid.H_MIN**8)
    initial = 3*U**2
    assert 1000*initial < 995*U*V
    debit = F(995, 1000)+F(130*(radius+1), V)
    level = M*debit+6*13
    assert debit < 1 and level < M
    remainder = 3*V*inverse**2/(1-inverse)
    error = 3*(F(M, 2**38)+F(sum(FIXED), 2**54))
    assert remainder+error < F(1, 2**19)
    size = 3*V*inverse
    assert size+2 < 2**27
    # Three rows per coordinate, the local coefficient and two quarter shifts.
    assert size/M+1 < 2**12
    assert size*13*2**FRAC/(M*min(FIXED))+1 < 2**39
    mass = sum(FIXED)
    low = 3*(M+mass)*2**SPLIT+2**FRAC
    high = 3*(M*2**(FRAC-SPLIT)+mass*2**(39-SPLIT))+(low >> SPLIT)
    assert max(low, high) < 2**63 and 3*M*2**12 < 2**31
    print("Upper bounds d/V, level, remainder, error, carry",
          *map(float, (debit, level, remainder, error, size+2)))
    print("Split low and high bounds", low, high)
    bits = grid.M*(arb(995*U*V)/(1000*5413)).log()/(4*arb(2).log())
    assert bits+arb(2)**-90 < 333_193_720
    print("Height upper bound in bits", bits.str(14))


def centered(x, q):
    return (x+q//2) % q-q//2


def nearest(x, den):
    return (2*x+den)//(2*den)


def projection(coefficient, den):
    """The alpha column has 37 fractional bits, each residue column has 53."""
    head = nearest(coefficient*V << 37, M*den)
    row = [nearest(-coefficient*c << FRAC, M*den) for c in COFACTORS]
    return [head << 16]+row


def split_dot(row, values):
    """Three exact limbs with signed 32-bit operands and signed 64-bit dot sums."""
    units_part, fraction = divmod(row[0], 1 << FRAC)
    whole = units_part*values[0]
    high = low = 0
    for coefficient, value in zip([fraction]+row[1:], values, strict=True):
        upper, lower = divmod(coefficient, 1 << SPLIT)
        assert max(abs(upper), lower, abs(value)) < 2**31
        high += upper*value
        low += lower*value
    assert abs(whole) < 2**31 and max(abs(high), abs(low)) < 2**63
    assert (whole << FRAC)+(high << SPLIT)+low == sum(a*b for a, b in zip(row, values, strict=True))
    return whole, high, low


def quotient(digits, encoded, parity, a, b, factor, draws):
    """Recover from the six residues and parity, then round one reciprocal term."""
    den = a*a-2*b*b
    local = projection(factor*a, den)
    shifted = projection(-factor*b, den)
    direct, other = [], []
    rows = []
    for d, entry, bit in zip(digits, encoded, parity, strict=True):
        assert abs(d) < V and bit == d % 2
        values = list(entry)
        level = centered(M*bit+sum(k*v for k, v in zip(KAPPA, values, strict=True)), 2*M)
        assert M*d == level*V-sum(c*v for c, v in zip(COFACTORS, values, strict=True))
        rows.append([level]+values)
        direct.append(split_dot(local, rows[-1]))
        other.append(split_dot(shifted, rows[-1]))

    # Preserve the three limbs across the action by W, then floor once.
    limbs = []
    for left, right in zip(zip(*direct), zip(*other), strict=True):
        limbs.append([u+v for u, v in zip(left, power.root_action(list(right)), strict=True)])
    exact = units.sign_action(digits, factor*a, -factor*b)
    result = []
    for w, h, l, draw, true in zip(*limbs, draws, exact, strict=True):
        assembled = (w << FRAC)+(h << SPLIT)+l
        assert abs(assembled*den-(true << FRAC))*2**19 < (den << FRAC)
        bottom = l+(draw << (FRAC-17))
        top = h+(bottom >> SPLIT)
        value = w+(top >> (FRAC-SPLIT))
        assert abs(value) < 2**27 and max(abs(bottom), abs(top)) < 2**63
        assert value == (assembled+(draw << (FRAC-17))) >> FRAC
        result.append(value)
    return result, rows


def roots(q, n):
    assert (q-1) % (2*n) == 0
    for a in range(2, q):
        base = pow(a, (q-1)//(2*n), q)
        if pow(base, n, q) == q-1:
            return [pow(base, i, q) for i in range(1, 2*n, 2)]
    raise AssertionError("Missing terminal roots")


def evaluate(values, root, q):
    out = 0
    for value in reversed(values):
        out = (out*root+value) % q
    return out


def interpolate(points, values, q):
    scale = pow(len(points), -1, q)
    return [scale*sum(v*pow(t, -i, q) for t, v in zip(points, values, strict=True)) % q
            for i in range(len(points))]


def filter_word(raw, a, b, q, width):
    """Apply J/(J-Delta) at scalar or octet terminals, using no inverse of Delta."""
    n = len(raw)
    assert (n//4) % width == 0
    count = n//width
    points = roots(q, count)
    values = []
    for t in points:
        w = (pow(t, count//4, q)-pow(t, 3*count//4, q)) % q
        delta = (a+b*w) % q
        c = [evaluate(raw[i::width], t, q) for i in range(width)]
        first = t*evaluate(c, delta, q)*pow(t-pow(delta, width, q), -1, q) % q
        lane = [first]+[0]*(width-1)
        after = first*pow(t, -1, q) % q
        for i in reversed(range(width)):
            after = (c[i]+delta*after) % q
            assert i or first == after
            lane[i] = after
        values.append(lane)
    result = [0]*n
    for i, column in enumerate(zip(*values)):
        result[i::width] = interpolate(points, column, q)
    return result


def residue(raw, k, a, b):
    radix = units.sign_action(k, a, b)
    sent = power.shift([x-y for x, y in zip(raw, k, strict=True)], 1)
    return [x+y for x, y in zip(radix, sent, strict=True)]


def terminals(rng):
    cases = 0
    for n in (32, 64):
        for x, y, _, _ in LABELS:
            a, b = grid.eighth(x, y)
            for sign, (_, _, p) in zip(power.SIGNS, power.components(x, y, 2*n), strict=True):
                for q in VARIABLE:
                    assert p % q
                    raw = [rng.randrange(q) for _ in range(n)]
                    filtered = filter_word(raw, a, -sign*b, q, 8)
                    assert not any(v % q for v in residue(raw, filtered, a, -sign*b))
                    cases += 1

    # Choose (x+y sqrt(2), x-y sqrt(2)) = (u,0) in the two field embeddings.
    q, m = 7681, 64
    u = roots(q, 4*m)[0]
    z = pow(u, m, q)
    w = (z+pow(z, -1, q)) % q
    assert w*w % q == 2
    x, y = u*pow(2, -1, q) % q, u*pow(2*w, -1, q) % q
    x += (x % 2)*q
    a, b = grid.eighth(x, y)
    raw = list(range(m//2))
    minus, plus = power.components(x, y, m)
    assert minus[2] % q == 0 and plus[2] % q != 0
    try:
        filter_word(raw, a, b, q, 8)
    except ValueError:
        pass
    else:
        raise AssertionError("Singular minus denominator accepted")
    valid = filter_word(raw, a, -b, q, 8)
    assert not any(v % q for v in residue(raw, valid, a, -b))
    print("Octet filters, singular minus and regular plus", cases, q, x, y)


def step(state, a, b, unit, factor, draws):
    n = len(state)
    zero = [0]*n
    squared, _ = power.square(state, zero, 1)
    raw = units.sign_action(squared, *unit)
    assert 1000*max(map(abs, raw)) < 995*U*V
    bits = units.sign_action(units.diagonal(state, zero), *unit)
    parity = [value % 2 for value in power.shift(bits, 1)]
    k = [0]*n
    for q in VARIABLE:
        filtered = filter_word(raw, a, b, q, 1)
        weight = 2*nonsquare(q)*(U//q)
        inv = pow(weight, -1, q)
        for i, word in enumerate(filtered):
            k[i] += weight*centered(word*inv, q)
    assert max(map(abs, k)) < 130*U and not any(v % 2 for v in k)
    delivered = residue(raw, k, a, b)
    assert not any(v % U for v in delivered)
    digits = [v//U for v in delivered]
    assert max(map(abs, digits))*1000 < 996*V
    # Transfer K from U to V, using only the six reduced images of the raw square.
    encoded = []
    for q, scale in zip(FIXED, ENCODERS, strict=True):
        plane = residue([x % q for x in raw], [x % q for x in k], a % q, b % q)
        multiplier = scale*pow(U, -1, q) % q
        encoded.append([centered(x*multiplier, q) for x in plane])
    h, rows = quotient(digits, zip(*encoded), parity, a, b, factor, draws)
    correction = units.sign_action(h, a, b)
    previous = power.shift(h, 1)
    result = [factor*d-x+t for d, x, t in zip(digits, correction, previous, strict=True)]

    # Recover the output separately in all eleven fields from the short lift.
    for j, q in enumerate(VARIABLE+FIXED):
        if j < len(VARIABLE):
            scale = factor*pow(M, -1, q) % q
            weights = [(scale*c) % q for c in [V]+[-w for w in COFACTORS]]
            output = [sum(v*w for v, w in zip(row, weights, strict=True)) % q for row in rows]
        else:
            slot = j-len(VARIABLE)
            scale = factor*pow(ENCODERS[slot], -1, q) % q
            output = [row[slot+1]*scale % q for row in rows]
        reduced = units.sign_action(h, a % q, b % q)
        assert all((d+t-r-z) % q == 0 for d, t, r, z in
                   zip(output, previous, reduced, result, strict=True))
    return result


def valuation(x):
    assert x
    return (x & -x).bit_length()-1


def suffix(x, y, m):
    r, s = valuation(x), valuation(y)
    h = min(2*r, 1+2*s)
    assert h == valuation(abs(x*x-2*y*y))
    return (m//2)*h+r+s-h+m.bit_length()


def target_filters(x, y):
    """Test every distinct target terminal value denominator via a two-embedding norm."""
    for q in VARIABLE:
        u, v = x, y
        for _ in range(22):
            u, v = (u*u+2*v*v) % q, (2*u*v) % q
        for sign in power.SIGNS:
            c, d = u*u+2*v*v+1+2*sign*v, 2*u*v+sign*u
            assert (c*c-2*d*d) % q


def walks(rng):
    steps = faults = exponents = 0
    tails = []
    for x, y, k, _ in LABELS:
        assert units.fits(x, y, k)
        target_filters(x, y)
        tails.append(suffix(x, y, grid.M))
        for m in (8, 16, 32, 64, 128):
            for _, _, p in power.components(x, y, m):
                assert valuation((p-1)//2) == suffix(x, y, m)
                exponents += 1
        a, b = grid.eighth(x, y)
        c, d = units.unit(k)
        e, f = units.unit(k, inverse=True)
        for n in (8, 16):
            draws = [2*rng.randrange(65536)+1 for _ in range(n)]
            for sign, gen in zip(power.SIGNS, power.components(x, y, 2*n), strict=True):
                assert gcd(gen[2], U) == 1
                unit = c, -sign*d
                state = units.sign_action([0]*(n-1)+[-U], e, -sign*f)
                exponent = 0
                for bit in (1, 0, 1, 1, 0, 0, 1, 0):
                    exponent = 2*exponent+bit
                    state = step(state, a, -sign*b, unit, 3**bit, draws)
                    target = U*pow(3, exponent, gen[2]) % gen[2]
                    weighted = units.sign_action(state, *unit)
                    restored = power.project(power.shift(weighted, 1), [0]*n, a, b)
                    assert power.agrees(restored, gen, target)
                    steps += 1
                missing = power.project(weighted, [0]*n, a, b)
                assert not power.agrees(missing, gen, target)
                faults += 1
    print("Connected steps, emitted residues, omitted rotations, Euler suffix checks",
          steps, 2*len(LABELS)*8*(8+16)*11, faults, exponents)
    print("Target suffixes on host labels", tails)


def prices():
    base, quota = 1_540_626, 1_522_712
    premium = F(base, quota)-1
    one_percent = F(99*base, 100*quota)-1
    by_weight = [count*38//86 for count in (1_298_928, 1_737_056, 1_736_728)]
    needed = quota-sum(by_weight[:2])
    assert 0 < needed < by_weight[2]
    weighted = 1-F(by_weight[0], quota)
    cpu = F(381743, 377539)-1
    print("By weight, jobs selected at k=2, weighted fraction", by_weight, needed, float(weighted))
    print("Inverse sensitivity, maximum inverse share to save 1%",
          float(weighted*cpu), float(one_percent/(weighted*cpu)))
    for share in (F(1, 5), F(1, 4), F(1, 3)):
        cost = share*weighted*cpu
        print("Share, added, margin to break even or save 1%", *map(float, (
            share, cost, premium-cost, one_percent-cost)))
    p0 = 1-(-arb(2).log()/base).exp()
    for per_mille in (1000, 999, 995, 990):
        p1 = p0*86*per_mille/(85*1000)
        rate = -(1-p1).log()
        jobs = int((arb(2).log()/rate).ceil().unique_fmpz())
        assert (jobs-1)*rate < arb(2).log() <= jobs*rate
        print("Relative yield, quota, price margin", per_mille/1000, jobs, base/jobs-1)
    for w in (1, 2):
        carry = min(53+106*w, 53+71*w+41)
        price = 11*(18*F(9, 2)+F(11, 2)+F(3, 16)+F(9*w, 2))+carry
        print("Wide price, baseline, break-even increment, one-percent increment, 17 products",
              w, float(price), float(price*premium), float(price*one_percent), 17*w)
    mixed = F("5.386190571241010")*F(11894915517, 12102613775)*F(5902312256, 5929925049)
    plain = F("5.350468649519841")
    effect = (plain/mixed-1)*2**21/332_192_807
    print("Eligible mixed and plain ms, relative shift for 2^21 steps", *map(float, (mixed, plain, effect)))


def main():
    ctx.prec = 160
    rng = Random(20261223673)
    bounds()
    terminals(rng)
    walks(rng)
    prices()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable the checks")
    main()
