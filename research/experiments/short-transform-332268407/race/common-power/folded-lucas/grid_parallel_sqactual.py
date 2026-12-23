"""Follow actual two-square incidences from the distinguished sphere labels."""
from functools import lru_cache
from math import gcd, isqrt, prod

from flint import acb, arb, ctx, fmpz

from grid_parallel_sqfamily import POWER, PRIME_EXPONENT, fixed_label, power, predicted_small

SEEDS = ((POWER, 3, 5, 29), (POWER, 1, 1, 5), (POWER, 3, 1, 53),
         (PRIME_EXPONENT, 1, 1, 5), (PRIME_EXPONENT, 1, 1, 0))
CHECK = (1 << 61)-1


@lru_cache(None)
def gaussian(q):
    """A+iB above q, with A odd, B even and both positive."""
    assert q%4 == 1 and fmpz(q).is_prime()
    a, b = q, int(fmpz(q-1).sqrtmod(q))
    while b*b > q:
        a, b = b, a%b
    c = isqrt(q-b*b)
    assert b*b+c*c == q
    return (b, c) if b%2 else (c, b)


def rotation(q, r, x, y):
    """Toggle the q-part using just x,y modulo q^(r+1)."""
    if q%4 == 3:
        assert r%2 == 0
        return None
    a, b = gaussian(q)
    k = 0
    while (a*x+b*y)%q == (a*y-b*x)%q == 0:
        x, y = (a*x+b*y)//q, (a*y-b*x)//q
        k += 1
        assert k <= r
    delta = (1-2*(k%2)) if r%2 else r-2*k
    if not delta:
        return None
    u, v = a*a-b*b, 2*a*b*(1 if delta > 0 else -1)
    c, d = 1, 0
    for _ in range(abs(delta)):
        c, d = u*c-v*d, v*c+u*d
    h = q**abs(delta)
    assert c*c+d*d == h*h
    return h, c, d


def rotate(x, y, move):
    h, c, d = move
    a, b = c*x-d*y, d*x+c*y
    assert a%h == b%h == 0
    return a//h, b//h


def exact_move(x, y, factors):
    for q, r in factors:
        move = rotation(q, r, x, y)
        if move:
            return move
    raise AssertionError("Every label is nonsquare")


def exact_partner(x, y, factors):
    a, b = rotate(x, y, exact_move(x, y, factors))
    return abs(a), abs(b)


def small():
    cases = terminals = primes = repeated = 0
    for exponent in range(1, 16, 2):
        total = 2*3**exponent
        for t in range(1, isqrt(total)+1, 2):
            if t%3 == 0:
                continue
            n = total-t*t
            factors = [(int(p), r) for p, r in fmpz(n).factor()]
            odd = [r for _, r in factors if r%2]
            count = 0
            for y in range(2, isqrt(n)+1, 4):
                x = isqrt(n-y*y)
                if x*x+y*y != n:
                    continue
                cases += 1
                repeated += any(r > 1 for _, r in factors)
                a, b = exact_partner(x, y, factors)
                assert a*a+b*b == n and a%2 == 1
                assert exact_partner(a, b, factors) == (x, y)
                if (a, b) == (x, y):
                    count += 1
                    terminals += 1
                    s = gcd(x, y)
                    assert fmpz(n//(s*s)).is_prime()
                    assert (s == 1) == bool(fmpz(n).is_prime())
                    primes += s == 1
            assert count == int(len(odd) == 1 and odd[0]%4 == 1)
    print("Actual incidences, repeated-factor visits, fixed, prime", cases,
          repeated, terminals, primes)


def short_paths():
    for e in range(9, 46, 6):
        k = e//3
        total = 2*3**e
        a, b = predicted_small(e, 5, 29, k, 2*total)
        x = min(a, 2*total-a)
        s = min(b, 2*total-b)
        assert x*x+29*s*s == total
        z, y = 5*s, 2*s
        seen = set()
        den = 1
        while True:
            assert z*z+x*x+y*y == total and (z, x, y) not in seen
            seen.add((z, x, y))
            n = total-z*z
            factors = [(int(p), r) for p, r in fmpz(n).factor()]
            move = exact_move(x, y, factors)
            u, v = map(abs, rotate(x, y, move))
            if (u, v) == (x, y):
                divisor = gcd(x, y)
                p = n//(divisor*divisor)
                assert fmpz(p).is_prime()
                assert p != 29 and p*29*den**2 >= total
                print("Small path e, visits, final t, prime, square root, H bits",
                      e, len(seen), z, p, divisor, den.bit_length())
                break
            if u == z:
                print("Small path at fixed exchange", e, len(seen), z)
                break
            den *= move[0]
            z, x, y = u, z, v


def base_rows(seed):
    _, _, _, p = seed
    if not p:
        return ((1, 0), (1, 0), (0, 2))
    a = isqrt(p-4)
    assert a*a+4 == p
    return ((0, a), (1, 0), (0, 2))


def apply_rows(rows, pair, modulus):
    a, b = pair
    return tuple((s*a+t*b) % modulus for s, t in rows)


def transform(rows, move):
    z, x, y = rows
    h, c, d = move
    return (tuple(c*a-d*b for a, b in zip(x, y)),
            tuple(h*a for a in z), tuple(d*a+c*b for a, b in zip(x, y)))


def discover(seed, wheel):
    e, degree, u, p = seed
    modulus = wheel**4 * fmpz.primorial_ui(251)**64 * CHECK
    if p:
        pair = predicted_small(e, u, p, e//degree, modulus)
    else:
        pair = power((1, 1), e, 2, modulus)
    z, x, y = apply_rows(base_rows(seed), pair, modulus)
    rows = base_rows(seed)
    den = 1
    signatures = []
    route = []
    while True:
        assert modulus%wheel == modulus%CHECK == 0
        signature = int(z*z%CHECK)
        assert signature not in signatures
        signatures.append(signature)
        hits = (x*x+y*y).gcd(wheel)
        if hits == 1:
            return rows, den, signatures, route
        move = None
        for prime, _ in hits.factor():
            q = int(prime)
            assert modulus%(q**3) == 0
            a, b = int(x%(q**3)), int(y%(q**3))
            assert (a*a+b*b)%(q**3)
            r = 2 if (a*a+b*b)%(q*q) == 0 else 1
            move = rotation(q, r, a, b)
            if move:
                break
        assert move
        h = move[0]
        xx, yy = rotate(x, y, move)
        assert xx*xx%CHECK != x*x%CHECK
        modulus //= h
        z, x, y = xx%modulus, z%modulus, yy%modulus
        rows = transform(rows, move)
        den *= h
        route.append(h)


def independent_pair(seed, modulus):
    e, degree, u, p = seed
    if not p:
        return power((1, 1), e, 2, modulus)
    k = e//degree
    a, b = power((u, 1), k, p, modulus)
    div = pow(fmpz(2), -((k-1)//2), modulus)
    return a*div%modulus, b*div%modulus


def size(seed, rows, den):
    e, degree, u, p = seed
    if p:
        unit = acb(u, arb(p).sqrt())/arb(2*3**degree).sqrt()
        value = unit**(e//degree)
        a, b = value.real, value.imag/arb(p).sqrt()
    else:
        value = (acb(1, arb(2).sqrt())/arb(3).sqrt())**e
        a, b = value.real/arb(2).sqrt(), value.imag/2
    coords = [(l*a+r*b)/den for l, r in rows]
    fraction = coords[1]**2+coords[2]**2
    assert 0 < fraction < 1 and (fraction+coords[0]**2).contains(1)
    digits = ((2*fraction).log()+e*arb(3).log())/arb(10).log()
    floor = digits.floor().unique_fmpz()
    assert floor is not None and floor >= 100_000_000
    return fraction, int(floor)+1


def branch_check(pair, modulus, wheel):
    a, b = pair
    z, x, y = 5*b, a, 2*b
    first = (22349, 8901, 20500)
    fork = (120097, 26785, 117072)
    last = (461, 261, 380)
    points = [(x, z, y), (z, x, y)]
    xx, yy = rotate(x, y, first)
    points.append((xx, z, yy))
    final, final_y = rotate(z, yy, last)
    points.append((final, xx, final_y))
    expected = [29, 22349*120097, 461, 1]
    assert modulus%(wheel*prod(expected)) == 0
    codes = set()
    for (t, u, v), g in zip(points, expected):
        assert ((t*t+u*u+v*v)-2*pow(fmpz(3), POWER, wheel))%wheel == 0
        assert (u*u+v*v).gcd(wheel) == g
        assert gcd(int((u*u+v*v)%(g*g))//g, g) == 1
        codes.add(int(t*t%CHECK))
    for i, (u, v) in enumerate(((x, y), (xx, yy))):
        t, w = rotate(u, v, fork)
        assert (z*z+w*w).gcd(120097) == 1
        codes.add(int(t*t%CHECK))
        hits = int((z*z+w*w).gcd(fmpz.primorial_ui(120097)//6))
        assert hits == (5*269*62981, 5*54049)[i]
        print("New branch", i, int(t*t%CHECK), hits)
    assert len(codes) == 6
    print("Four-label t^2 signatures", [int(t*t%CHECK) for t, _, _ in points])


def full():
    wheel = fmpz.primorial_ui(4_000_000)//6
    small_wheel = fmpz.primorial_ui(65536)//6
    cap = (arb(2).log()+POWER*arb(3).log()-arb(29).log()
           -100_000_000*arb(10).log())/(2*arb(2).log())
    assert 1839 < cap < 1840
    print("p=29 terminal guarantee log2 denominator", cap)
    certs = {int(fixed_label(POWER, CHECK))}
    for seed in SEEDS:
        rows, den, signatures, route = discover(seed, small_wheel)
        e, degree, u, p = seed
        extra = 29*22349*120097*461 if p == 29 else 1
        modulus = wheel*CHECK*den*extra
        pair = independent_pair(seed, modulus)
        values = apply_rows(rows, pair, modulus)
        assert all(x%den == 0 for x in values)
        z, x, y = (v//den for v in values)
        assert (x*x+y*y).gcd(wheel) == 1
        assert (x*x+y*y+z*z-2*pow(fmpz(3), e, wheel))%wheel == 0
        assert int(z*z%CHECK) == signatures[-1]
        fingerprint = int((x*x+y*y)%CHECK)
        assert fingerprint not in certs
        certs.add(fingerprint)
        det = rows[1][0]*rows[2][1]-rows[1][1]*rows[2][0]
        assert det and det%den == 0
        bound = abs(det)//den
        bound //= bound & -bound
        check_modulus = bound*den
        start = independent_pair(seed, check_modulus)
        _, a, b = apply_rows(rows, start, check_modulus)
        assert a%den == b%den == 0
        assert gcd(int(a//den), int(b//den), bound) == 1
        fraction, digits = size(seed, rows, den)
        print("Seed, pivot denominators", seed, route)
        print("Final N mod 2^61-1, N/T, digits", fingerprint, float(fraction), digits)
        if p == 29:
            assert den == 10302889
            assert rows == ((-7790000, 22400685), (4103361, -18901000),
                            (5350500, 47109422))
            assert det == 2*3**2*89*461*17839*22349
            assert all(fmpz(q).is_prime() for q in (89, 461, 17839, 22349))
            branch_check(pair, modulus, wheel)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    small()
    short_paths()
    full()
