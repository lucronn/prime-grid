"""Exact coordinate gcds and small-factor obstructions for periodic binary-tree paths."""
from collections import Counter
from itertools import product
from math import gcd
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

TARGET = 317*(1 << 20)-1
ROOT = (1, 1, 1, 1)
MAX_PERIOD = 14


def path(z, signs):
    a, b, c, d = z
    for sign in signs:
        a, b, c, d = a+2*sign*d, c, a-2*sign*d, b
    return a, b, c, d


def lucas(k, trace, scale, modulus):
    """Return U_(k+1), U_k for U_(r+2) = trace U_(r+1) - scale U_r."""
    x, y = 1, 0
    for bit in bin(k)[2:]:
        x, y = x*x-scale*y*y, y*(2*x-trace*y)
        if bit == "1":
            x, y = trace*x-scale*y, x
        x %= modulus
        y %= modulus
    return x, y


def plus_coordinates(k, modulus):
    # t_k = -U_(k+2) with trace -1.
    x, y = lucas(k+1, -1, 2, modulus)
    return -x % modulus, -y % modulus


def all_plus():
    u, v = 1, -1
    exceptions = []
    for k in range(65):
        a, b, c, d = u*u+2*u*v+2*v*v, -u*v, u*u, v*v
        assert (a, b, c, d) == path(ROOT, (1,)*(2*k))
        assert u*u+u*v+2*v*v == 2**(k+1)
        assert c*c+4*d*d == a*(u*u-2*u*v+2*v*v)
        x, y, z, w = path((a, b, c, d), (1,))
        assert (x, y, z, w) == (u*u+2*u*v+4*v*v, u*u, u*(u+2*v), -u*v)
        assert z*z+4*w*w == u*u*(2**(k+3)-3*u*u)
        assert plus_coordinates(k, 100003) == (u % 100003, v % 100003)
        if abs(u) == 1:
            exceptions.append(k)
        u, v = -u-2*v, u
    assert exceptions == [0, 1, 3, 11]

    k = TARGET//2
    p = 3643
    assert fmpz(p).is_prime()
    modulus = 7*23*27*p*p
    u, v = plus_coordinates(k, modulus)
    n = ((u*u+2*u*v+4*v*v)**2+2*u**4) % modulus
    assert n % 27 == 18
    assert n % (p*p) == 1034*p and (n//p) % 7 == 6
    assert u % 23 == 0
    print("All-plus index, n mod 27, n mod p², n/p mod 7, t mod 23",
          k, n % 27, n % (p*p), (n//p) % 7, u % 23)


def blocks(max_period):
    for size in range(1, max_period+1):
        divisors = [k for k in range(1, size//2+1) if size % k == 0]
        for signs in product((1, -1), repeat=size):
            if signs.count(1) % 2 == 0:
                continue
            if any(signs == signs[:k]*(size//k) for k in divisors):
                continue
            yield signs


def quadratics(signs, depth):
    """Interpolate the three modes after a fixed suffix of the repeated word."""
    scale = 1 << len(signs)
    trace = sum(path(tuple(int(h == i) for h in range(4)), signs)[i] for i in range(4))
    assert trace % 2 and trace*trace < 4*scale
    k, tail = divmod(depth, 2*len(signs))
    double = signs*2
    base = ROOT
    samples = []
    for _ in range(3):
        samples.append(path(base, double[:tail]))
        base = path(base, double)
    forms = []
    for a, f, g in zip(*samples, strict=True):
        numerator = f*trace**2-g+a*((trace**2-scale)**2-trace**4)
        b, remainder = divmod(numerator, scale*trace)
        assert remainder == 0
        c = f-a*trace**2-b*trace
        forms.append((a, b, c))
    return k, trace, scale, forms


def evaluate(form, x, y):
    a, b, c = form
    return a*x*x+b*x*y+c*y*y


def resultant(first, second):
    a, b, c = first
    u, v, w = second
    return abs((a*w-c*u)**2-(a*v-b*u)*(b*w-c*v))


def discriminant_check(forms, tail):
    """Real part of the discriminant of the first coordinate plus sqrt(-2) times the second."""
    (a, b, c), (u, v, w) = forms[:2]
    real = b*b-2*v*v-4*(a*c-2*u*w)
    assert real % (8 << (tail+3)) == 5 << (tail+3)
    assert resultant(*forms[:2])


def all_phases():
    total = 0
    for signs in blocks(10):
        for tail in range(2*len(signs)):
            _, _, _, forms = quadratics(signs, tail)
            discriminant_check(forms, tail)
            total += 1
    print("Discriminant checks over every tail through period ten", total)


def exact_gcd(first, second, k, trace, scale):
    bound = resultant(first, second)
    assert bound
    if bound == 1:
        return 1
    x, y = lucas(k, trace, scale, bound)
    return gcd(evaluate(first, x, y), evaluate(second, x, y), bound)


def classify(first, second, weight, k, trace, scale, maxima):
    f, g = fmpz_poly(list(first)), fmpz_poly(list(second))
    polynomial = f*f+weight*g*g
    content, factors = polynomial.factor()
    maxima["coordinate"] = max(maxima["coordinate"], *(abs(c) for c in first+second))
    maxima["factor"] = max(maxima["factor"], abs(int(content)),
                           *(sum(abs(int(c)) for c in factor.coeffs()) for factor, _ in factors))
    if polynomial.degree() < 4 or factors[0][0].degree() < 4:
        assert weight == 4 and all(factor.degree() <= 2 for factor, _ in factors)
        return "split"
    bound = resultant(first, second)
    maxima["resultant"] = max(maxima["resultant"], bound)
    common = exact_gcd(first, second, k, trace, scale)
    maxima["gcd"] = max(maxima["gcd"], common)
    if common > 1:
        return "common"
    return "content" if content > 1 else "open"


def survey(depth, period, direct):
    maxima = Counter()
    pairs = Counter()
    rates = Counter()
    for signs in blocks(period):
        k, trace, scale, forms = quadratics(signs, depth)
        discriminant_check(forms, depth % (2*len(signs)))
        codes = []
        if direct:
            actual = path(ROOT, (signs*(1+depth//len(signs)))[:depth])
            x, y = lucas(k, trace, scale, 1 << (depth+5))
            # Signed U terms can exceed half the modulus only as negative residues.
            if x >= 1 << (depth+4):
                x -= 1 << (depth+5)
            if y >= 1 << (depth+4):
                y -= 1 << (depth+5)
            assert tuple(evaluate(form, x, y) for form in forms) == actual
        for offset, weight in ((0, 2), (2, 4)):
            first, second = forms[offset:offset+2]
            code = classify(first, second, weight, k, trace, scale, maxima)
            codes.append(code)
            if direct:
                a, b = actual[offset:offset+2]
                prime = bool(fmpz(a*a+weight*b*b).is_prime())
                if resultant(first, second):
                    assert exact_gcd(first, second, k, trace, scale) == gcd(a, b)
                    rates["gcd checks"] += 1
                if prime:
                    assert code == "open"
                    rates["prime sides"] += 1
        pairs[tuple(codes)] += 1
    widths = {key: value.bit_length() for key, value in maxima.items()}
    print("Depth, period, paths", depth, period, sum(pairs.values()))
    for axis in (0, 1):
        print("Side", axis, {code: sum(n for pair, n in pairs.items() if pair[axis] == code)
                            for code in ("split", "common", "content", "open")})
    print("Pairs with two, one, no open sides",
          *(sum(n for pair, n in pairs.items() if pair.count("open") == t) for t in (2, 1, 0)))
    print("Largest bit widths and control counts", widths, dict(rates))
    return pairs, widths


def sizes(widths):
    # Each U term has magnitude at most (k+1)*scale^(k/2).
    term = (TARGET+3)//4 + (TARGET//2+1).bit_length()
    upper = 2*term + widths["factor"]
    lower = TARGET-4*MAX_PERIOD-4-10-6*widths["coordinate"]
    assert upper*arb(2).log() < 100_000_000*arb(10).log() < lower*arb(2).log()
    print("U bit bound, proper-factor upper, nonsingular norm lower", term, upper, lower)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    all_plus()
    all_phases()
    for depth in (63, 95, 127):
        survey(depth, 10, True)
    target_pairs, maxima = survey(TARGET, MAX_PERIOD, False)
    assert sum(target_pairs.values()) == 16_360 and target_pairs["open", "open"] == 7770
    sizes(maxima)
    print("CPU seconds", process_time()-start)
