"""Low-cost checks of reduced binary forms, their lifts and partial inverses."""

from math import gcd, isqrt


P = 69_206_017
H = 3 << 26
PRIZE_R = 166_096_403


def reduced_forms(determinant):
    """Primitive [a,2t,b] with −a < 2t ≤ a ≤ b, choosing t≥0 if a=b."""
    for a in range(1, isqrt(4*determinant//3) + 1):
        for t in range(-((a-1)//2), a//2 + 1):
            b, remainder = divmod(t*t + determinant, a)
            if remainder or b < a or (b == a and t < 0):
                continue
            if gcd(a, 2*t, b) == 1:
                yield a, t, b


def reduce_form(a, t, b):
    while True:
        quotient = (2*t + a - 1)//(2*a)
        t, b = t - quotient*a, b - 2*quotient*t + quotient**2*a
        if a <= b:
            return a, (abs(t) if a == b else t), b
        a, t, b = b, -t, a


def normalize(form):
    a, t, b = form
    if a % 2 == 0:
        a, t, b = b, -t, a
    if t % 2:
        t, b = t - a, b - 2*t + a
    assert a % 2 == 1 and t % 2 == b % 2 == 0
    return a, t, b


def dot(form, left, right):
    a, t, b = form
    x, y = left
    v, w = right
    return a*x*v + t*(x*w + y*v) + b*y*w


def lift(form, slope, scale):
    first, second = (1, slope), (0, scale)
    return reduce_form(dot(form, first, first), dot(form, first, second),
                       dot(form, second, second))


def centered_pair(form, first, second, modulus):
    """Keep the determinant and shift the second column to center its dot product."""
    a = dot(form, first, first)
    initial = dot(form, first, second)
    shift = (1 - initial) * pow(a, -1, modulus) % modulus
    step = a * modulus
    shift -= modulus * ((initial + shift*a + step//2)//step)
    second = (second[0] + shift*first[0], second[1] + shift*first[1])
    delta = dot(form, first, second)
    b = dot(form, second, second)
    assert delta % modulus == 1 and 2*abs(delta) <= step
    return a, b, delta, first[0]*second[1] - first[1]*second[0]


def small_sweep():
    cases = lifts = pairs = composites = 0
    modulus = (1 << 15)*9*5*7*11*13*17*19*23
    for h in range(2, 42, 3):
        d = 2*h
        base = list(reduced_forms(d))
        for r in range(2, 6):
            scale = 1 << r
            n = 1 + d*scale**2
            actual = set()
            for original in base:
                form = normalize(original)
                assert reduce_form(*form) == original
                for slope in range(scale):
                    high = lift(form, slope, scale)
                    assert high not in actual
                    actual.add(high)
                    y = slope
                    while gcd(dot(form, (1, y), (1, y)), modulus) != 1:
                        y += scale
                    a, b, delta, det = centered_pair(form, (1, y), (0, scale), modulus)
                    assert det == scale and a*b == n - 1 + delta**2
                    assert (a*b - n) % modulus == 0

            assert len(actual) == scale*len(base)
            assert actual == set(reduced_forms(n-1))
            from_forms = {a for a, t, b in actual if t == 1}
            direct = {a for a in range(3, isqrt(n) + 1, 2) if n % a == 0}
            assert from_forms == direct
            for a in direct:
                b = n//a
                k, t, ell = reduce_form(a, -d*scale, d*b)
                assert (k, t, ell) in base and 3*k*k <= 4*d
            cases += 1
            lifts += len(actual)
            pairs += len(direct)
            composites += bool(direct)
    print(f"cases={cases} lifts={lifts} exact pairs={pairs} composites={composites}")


def box_exponent(r, bits):
    return (r - bits - 59)//2


def size_checks():
    r, bits = 122, 8
    bound = 1 << box_exponent(r, bits)
    scale = 1 << r
    width = 2*scale**2
    modulus = (3*P) << bits
    checked = extra = 0
    for h in (2, 5, 11, 41):
        d = 2*h
        n = 1 + width*h
        assert n % P
        all_pairs = set()
        for original in reduced_forms(d):
            form = normalize(original)
            slopes = set()
            for x in range(1, 32, 2):
                for y in (1 << 16, (1 << 16) + 1, bound - 1, bound):
                    first = (x, y)
                    a = dot(form, first, first)
                    if gcd(x, y) != 1 or gcd(a, modulus) != 1:
                        continue
                    slope = y*pow(x, -1, scale) % scale
                    assert slope not in slopes
                    slopes.add(slope)
                    v = -scale*pow(y, -1, x) % x
                    second = (v, (scale + y*v)//x)
                    a, b, delta, det = centered_pair(form, first, second, modulus)
                    assert det == scale and a*b == n-1 + delta**2
                    assert (a, b) not in all_pairs
                    all_pairs.add((a, b))
                    assert lift(form, slope, scale)[0] == a
                    assert 2**30 < a < b < width//4 and a*modulus < scale
                    assert a*b <= width*H and (a*b-n) % (3*P) == 0
                    assert a*b % (2 << bits) == 1
                    assert (a*b % width == 1) == (delta == 1)
                    checked += 1
                    extra += delta != 1
    print(f"size-compatible samples={checked} failing full inverse={extra}")


if __name__ == "__main__":
    small_sweep()
    size_checks()
    assert 3*P < 1 << 28
    assert isqrt(8*(H-1)//3) == 23_170
    for bits in (64, 100_000_000, 155_000_000):
        exponent = box_exponent(PRIZE_R, bits)
        assert exponent >= 24
        print(f"j={bits} lower bound=2^{2*exponent - 6}")
    print(f"exact pair upper bound=2^{(2*PRIZE_R+29)//30}")
