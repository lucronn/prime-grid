"""Pell compression of the two reflected paths and collision checks for d=58."""

from fractions import Fraction
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_cycles import direct
from proth_diffusion_half import endpoints
from proth_diffusion_walk import EXPONENT


def multiply(left, right, modulus):
    a, b, c, d = left
    e, f, g, h = right
    entries = a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h
    return tuple(x % modulus for x in entries)


def unit(r, modulus):
    """Return X and T=Y/2^(r-1) modulo a power of two or an odd prime."""
    if modulus & (modulus-1) == 0:
        x, t = 19_603, 1_287
        for _ in range(2, r):
            if x % modulus == 1:
                break
            x, t = (2*x*x-1) % modulus, x*t % modulus
        return x % modulus, t % modulus

    assert fmpz(modulus).is_prime()
    # The unit matrix lies in SL(2,F_p), including for the ramified p=29.
    power = pow(2, r-2, modulus*(modulus**2-1))
    base = 19_603, 58*2_574, 2_574, 19_603
    product = 1, 0, 0, 1
    while power:
        if power & 1:
            product = multiply(product, base, modulus)
        base = multiply(base, base, modulus)
        power //= 2
    return product[0], product[2]*pow(2, 1-r, modulus) % modulus


def centered(r, h, modulus):
    # Keep one extra bit for division by two in the even ring.
    work = modulus if modulus % 2 else 2*modulus
    x, t = unit(r, work)
    q = 58//h * pow(2, 2*r-2, work)

    def half(value):
        if modulus % 2:
            return value*((modulus+1)//2)
        assert value % 2 == 0
        return value//2

    forward = 2*x, t*q-x, h*t, half(x-h*t)
    back = half(x+h*t), t*q+x, h*t, 2*x
    return tuple(tuple(v % modulus for v in m) for m in (forward, back))


def dedekind(d, c):
    """Twelve times the Dedekind sum s(d,c) for positive c and gcd(c,d)=1."""
    d %= c
    if d == 0:
        assert c == 1
        return 0
    return Fraction(d*d+c*c+1, d*c)-3-dedekind(c, d)


def check_seeds():
    x, t = 19_603, 1_287
    for r in (1, 2):
        for h, coefficient in ((1, 21), (29, -15)):
            c = h*t
            invariant = Fraction(2*x, c)-dedekind(x, c)-3
            assert invariant == coefficient*((1 << r)-1)
        x, t = 2*x*x-1, x*t


def check_symbols():
    # Exact Pell entries, independent of truncation in the modular path test.
    x, y = fmpz(19_603), fmpz(2_574)
    for r in range(3, 16):
        x, y = x*x+58*y*y, 2*x*y
        root = isqrt(58 << (2*r))
        for h in (1, 29):
            (_, u), (_, v) = endpoints(root, h)
            c = h*y//(1 << (r-1))
            expected = -1 if h == 1 else 1
            if r == 3:
                expected = -expected
            for numerator in (2*x+c*(u//h), (x+c*(v//(2*h)))//2):
                assert numerator.jacobi(c) == expected


def signed_totals(r, h, root, modulus):
    (_, start), (_, stop) = endpoints(root, h)
    shift = start//h - (stop-2*h)//(4*h)
    scale = pow(2, r-1, modulus)
    half = 21*scale-11 if h == 1 else -15*scale+7
    return (half+shift) % modulus, (half+1-shift) % modulus


def transport(r, h, root, modulus):
    (_, start), (_, stop) = endpoints(root, h)
    first = start//h
    last = (stop-2*h)//(4*h)
    forward, back = centered(r, h, modulus)

    def shifted(matrix, left, right):
        matrix = multiply((1, left, 0, 1), matrix, modulus)
        return multiply(matrix, (1, -right, 0, 1), modulus)

    return shifted(forward, first, last), shifted(back, last, first)


def traverse(target, root, start, stop, modulus):
    a, b = start
    p, q, u, v = 1, 0, 0, 1
    marks = []
    steps = total = gap_bits = 0
    while (a, b) != stop:
        k = (root+b)//a
        total += k if steps % 2 == 0 else -k
        p, q, u, v = (p*k+q) % modulus, p, (u*k+v) % modulus, u
        b = k*a-b
        c = (target-b*b)//a
        diff = abs(a-c)
        if diff % 2:
            # Bit w-1 tracks gap parity mod 2^w. An exact gap flips all bits.
            delta = diff-1 if diff % 4 == 1 else diff+1
            gap_bits ^= (delta & -delta)-1
        if diff == 1 and gcd(a+c, b) == 1:
            marks.append((a+c, 2*b))
        a = c
        steps += 1
    return (p, q, u, v), marks, steps, total, gap_bits


def check_paths():
    moduli = (2, 4, 16, 2**16, 2**64, 3, 5, 29, 31, 1_000_000_007)
    ring = 2**64 * 3 * 5 * 29 * 31 * 1_000_000_007
    checks = steps = 0
    widths = []
    for r in range(3, 16):
        target = 58 << (2*r)
        root = isqrt(target)
        points = []
        matrices = {}
        errors = 0
        for h in (1, 29):
            start, stop = endpoints(root, h)
            forward, left, length, total, bits = traverse(target, root, start, stop, ring)
            back, right, other, reverse, reflected = traverse(target, root, stop, start, ring)
            assert left == right[::-1] and length == other
            assert bits == reflected
            assert (total % ring, reverse % ring) == signed_totals(r, h, root, ring)
            errors ^= bits
            points.extend(left)
            steps += length+other
            matrices[h] = forward, back
            for modulus in moduli:
                expected = tuple(tuple(v % modulus for v in m) for m in (forward, back))
                assert transport(r, h, root, modulus) == expected
                checks += 2
        if r == 5:
            assert set(points) == {(487, 20), (295, 388)}
        assert len(set(points)) == len(points)
        assert set(points) == direct(4*target+1)
        assert len(points) % 2 == fmpz(4*target+1).is_prime()
        if len(points) % 2:
            errors = ~errors
        assert 0 <= errors < 1 << (r+3)
        widths.append(errors.bit_length()+1)
        # The index-29 maps intertwine the two paths in both directions.
        (_, u), (_, v) = endpoints(root, 29)
        (_, s), (_, t) = endpoints(root, 1)
        maps = (29, s-u, 0, 1), (29, (t-v)//4, 0, 1)
        for j in (0, 1):
            assert multiply(maps[j], matrices[29][j], ring) == multiply(
                matrices[1][j], maps[1-j], ring)
    print("Checked digit steps, modular products", steps, checks)
    print("First widths with all wider gap parities correct", widths)


def signature(r, width):
    modulus = 1 << width
    root, gap = (fmpz(58) << (2*r)).sqrtrem()
    assert 0 < gap <= 2*root
    root = int(root % (116*modulus))
    states, products, totals = [], [], []
    for h in (1, 29):
        for a, b in endpoints(root, h):
            c = (58*pow(2, 2*r, a*modulus)-b*b)//a
            states.append((a, b % modulus, c % modulus, (2*b//a) % modulus))
        products.extend(transport(r, h, root, modulus))
        totals.extend(signed_totals(r, h, root, modulus))
    return root, states, products, totals


def collision():
    prime_r, composite_r = 45, 1_359_129
    prime = 1+(29 << (2*prime_r+3))
    assert pow(3, (prime-1)//2, prime) == prime-1 and fmpz(prime).is_prime()
    divisor = 3_527
    assert fmpz(divisor).is_prime()
    assert (1+29*pow(2, 2*composite_r+3, divisor)) % divisor == 0
    wheel = fmpz.primorial_ui(divisor-1)
    for r in (prime_r, composite_r):
        assert (1+(fmpz(29) << (2*r+3))).gcd(wheel) == 1
    assert centered(prime_r, 1, 1 << 87) == centered(composite_r, 1, 1 << 87)
    assert centered(prime_r, 29, 1 << 87) == centered(composite_r, 29, 1 << 87)
    sig = signature(prime_r, 16)
    assert sig == signature(composite_r, 16)
    print("Prime, composite divisor, joint signature", prime, divisor, sig)


def main():
    ctx.threads = 1
    start = process_time()
    check_seeds()
    check_symbols()
    check_paths()
    collision()
    r = (EXPONENT-3)//2
    for h in (1, 29):
        print("Centered target", h, centered(r, h, 1 << 64), centered(r, h, 1_000_000_007))
    print("CPU seconds", round(process_time()-start, 4))


if __name__ == "__main__":
    main()
