"""Independent small-prime audit of the shift-48 high-bin order clip."""

from collections import defaultdict
from math import gcd, isqrt


TOP = 90_999_999 << 5
BOTTOM = TOP-20_000
J = 55_532_140
HEIGHT = 333_192_839
ORDER = 1 << 22


def upper_base(d):
    """Enclose (2^48 d)^(2^21) from above with a 64-bit mantissa."""
    exponent = 80
    mantissa = d << 32
    for _ in range(21):
        assert 1 << 63 <= mantissa <= 1 << 64
        mantissa *= mantissa
        shift = int(mantissa < 1 << 127)
        exponent = 2*exponent-shift
        mantissa = -(-mantissa >> (64-shift))
    return mantissa, exponent-64


def inventory():
    top_m, top_e = upper_base(TOP)
    assert top_m**2 < 1 << (HEIGHT-2*top_e)
    low_m, low_e = upper_base(BOTTOM)
    assert low_m < (ORDER-1) << (3*(J-12)-2-low_e)
    # The area bound lets us use a single left coordinate per right row.
    values = []
    for b in range(41810, 50591):
        if gcd(b, 6) != 1:
            continue
        a = TOP//b
        assert (a-1)*b <= BOTTOM
        if 52450 <= a <= 63550 and gcd(a, 6) == 1 and a*b > BOTTOM:
            values.append(a*b)
    rows = sorted(set(values))
    assert (len(values), len(rows), rows[0], rows[-1]) == (215, 206, 2911980071, 2911999925)
    print("Omitted and top dyadic upper pairs", (low_m, low_e), (top_m, top_e))
    print("Axis representations, distinct products, first, last", len(values), len(rows),
          rows[0], rows[-1])
    return rows


def allowed_prime(rows, p):
    """For each X image, compute w from z, then transpose to a D mask."""
    classes = defaultdict(int)
    for i, d in enumerate(rows):
        classes[pow(d << 48, 1 << 21, p)] |= 1 << i
    images = [0]*p
    for z in range(p):
        norm = (z*z+1) % p
        if norm == 0:
            continue
        inverse = pow(norm, -2, p)
        slope, offset = (z*z-1)*inverse % p, -2*z*inverse % p
        for x, mask in classes.items():
            images[(x*slope+offset) % p] |= mask
    if p <= 31:
        # Recover both coordinates of (1+iX)/(z+i)^2 by direct enumeration.
        for x, mask in classes.items():
            direct = set()
            for z in range(p):
                a, b = (z*z-1) % p, 2*z % p
                if (a*a+b*b) % p == 0:
                    continue
                for real in range(p):
                    for imaginary in range(p):
                        if (a*real-b*imaginary) % p == 1 and (b*real+a*imaginary) % p == x:
                            direct.add(imaginary)
            assert direct == {w for w in range(p) if images[w] & mask}
    return images


def powers(primes, v):
    adjusted = []
    for p, entries in primes:
        shift = pow(2, 3*v-2, p)
        adjusted.append((p, [entries[(w*shift) % p] for w in range(p)]))
    return adjusted


def coverage(rows, primes, j):
    v = J-j
    max_product = isqrt((1 << (HEIGHT-6*v+4))-1)
    assert max_product == isqrt((1 << (6*j+3))-1)
    if j <= 6:
        assert max_product < ORDER-1
        return
    assert isqrt(max_product) < ORDER//2
    t_max = isqrt(max_product//(ORDER-isqrt(max_product)))
    gates = powers(primes, v)
    all_rows = (1 << len(rows))-1
    pairs = passed = checks = longest = 0
    for t in range(1, t_max+1, 2):
        bound = max_product//(t*t)
        # A multiple of t may disable an otherwise decisive local check.
        eligible = [(p, masks) for p, masks in gates if t % p]
        for residue in (-t, t):
            for magnitude in range(ORDER+residue, bound+1, ORDER):
                for d in (magnitude, -magnitude):
                    pairs += 1
                    key = d*t*t
                    accepted = all_rows
                    for p, masks in eligible:
                        checks += 1
                        accepted &= masks[key % p]
                        if not accepted:
                            longest = max(longest, p)
                            break
                    if accepted:
                        passed += accepted.bit_count()
                        if passed <= 4:
                            i = (accepted & -accepted).bit_length()-1
                            print("Surviving j, d, t, D", j, d, t, rows[i])
    assert pairs == sum(2*((max_product//(t*t)+t)//ORDER
                           +(max_product//(t*t)-t)//ORDER)
                        for t in range(1, t_max+1, 2))
    print("j, signed pairs, checks, final needed prime, surviving tuples",
          j, pairs, checks, longest, passed)
    assert not passed
    assert pairs == (4, 48, 420, 3492, 28364, 228052)[j-7]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable audit checks")
    rows = inventory()
    primes = [(p, allowed_prime(rows, p)) for p in range(3, 402, 2)
              if all(p % d for d in range(3, isqrt(p)+1, 2))]
    assert len(primes) == 78
    for j in range(13):
        coverage(rows, primes, j)
