"""Compare the small odd parts of the theta paths with complete coordinate slices."""

from fractions import Fraction
from math import gcd, isqrt
from time import process_time

from flint import fmpz

from proth_eta import COUNT, EXPONENT, MASK, generator, mask_check, special_multipliers
from proth_eta_paths import packed_window, syndrome_check
from proth_eta_split import leading_weights, raw


MAX_U = 3*COUNT-1
FIRST_A = 83_040_000
LAST_A = 83_048_209
B_BITS = 83_056_418
C_BITS = 8_210
PRECISION = B_BITS+C_BITS+64


def inverse_root(bits):
    """Return y with -15 y^2 = 1 mod 2^bits, retaining bits-1 low bits."""
    if bits <= 4:
        return fmpz(1)
    half = (bits+3)//2
    y = inverse_root(half)
    residual = (1+15*y*y) >> half
    correction = (y*residual) & ((fmpz(1) << (bits-half))-1)
    return y + (correction << (half-1))


def square_class_certificate():
    """One 2-adic root and one small rational approximation for all d=15 c^2."""
    assert 2*B_BITS >= EXPONENT-2*FIRST_A+28
    assert 4*C_BITS >= EXPONENT-4*FIRST_A+30
    assert PRECISION+1 <= min(EXPONENT-2*LAST_A, 2*FIRST_A-2)
    modulus = fmpz(1) << PRECISION
    root = (-15*inverse_root(PRECISION+1)) & (modulus-1)
    assert (root*root+15) & (2*modulus-1) == 0
    # Check the branch independently one bit at a time on the low prefix.
    check = 1
    for i in range(3, 513):
        if (check*check+15) >> i & 1:
            check += 1 << (i-1)
    assert (root-check) % (1 << 512) == 0

    # Approximate only the top 2*C_BITS+64 bits. Check the integer witness
    # directly, without assuming that the approximation was optimal.
    top = int(root >> (B_BITS-C_BITS))
    scale = 1 << (PRECISION-B_BITS+C_BITS)
    approx = Fraction(top, scale).limit_denominator(1 << (C_BITS+32))
    p, q = approx.numerator, approx.denominator
    error = abs(q*top-p*scale)
    assert gcd(p, q) == 1 and q >= 1 << C_BITS
    assert (error+2*q) << C_BITS < scale
    # Check the determinant inequality again against the entire root.
    residual = abs(q*root-p*modulus)
    assert (residual << C_BITS) + (fmpz(q) << B_BITS) < modulus
    print("Root bits", PRECISION, "denominator bits", q.bit_length(),
          "truncated residual bits", error.bit_length())


def top_slices():
    """Exact surviving multipliers at the top three nontrivial valuations."""
    assert EXPONENT % 2 == 1
    assert 2*LAST_A < EXPONENT
    assert (4*(LAST_A+1)-2-EXPONENT) >= 29
    result = {}
    for a in range(LAST_A-2, LAST_A+1):
        k = 4*a-2-EXPONENT
        options = set()
        # The bounds on |A| and A=1+2^(2a-1)d give |d|<32 in these slices.
        assert k >= 19 and MAX_U < (32**2-1) << k
        # Use d=7 mod 8 and 3 does not divide A.
        for d in range(-25, 32, 8):
            if d % 3 == 1 or ((d*d-1) << k) > MAX_U:
                continue
            options.add(d)
        assert options == ({-9, -1, 15} if k == 19 else {-1})
        labels = set()
        for d in options:
            if d == 15:
                continue  # excluded by square_class_certificate
            c = isqrt(-d)
            assert c*c == -d
            assert EXPONENT-2*a-1 > B_BITS+1
            u = c**4 << k
            if u <= MAX_U and u % 3 == 2:
                labels.add(u//3)
        assert labels == {(1 << k)//3}
        result[a] = labels
    return result


def small_part_powers(k):
    """Transformed powers for the complete odd parts 1 and 5, 0 <= k <= h-1."""
    return {1 << k, 3 << k, 5 << k} | {(1 << k)+(1 << j) for j in range(k+1)}


def projected_labels(powers, cap):
    """Substitute the odd-square theta series into monomials of weight one or two."""
    labels = set()
    for power in powers:
        lo = power & -power
        hi = power-lo
        assert hi & (hi-1) == 0
        for i in range(1, isqrt(cap//lo)+1, 2):
            base = lo*i*i
            largest = isqrt((cap-base)//hi) if hi else 1
            for j in range(1, largest+1, 2):
                u = base+hi*j*j
                if u % 3 == 2:
                    labels.symmetric_difference_update((u//3,))
    return labels


def duplication(n, h):
    """Record the two powers of each choice independently of leading_weights."""
    states = {(n, 0)}
    for j in range(h):
        new = set()
        for y, total in states:
            for d in range(y//2+1):
                if d & ~y == 0:
                    new.symmetric_difference_update(((y-2*d, total+(d << j)),))
        states = new
    answer = set()
    for y, total in states:
        answer.symmetric_difference_update(
            (w << (2*h))+(total << (h+1)) for w in leading_weights(y)
        )
    return answer


def controls():
    for h in range(1, 9):
        for n in range(1, 16, 2):
            assert duplication(n, h) == leading_weights(n << h)
            leading = sum(4**i for i in range(n.bit_length()) if n >> i & 1)
            assert max(leading_weights(n << h)) == leading << (2*h)
    max_leading = (4**64-1)//3
    last_excluded = 83_048_171
    assert max_leading >> (EXPONENT+2-4*last_excluded) == 2
    assert (LAST_A-3)-last_excluded == 35
    for h in range(3, 10, 2):
        for k in range(1, h, 2):
            m = 2*h+4-k
            powers = set()
            for n in (1, 3, 5):
                for weight in leading_weights(n << h):
                    cost = 16*weight-((n-1) << (h+3))
                    if cost % (1 << m) == 0:
                        powers.symmetric_difference_update((cost >> m,))
            assert powers == small_part_powers(k)

    checked = primes = 0
    # Independently compare the d,b parameterization with the literal circle,
    # and check the parity summed over all a against prime factorization.
    for m in (9, 11, 13, 15, 17):
        for u in range(2, 128, 3):
            number = 1+(u << m)
            points = set()
            for y in range(4, isqrt(number)+1, 4):
                x = isqrt(number-y*y)
                if x*x+y*y == number:
                    points.add((x, y))
            rebuilt = set()
            for a in range(2, (number.bit_length()+1)//2+1):
                if 2*a >= m:
                    b = isqrt((number-1) >> (2*a))
                    if b % 2 and (b*b << (2*a)) == number-1:
                        rebuilt.add((1, b << a))
                    continue
                bound = (isqrt(number)+1) >> (2*a-1)
                for d in range(-bound, bound+1):
                    rhs = (u << (m-2*a))-(d*d << (2*a-2))-d
                    if rhs <= 0 or rhs % 2 == 0:
                        continue
                    b = isqrt(rhs)
                    if b*b == rhs:
                        rebuilt.add((abs(1+(d << (2*a-1))), b << a))
            assert points == rebuilt and len(points) % 2 == raw(m, u)
            prime = bool(fmpz(number).is_prime())
            if prime:
                assert len(points) == 1
            primes += prime
            checked += 1
    print("Duplication polynomials", 64, "small circles", checked, "primes", primes)


def main():
    start = process_time()
    controls()
    square_class_certificate()
    exact = top_slices()
    mask_check()
    excluded = special_multipliers()
    mask = MASK.read_bytes()

    def clean(labels):
        return {t for t in labels-excluded if mask[t//8] >> (t % 8) & 1}

    combined = set()
    full = set()
    for a, labels in exact.items():
        k = 4*a-2-EXPONENT
        partial = projected_labels(small_part_powers(k), MAX_U)
        if k == 27:
            direct = {(1 << k)//3}
            for j in range(k):
                for b in range(3, isqrt((MAX_U-(1 << k)) >> j)+1, 6):
                    direct.add(((1 << k)+(b*b << j))//3)
            assert partial == direct
        print("Valuation", a, "partial", len(partial), "clean", len(clean(partial)),
              "complete multipliers", sorted(3*t+2 for t in labels))
        combined.symmetric_difference_update(partial)
        full.symmetric_difference_update(labels)
    assert len(full) == 3 and not clean(full)
    assert len(combined) == 76_491 and len(clean(combined)) == 6_561
    packed = packed_window(full, generator())
    assert packed == 0xAC1F50CFB4344
    syndrome_check(full, packed)
    print("Three slices, partial labels", len(combined), "clean", len(clean(combined)),
          "complete window", f"{packed:013x}", "complete clean", len(clean(full)))
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    main()
