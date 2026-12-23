"""Count sparse labels and replay the exact binary shift at smaller sizes."""
from math import gcd, isqrt, lcm

from flint import fmpz


def count_labels(primes, cap):
    """Each nonempty squarefree product has 2^(omega-1) positive slopes."""
    def visit(start, product, weight):
        count = weight if product % 8 == 5 else 0
        for index in range(start, len(primes)):
            new_product = product * primes[index]
            if new_product >= cap:
                break
            count += visit(index + 1, new_product, 2 * weight)
        return count

    return visit(0, 1, 1) // 2


def full_count():
    r = 83_108_025
    primes = [p for p in range(5, 50_001, 4)
              if all(p % d for d in range(3, isqrt(p) + 1, 2))
              and pow(2, 2 * r, p) == p - 1]
    count = count_labels(primes, 1 << 42)
    print("Available primes and distinct labels:", len(primes), count)
    assert (len(primes), count) == (82, 8_131_598)


def power_pair(u, s, exponent, n):
    """Represent (u + 2is)^exponent as P + 2is Q modulo n."""
    real, coeff = 1, 0
    scale = 4 * s * s
    for digit in bin(exponent)[2:]:
        real, coeff = ((real * real - scale * coeff * coeff) % n,
                       (2 * real * coeff) % n)
        if digit == "1":
            real, coeff = ((u * real - scale * coeff) % n,
                           (u * coeff + real) % n)
    return real, coeff


def controls():
    total = primes = 0
    for r in (45, 63, 75, 105, 135, 165, 225):
        m = 2 * r + 2
        w = (1 << (m - 2)) + 1
        t = 1 << (m - 1)
        pairs = [(u, s) for u in range(1, 256, 2) for s in range(1, 128, 2)
                 if gcd(u, s) == 1 and w % (u * u + 4 * s * s) == 0]
        common = lcm(*(u for u, s in pairs))
        exponent = (common * common * w) << (m - 2)
        d, b = divmod(exponent, m - 1)
        for u, s in pairs:
            denominator = u * u + 4 * s * s
            n = 1 + (u * u * (w // denominator) << m)
            assert n * denominator == u * u * (t + 1)**2 + 4 * s * s
            real, coeff = power_pair(u, s, d, n)
            shifted = pow(-u, -d, n) * (real - u * (t + 1) * coeff) * (1 << b) % n
            assert shifted == pow(2, exponent, n)
            prime = bool(fmpz(n).is_prime())
            assert gcd(shifted + 1, n) == (n if prime else 1)
            total += 1
            primes += prime
    print("Transfers, primes, composites:", total, primes, total - primes)
    assert (total, primes) == (604, 5)


if __name__ == "__main__":
    full_count()
    controls()
