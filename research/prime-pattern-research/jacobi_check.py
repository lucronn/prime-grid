"""Independent Proth certificate check using inverse interpolation modulo N."""

from math import gcd, isqrt


def divisors(n):
    return [q for q in range(3, isqrt(n) + 1, 2) if n % q == 0]


def interpolate(p, D, k):
    """Lift the binomial prediction without summing any field characters."""
    d = D // 2
    # The order-D root suffices: changing the primitive generator only
    # negates or permutes coefficient positions. D is a power of two.
    u = next(u for u in range(2, p) if pow(u, (p - 1) // 2, p) == p - 1)
    w = pow(u, k, p)
    half = (p - 1) // 2
    needed = {i for j in range(1, d, 2) for i in (k*j, half-k*j)}
    factorial = 1
    table = {}
    for i in range(1, half + 1):
        factorial = factorial * i % p
        if i in needed:
            table[i] = factorial
    # At j>d the surviving binomial has odd t=k*(D-j); its negative
    # sign cancels the multiplicative group sum p-1 = -1 mod p.
    coeffs = [0] * d
    for j in range(d + 1, D, 2):
        t = k * (D - j)
        amplitude = factorial * pow(d * table[t] * table[half - t], -1, p) % p
        phase = pow(w, -j, p)
        for i in range(d):
            coeffs[i] = (coeffs[i] + amplitude) % p
            amplitude = amplitude * phase % p
    return [c if c <= half else c - p for c in coeffs]


def check_norm(coeffs, N):
    """Kronecker substitution with an injective balanced digit interval."""
    assert sum(c*c for c in coeffs) == N
    d = len(coeffs)
    base = 2 * N + 1
    modulus = base**d + 1
    forward = backward = 0
    for i in range(d):
        forward = forward * base + coeffs[-1-i]
        backward = backward * base - coeffs[(i+1) % d]
    # Backward encodes -sum f_{i+1} B^{d-1-i}; restore the constant.
    backward += 2 * coeffs[0]
    assert (forward * backward - N) % modulus == 0
    T = N - 2 * sum(c*c for c in coeffs[1::2])
    return gcd(N, T), T


def split_rank(coeffs, a, p):
    """Insert high-index rows one by one, with distinct leading pivots."""
    basis = {}
    for start in range(0, len(coeffs), a):
        row = [c % p for c in coeffs[start:start+a]]
        for j in range(a-1, -1, -1):
            if row[j] == 0:
                continue
            if j not in basis:
                scale = pow(row[j], -1, p)
                basis[j] = [scale * x % p for x in row]
                break
            row = [(y - row[j] * x) % p for y, x in zip(row, basis[j])]
    return len(basis)


def prime_case(p, D, k):
    d = D // 2
    coeffs = interpolate(p, D, k)
    common, T = check_norm(coeffs, p)
    assert common == 1
    support = sum(c != 0 for c in coeffs)
    assert support > d // 2
    ranks = []
    for i in range(1, d.bit_length()):
        a = 1 << i
        b = d // a
        r = split_rank(coeffs, a, p)
        assert b * (a//2 - r + 1) <= r * (a - r)
        ranks.append(r)
    return p, T, support, ranks


def extension_case(q):
    # q = 3 mod 4. Model F_(q^2) as a+bi with i^2=-1. The norm to
    # F_q detects squares. A nonsquare supplies the full 2-power order,
    # but we also check that the orbit spans the entire group.
    D = 2 * (q + 1)
    d = q + 1
    squares = {i*i % q for i in range(q)}
    for v in range(1, q):
        if (1 + v*v) % q in squares:
            continue
        a, b = 1, 0
        coeffs = [0] * d
        for j in range(q*q - 1):
            norm = ((1-a)**2 + b*b) % q
            if norm:
                sign = 1 if norm in squares else -1
                coeffs[j % d] += sign if j % D < d else -sign
            a, b = (a - b*v) % q, (a*v + b) % q
            if (a, b) == (1, 0):
                break
        if j == q*q - 2:
            common, T = check_norm(coeffs, q*q)
            assert common == 1
            return q*q, T
    raise AssertionError("no primitive element of the requested form")


def carry_orbits(D):
    """Check every nondegenerate two-character carry mask at square D."""
    side = isqrt(D)
    assert side * side == D
    mixed = 0
    for c in range(1, D - 1):
        def zero(j):
            return j + c*j % D < D

        start = next((j for j in range(1, D//2, 2)
                      if zero(j) != zero(j + D//2)), None)
        if start is None:
            continue  # T would vanish modulo N
        mixed += 1
        for s in range(1, side + 1):
            v = (c*s + D//2) % D - D//2
            if abs(v) <= side:
                break
        else:
            raise AssertionError("Dirichlet bound failed")
        step = 2*s
        length = D // gcd(step, D)
        orbit = [(start + i*step) % D for i in range(length)]
        flips = [i for i, j in enumerate(orbit) if zero(j) != zero(orbit[i-1])]
        wrap_sum = step + abs(2*v) + abs(step + 2*v)
        assert 0 < len(flips)*D <= length * wrap_sum <= 8*side*length
        gaps = [right - left for left, right in zip(flips, flips[1:] + [flips[0] + length])]
        assert max(gaps)*8 >= side
        assert all(zero(j) != zero(D-j) for j in orbit)
    return mixed


def main():
    composites = checked = 0
    product_only = None
    for m in range(5, 11):
        D = 1 << m
        d = D // 2
        primes = []
        for k in range(d + 1, D, 2):
            N = k * D + 1
            small = divisors(N)
            if not small:
                primes.append((N, D, k))
                continue
            composites += 1
            for q in small:
                # This also checks composite divisors, a stronger purely
                # group-theoretic statement than required by Frobenius.
                assert any(pow(q, 1 << j, D) == 1+d for j in range(m))
                checked += 1
            if product_only is None:
                for a in range(1, isqrt(N) + 1):
                    b = isqrt(N - a*a)
                    if b and a*a + b*b == N:
                        coeffs = [0] * d
                        coeffs[0], coeffs[d//2] = a, b
                        assert check_norm(coeffs, N)[0] == N
                        product_only = N, a, b
                        break
        print(m, prime_case(*primes[0]), prime_case(*primes[-1]))
    assert product_only
    print("Composites, divisors, product alone:", composites, checked, product_only)
    print("Out-of-range squares and T:", [extension_case(q) for q in (31, 127)])
    print("Mixed carry masks:", [carry_orbits(1 << m) for m in (6, 8, 10)])


if __name__ == "__main__":
    main()
