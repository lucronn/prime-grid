"""Independent small replay of the triangular sampling and Fourier bounds."""
from collections import Counter
from math import cos, fsum, gcd, isqrt, lcm, pi, sin


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def sinc(x):
    return sin(pi*x)/(pi*x) if x else 1.0


def triangular_weights(q):
    weights = Counter(abs(u-v) for u in range(q) for v in range(q) if u != v)
    assert all(weights[t] == 2*(q-t) for t in range(1, q))
    return weights


def check_blocks(n, is_prime, q, exponent, theta_num, weights, counts):
    """Use two separate modular powers for the true and predicted blocks."""
    power = pow(3, exponent, n*q)
    c = (pow(3, exponent, q) + 1) * pow(n, -1, q) % q
    assert c and n > q*243
    for radix in (27, 81, 243):
        depth = (radix-1)//2
        for t in weights:
            actual = radix * (t*power % (n*q)) // (n*q)
            predicted = radix * (t*c % q) // q
            counts["blocks"] += 1
            if is_prime:
                assert actual == predicted
            elif actual == predicted:
                gap = min(t*theta_num % n, -t*theta_num % n)
                assert gap*(radix-1) < n
                phase = gap/n
                assert (sinc(depth*phase)/sinc(phase))**2 >= 4/pi**2 - 1e-14
                counts["composite matches"] += 1


def check_frequency(n, r, q, b, theta_num, weights):
    # Center b*theta modulo one. Its representative is j/n.
    j = (b*theta_num + n//2) % n - n//2
    k, remainder = divmod(b*r - q*j, n)
    assert remainder == 0 and b*r - k*n == q*j != 0 and 2*abs(j) < n
    offset = q*j/n
    square = (sinc(offset)/sinc(offset/q))**2
    direct = fsum(weight*cos(2*pi*(t*j % n)/n) for t, weight in weights.items())
    conditional = direct/(q*(q-1))
    assert abs(conditional - (q*square-1)/(q-1)) < 1e-12
    assert square <= (pi/2)**2*sinc(offset)**2 + 1e-14
    assert square <= sinc(offset)**2 + 1/q**2 + 1e-14
    return square


def replay():
    m = 16
    labels = range(1, 85, 6)
    exponent = lcm(*labels) << (m-1)
    draws = {q: triangular_weights(q) for q in range(128, 256) if prime(q)}
    assert len(draws) == 23
    counts = Counter()
    for h in labels:
        n = 1 + (h << m)
        is_prime = prime(n)
        r = (pow(3, exponent, n) + 1) % n
        assert gcd(r, n) == (n if is_prime else 1)
        counts["primes" if is_prime else "composites"] += 1
        totals = Counter()
        for q, weights in draws.items():
            if n % q == 0:
                assert not is_prime
                continue
            theta_num = r*pow(q, -1, n) % n
            check_blocks(n, is_prime, q, exponent, theta_num, weights, counts)
            if is_prime:
                continue
            for b in range(1, 121):
                totals[b] += check_frequency(n, r, q, b, theta_num, weights)
                counts["frequencies"] += 1
        if not is_prime:
            # Every relevant |br-kn| is below 128n, with each q at least 2^7.
            limit = ((128*n).bit_length()-1)//7
            assert max(totals.values()) <= limit + len(draws)/128**2
    assert counts == {"primes": 3, "composites": 11, "blocks": 180288,
                      "composite matches": 2467, "frequencies": 30000}
    print(dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    replay()
