"""Replay paired Gaussian Euler checks on small inputs, using python-flint as a control."""

from collections import Counter

from flint import fmpz


def multiply(a, b):
    x, y = a
    z, w = b
    return x * z - y * w, x * w + y * z


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def reduce_gaussian(z, modulus):
    """Subtract the nearest Gaussian multiple, rounding both quotient coordinates."""
    x, y = modulus
    norm = x * x + y * y
    a, b = multiply(z, (x, -y))
    q = ((a + norm // 2) // norm, (b + norm // 2) // norm)
    return plus(z, multiply(q, (-x, -y)))


def power(z, exponent, modulus):
    value = z
    for bit in bin(exponent)[3:]:
        value = reduce_gaussian(multiply(value, value), modulus)
        if bit == "1":
            value = reduce_gaussian(multiply(value, z), modulus)
    return value


def paired_test(t, h):
    u = t << h
    assert t % 2 and (t + 1) ** 2 < 2 ** (h + 1) and u % 7 in (2, 5)
    modulus = (1, -2 * u * u)
    selector = (-u, -u)
    b = power((7, 0), u, modulus)
    a = power(b, u, modulus)
    first = multiply(plus(a, (1, 0)), plus(b, (1, 0)))
    second = multiply(plus(a, (-1, 0)), plus(b, (-1, 0)))
    endpoint = reduce_gaussian(plus(first, multiply(selector, second)), modulus)
    results = []
    for sign in (-1, 1):
        divisor = (1 + sign * u, sign * u)
        n = 1 + 2 * u * (u + sign)
        passed = reduce_gaussian(endpoint, divisor) == (0, 0)
        assert passed == (pow(7, (n - 1) // 2, n) == n - 1)
        assert passed == bool(fmpz(n).is_prime())
        results.append(passed)
    assert (endpoint == (0, 0)) == all(results)
    return tuple(results)


def main():
    counts = Counter()
    for h in range(5, 43):
        for t in range(5, 2000, 10):
            if (t + 1) ** 2 >= 2 ** (h + 1):
                break
            if (t << h) % 7 in (2, 5):
                counts[paired_test(t, h)] += 1
    assert counts == {(False, False): 1166, (False, True): 124,
                      (True, False): 89, (True, True): 15}
    print("Paired outcomes (-,+)", counts)
    h = 166_096_405
    assert pow(2, h, 7) == 2
    assert 2 ** 28_738 > 10 ** 8_651
    assert (2 * h + 1) * 8_651 > 100_000_000 * 28_738
    assert (55 + 70 * 1_249_999 + 1) ** 2 < 2 ** 54
    print("Prize-size threshold checked by integer inequalities only")


if __name__ == "__main__":
    main()
