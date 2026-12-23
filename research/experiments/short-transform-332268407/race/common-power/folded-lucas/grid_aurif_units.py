"""Check quintic character predictions and their cheap joint comparisons."""

from collections import Counter
from math import gcd
from time import process_time

from flint import ctx, fmpz

from grid_aurif_quintic import label


def units(t, n):
    """Images of the cyclotomic units and the chosen generators at the label."""
    r = 5 * t**2 % n
    z = r**2 % n
    s = (1 + 2 * (z + pow(z, 4, n))) % n
    eps = (1 + s) * pow(2, -1, n) % n
    lam = (1 - z) % n
    assert (1 + t * s * z) % n == 0
    assert (t * lam**2 * eps - 1) % n == 0
    assert (s**2 - 5) % n == 0
    return {"z": z, "2": 2, "5": 5, "s": s, "lam": lam, "eps": eps, "t": t}


def prediction(t):
    """Predicted exponents of z, in Z/5."""
    e = (label(t) - 1) // 5
    return {
        "z": e % 5,
        "2": -(t % 2) % 5,
        "5": -2 * e % 5,
        "s": -e % 5,
        "lam": t % 5,
        "eps": -2 * t % 5,
        "t": 0,
    }


def local_exponent(base, root, order, prime):
    """Local power residue symbol, identifying root with a fixed generator."""
    assert (prime - 1) % order == 0
    value = pow(base, (prime - 1) // order, prime)
    return next(j for j in range(order) if pow(root, j, prime) == value)


def check_characters():
    counts = Counter()
    rejections = Counter()
    for t in range(-2048, 2049):
        n = label(t)
        factors = [(int(p), k) for p, k in fmpz(n).factor()]
        predicted = prediction(t)
        totals = dict.fromkeys(predicted, 0)
        for q, multiplicity in factors:
            local = units(t, q)
            for name, base in local.items():
                index = local_exponent(base, local["z"], 5, q)
                totals[name] = (totals[name] + multiplicity * index) % 5
        assert totals == predicted
        if not t:
            continue
        prime = factors == [(n, 1)]
        counts[prime] += 1
        values = units(t, n)
        for name, base in values.items():
            if pow(base, (n - 1) // 5, n) != pow(values["z"], predicted[name], n):
                assert not prime
                rejections[name] += 1
    assert counts == {True: 528, False: 3568}
    assert rejections == {
        "2": 3568, "lam": 3568, "eps": 3568, "5": 3566, "s": 3566, "t": 3566
    }
    print("Signed labels by primality", counts)
    print("Composite rejections using full fifth powers", rejections)


def check_higher(t, generator, length, x, y):
    """Compute local symbols independently at all prime divisors of small labels."""
    n = label(t)
    factors = [(int(p), k) for p, k in fmpz(n).factor()]
    for order in range(2, length + 1):
        if length % order:
            continue
        root = pow(generator, length // order, n)
        total = 0
        for q, multiplicity in factors:
            joint = (
                local_exponent(-1, root, order, q)
                + x * local_exponent(2, root, order, q)
                + y * local_exponent(5, root, order, q)
            )
            assert joint % order == local_exponent(generator, root, order, q)
            total += multiplicity * joint
        assert pow(generator, (n - 1) // order, n) == pow(root, total, n)


def check_joint():
    statuses = Counter()
    small = Counter()
    for a in range(26):
        for b in range(14):
            g = gcd(a, 2 * b + 1)
            x, y = 2 * a // g, (2 * b + 1) // g
            h = 2**x * 5**y
            other = g
            while other % 5 == 0:
                other //= 5
            for sign in (-1, 1):
                t = sign * 2**a * 5**b
                n = label(t)
                if other > 1:
                    assert not fmpz(n).is_prime()
                    statuses["known split"] += 1
                    continue
                e = (n - 1) // 5
                z = pow(5 * t**2, 2, n)
                length = 10 * g
                assert (n - 1) % length == 0
                assert pow(-h, 5 * g, n) == n - 1
                assert pow(-h, 2 * g, n) == z
                assert gcd(z - 1, n) == 1
                chars = prediction(t)
                j = x * chars["2"] + y * chars["5"]
                s = units(t, n)["s"]
                primitive = -sign * 2 ** (a // g) * pow(s, y, n)
                assert primitive % n == pow(h, (5 * g + 1) // 2, n)
                assert pow(z, j, n) == pow(h, e, n) == pow(5 * t**2, (e // g) % 5, n)
                prime = bool(fmpz(n).is_prime())
                statuses["prime" if prime else "composite passed"] += 1
                if abs(t) <= 2048:
                    check_higher(t, -h, length, x, y)
                    small[length, prime] += 1
    assert statuses == {"known split": 124, "prime": 43, "composite passed": 561}
    assert small == {(10, False): 44, (10, True): 12, (50, False): 3, (50, True): 1}
    print("Joint comparison", statuses)
    print("Higher symbol checks by group order and primality", small)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    check_characters()
    check_joint()
    print("CPU seconds", process_time() - start)
