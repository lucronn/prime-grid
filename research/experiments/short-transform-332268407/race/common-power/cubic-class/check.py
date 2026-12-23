"""Genus and quartic-symbol checks for N = X^2 - X + 1."""
from collections import Counter
from math import isqrt
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent


def factors(n):
    primes = []
    d = 3
    while d * d <= n:
        if n % d == 0:
            primes.append(d)
            n //= d
            assert n % d, "examples should be squarefree"
        d += 2
    if n > 1:
        primes.append(n)
    return primes


def cycle(x, v, h):
    n = x * x - x + 1
    p, q = x - 1, x
    index = 0
    seen = set()
    while True:
        if p == x - 1:
            seen.add(q)
        p = (x - 1 + p) // q * q - p
        q, rem = divmod(n - p * p, q)
        assert not rem
        index += 1
        if p == x - 1 and q == x:
            break
    assert v**h in seen
    return dict(period=index, principal_v=v in seen, principal_half=v**(h // 2) in seen)


def prepare(bound):
    result = []
    for r in range(3, bound + 1, 2):
        if all(r % p for p in range(3, isqrt(r) + 1, 2)):
            roots = {j * j % r: j for j in range(1, (r + 1) // 2)}
            result.append((r, roots))
    return result


def gaussian_symbol(y, a, r, roots):
    """(y + ia / r)_4 in the Gaussian integers, for split N mod r."""
    if r % 4 == 1:
        i = roots[r - 1]
        ratio = (y + i * a) * pow(y - i * a, -1, r) % r
        value = pow(ratio, (r - 1) // 4, r)
    else:
        # Gaussian multiplication in F_(r²).
        u, w = 1, 0
        for digit in bin((r * r - 1) // 4)[2:]:
            u, w = (u * u - w * w) % r, 2 * u * w % r
            if digit == "1":
                u, w = (u * y - w * a) % r, (u * a + w * y) % r
        assert w == 0
        value = u
    assert value in (1, r - 1)
    return 1 if value == 1 else -1


def direct_symbol(r, y, a, divisors):
    # (r / (y + ia))_4 by reducing separately at each Gaussian prime.
    exponent = 0
    for q in divisors:
        i = -y * pow(a, -1, q) % q
        assert i * i % q == q - 1
        value = pow(r, (q - 1) // 4, q)
        exponent += (1, i, q - 1, q - i).index(value)
    assert exponent % 2 == 0
    return (-1)**(exponent // 2)


def compare(y, r, roots, divisors=None):
    a = y * y - 1
    n = (a * a + y * y) % r
    if not n:
        return "ramified"
    if n not in roots:
        # The norm of N + a sqrt(N) is N y². At y=0 mod r, N=1 splits.
        assert pow(n * y * y, (r - 1) // 2, r) == r - 1
        return "inert"
    quartic = gaussian_symbol(y, a, r, roots)
    if divisors:
        assert direct_symbol(r, y, a, divisors) == quartic
    branches = {(n + a * sign * roots[n]) % r for sign in (1, -1)} - {0}
    assert branches
    for value in branches:
        assert pow(value, (r - 1) // 2, r) == quartic % r
    return "split_plus" if quartic == 1 else "split_minus"


def controls(aux):
    examples = []
    counts = Counter()
    for ell, h, v in [(2, 4, 5), (2, 4, 7), (4, 4, 5), (6, 4, 5), (2, 2, 221)]:
        x = 3**ell * v**h
        y = isqrt(x)
        n = x * x - x + 1
        divisors = factors(n)
        bad = [q for q in divisors if pow(v, (q - 1) // 2, q) != 1]
        info = cycle(x, v, h)
        assert not (len(bad) % 2)
        if bad:
            assert not info["principal_v"]
        for r, roots in aux:
            counts[compare(y, r, roots, divisors)] += 1
        predicted = 1 if v % 8 in (1, 7) else -1
        actual = pow(v, (n - 1) // 4, n)
        assert len(divisors) > 1 or actual == predicted % n
        examples.append(dict(ell=ell, h=h, v=v, x=x, n=n, divisors=divisors,
                             nonresidue_at=bad, euler_prediction=predicted,
                             euler_residue=actual, **info))
    return dict(examples=examples, counts=dict(counts))


def full_size(aux):
    screen = json.loads((HERE.parent / "leading-sparse" / "result.json").read_bytes())["screen"]
    rejected = {w for w, _ in screen["eliminated_with_divisor"]}
    survivors = [w for w in range(screen["w_first"], screen["w_last"] + 1, screen["w_step"])
                 if w not in rejected]
    counts = Counter()
    for r, roots in aux:
        multiplier = pow(3, screen["D"] * screen["t"] // 2, r)
        for w in survivors:
            y = multiplier * pow(w, screen["D"], r) % r
            counts[compare(y, r, roots)] += 1
    assert len(survivors) == 94 and not counts["ramified"]
    return dict(inputs=len(survivors), auxiliary_primes=len(aux), counts=dict(counts))


if __name__ == "__main__":
    auxiliary = prepare(2000)
    report = dict(controls=controls(auxiliary), full_size=full_size(auxiliary))
    path = Path(__file__).with_name("result.json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(report, out, indent=2)
            out.write("\n")
    assert report == json.loads(path.read_bytes())
    print(report)
