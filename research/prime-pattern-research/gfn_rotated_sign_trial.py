"""Check early Jacobi products against proved generalized Fermat controls."""

from collections import Counter
from dataclasses import dataclass
from math import prod

from flint import fmpz
from gmpy2 import gcd, jacobi, mpz, powmod

from gfn_conjugate_spin import small_prime_proof
from gfn_early_sign import expected
from structure import primes_through


@dataclass(frozen=True)
class Control:
    n: int
    base: int
    depth: int
    prime: bool


def select():
    small = prod(primes_through(257))
    natural = []
    extra = []
    for j in (5, 6, 7):
        for shift in (1, 2, 3, 4, 8):
            lost = max(0, 3 - shift)
            survivors = positives = 0
            for d in range(1, 4096, 2):
                if d % 3 == 0:
                    continue
                b = d << shift
                n = b**(1 << (j-1)) + 1
                if gcd(n, small) != 1:
                    continue
                survivors += 1
                assert n % 12 == 5
                if survivors > 96 and powmod(3, (n-1)//2, n) != n-1:
                    continue
                prime = bool(fmpz(n).is_prime())
                if prime:
                    positives += 1
                control = Control(n, b**(1 << lost), j-lost, prime)
                if survivors <= 96:
                    natural.append(control)
                elif prime:
                    extra.append(control)
                if survivors >= 96 and positives >= 12:
                    break
            assert survivors >= 96
    return natural, extra


def sign_product(n, value, rotation, count):
    result = 1
    for _ in range(count):
        result *= jacobi(1-value, n)
        value = value*rotation % n
    return result


def evaluate(control, work):
    n = mpz(control.n)
    j = control.depth
    order = 1 << j
    assert control.base**(order//2) == n-1
    root = mpz(expected(control.base, control.n, j-1))
    assert powmod(root, order//2, n) == n-1
    assert jacobi(1-root, n) == 1

    # Check the degree threshold with a nonconstant anchor.
    k = 2*order**2
    degree = 2*order - 1
    assert order*degree == k-order
    assert (n-1) % (2*order*k) == 0
    y = powmod(3, (n-1)//(order*k), n)
    left = sign_product(n, powmod(y, degree, n), root, order)
    assert left == jacobi(1-powmod(y, order*degree, n), n)
    anchor = powmod(y, order, n)
    right = jacobi(1-anchor*powmod(root, -1, n), n)
    reverse = jacobi(1-anchor*root, n)
    matches = left != 0 and left == right
    reversed_match = left != 0 and left == reverse
    work["anchor terms"] += order

    # Reuse the actual chain, including the direct endpoint.
    value = anchor*anchor % n
    for r in range(j, 0, -1):
        count = 1 << r
        step = powmod(root, order//count, n)
        symbol = sign_product(n, value, step, count)
        if r == j:
            first = symbol
        assert symbol == first
        work["products"] += 1
        work["terms"] += count
        value = value*value % n
    assert value == powmod(3, (n-1)//order, n)
    assert first == jacobi(1-value, n)
    if first == 0:
        assert 1 < gcd(1-value, n) < n
    euler = powmod(3, (n-1)//2, n)
    assert powmod(value, order//2, n) == euler
    if control.prime:
        assert euler == n-1 and value == root
        assert first == 1 and matches and reverse != 0
    return first, left, right, matches, reversed_match, value == root, euler == n-1


def report(name, panel, results):
    primes = {c.n for c in panel if c.prime}
    print(name, "controls, integers, positives, prime integers",
          len(panel), len({c.n for c in panel}), sum(c.prime for c in panel), len(primes))
    for prime in (True, False):
        counts = Counter()
        for control in panel:
            if control.prime != prime:
                continue
            simple, left, right, matches, reverse, exact, euler = results[control]
            counts[simple] += 1
            counts["left zero"] += left == 0
            counts["right zero"] += right == 0
            counts["anchor pass"] += matches
            counts["reverse pass"] += reverse
            counts["both pass"] += simple == 1 and matches
            counts["direct"] += exact
            counts["Euler"] += euler
        print("prime" if prime else "composite", dict(counts))


def main():
    natural, extra = select()
    full = natural + extra
    panels = {}
    for name, rows in (("natural", natural), ("augmented", full)):
        panels[name] = list(dict.fromkeys(rows))
        assert len(panels[name]) == len({(c.n, c.depth) for c in rows})
    verified = set()
    work = Counter()
    results = {}
    for control in panels["augmented"]:
        if control.prime and control.n not in verified:
            assert small_prime_proof(control.n, control.base)
            verified.add(control.n)
        results[control] = evaluate(control, work)
    print("Raw counts", len(natural), len(extra), "independent proofs", len(verified))
    print("Chain audit", dict(work))
    for name, panel in panels.items():
        report(name, panel, results)
    report("natural first N", list({c.n: c for c in reversed(natural)}.values()), results)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    main()
