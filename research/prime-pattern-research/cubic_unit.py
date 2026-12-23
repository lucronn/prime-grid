"""Cubic unit parity, anchor challenges and independent finite controls."""

from collections import Counter
from itertools import product
from math import gcd, isqrt
from random import Random

from binary_rank import timed
from character import jacobi
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


def local_bit(parts, c, primitive=False):
    """Factor-assisted reference only."""
    for p, e in parts:
        if p % 3 != 1 or c % p == 0 or (primitive and e % 3 == 0):
            return False
        if pow(c, (p-1)//3, p) == 1:
            return False
    return True


def complete_controls():
    totals = Counter()
    primes = primes_through(16)
    for n in range(3, 256, 2):
        parts = factor(n, primes)
        cubes = [x**3 % n for x in range(n)]
        symbols = [jacobi(x, n) for x in range(n)]
        units = [int(gcd(x, n) == 1) for x in range(n)]
        squares = Counter(x*x % n for x in range(n)) if parts == [(n, 1)] else None
        bits = []
        for c in range(n):
            bit = sum(units[x-c] for x in cubes) % 2
            trace = -sum(symbols[x-c] for x in cubes)
            assert bit == trace % 2 == local_bit(parts, c)
            if squares and n > 3 and c:
                points = 1+sum(squares[(x-c) % n] for x in cubes)
                assert trace == n+1-points
                totals["elliptic traces"] += 1
            bits.append(bit)
            totals["all"] += 1
            totals["ones"] += bit
            totals["nonunits"] += gcd(c, n) > 1
        if n % 24 != 7 or n >= 128:
            continue
        for a in range(n):
            if not bits[a]:
                continue
            good = 0
            for b in range(n):
                word = [bits[b], bits[a*b % n], bits[a*a*b % n]]
                passed = sum(word) == 2
                assert sum(word) < 3
                assert passed == (all(word[:2]) if word[0] == word[1] else bool(word[2]))
                good += passed
                totals["direct triples"] += 1
            assert good*3**(len(parts)-1) == sum(units)
    print("complete controls", dict(totals))


def ternary():
    counts = Counter()
    for size in range(1, 7):
        # Divide each local coordinate by its own nonzero anchor label.
        good = 0
        for vector in product(range(3), repeat=size):
            bits = [all((i+j) % 3 != 0 for i in vector) for j in range(3)]
            passed = sum(bits) == 2
            assert passed == (len(set(vector)) == 1)
            assert (bits[0] if bits[0] == bits[1] else bits[2]) == passed
            good += passed
            counts["cases"] += 1
            counts["short"] += bits[0] == bits[1]
        assert good == 3
    print("ternary controls", dict(counts))


def select(n, words, query, counts, adjust_zero=True):
    """Apply the anchor and twist decision rule to any proposed parity evaluator."""
    for word in words[:8]:
        anchor = word % n
        if query(anchor):
            break
    else:
        counts["no anchor"] += 1
        return False
    for word in words[8:]:
        b = word % n
        if adjust_zero and b == 0:
            counts["zero corrections"] += 1
            b = 1
        first = query(b)
        ab = anchor*b % n
        second = query(ab)
        counts["products"] += 1
        if first == second:
            if not first:
                return False
        else:
            counts["products"] += 1
            if not query(anchor*ab % n):
                return False
    return True


def screen(n, parts, words, method, counts):
    def query(value):
        counts["queries"] += 1
        return local_bit(parts, value, method != "cubic")

    return select(n, words, query, counts, adjust_zero=method == "adjusted")


def compare():
    costs = Counter()
    with timed(costs, "common"):
        candidates = {}
        for n in (7, 9, 11):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        base = primes_through(64)
        pool = [v for v in candidates if all(v % p for p in base)]
    with timed(costs, "labels"):
        primes = primes_through(isqrt(max(pool)))
        positive = [v for v in pool if factor(v, primes) == [(v, 1)]]
    kept = {"uniform": pool}
    with timed(costs, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        kept["TF997"] = [v for v in pool if all(v == p or v % p for p in extra)]
    for name in ("cubic", "primitive", "adjusted"):
        counts = Counter()
        with timed(costs, name):
            rng = Random(20261216)
            words = [rng.getrandbits(192) for _ in range(28)]
            primes = primes_through(isqrt(max(pool)))
            kept[name] = [v for v in pool if screen(v, factor(v, primes), words, name, counts)]
        print(name, dict(counts))
    for name, selected in kept.items():
        with timed(costs, name):
            found = [v for v in selected if prove(*candidates[v])]
            assert all(replay(*candidates[v]) for v in found)
        assert found == [v for v in positive if v in selected]
        recall = len(found)/len(positive)
        print(name, "tests, proofs, recall, lift, misses, ms", len(selected), len(found),
              recall, recall*len(pool)/len(selected), sorted(set(positive)-set(found)),
              (costs[name]+costs["common"])*1000)
    print("labels ms", costs["labels"]*1000)


if __name__ == "__main__":
    complete_controls()
    ternary()
    compare()

