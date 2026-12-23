"""Mod-nine unit counts, weighted cubic labels and a shared first-pivot check."""

from collections import Counter
from itertools import product
from math import gcd, isqrt
from random import Random

import numpy as np

from binary_rank import timed
from cubic_resolvent import compressed, global_code, jacobi, local
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


def scaled_count(n, count):
    residue = (1-count*pow(n, -1, 9)) % 9
    assert residue % 3 == 0
    return residue//3


def direct():
    counts = Counter()
    primes = primes_through(16)
    for n in range(5, 256, 2):
        if n % 3 == 0:
            continue
        parts = factor(n, primes)
        simple = [int(gcd(x, n) == 1) for x in range(n)]
        cubic = [(x**3-3*x) % n for x in range(n)]
        auxiliary = [simple[(x**3-x) % n] for x in range(n)]
        for t in range(n):
            z = (1+t, 2*t)
            den = 1+3*t*t
            counts["all"] += 1
            if gcd(t*den, n) != 1:
                counts["bad"] += 1
                continue
            h = 2*(1-3*t*t)*pow(den, -1, n) % n
            label = jacobi(z, n)
            assert label == global_code(z, parts)
            local_sum = multiplicative = 0
            for p, e in parts:
                j = local(z, p)
                local_sum += p*(1-j*j)
                multiplicative += p*(2-j*j)
                counts["repeated"] += e > 1
                if n % 24 == 7:
                    # X=2, so rescale t to 2t in X+t sqrt(-3).
                    assert compressed(3, (n+1)//8, 2*t)[0] == label
            units = [simple[v-h] for v in cubic]
            score = scaled_count(n, sum(units))
            assert score == local_sum % 3
            prime = parts == [(n, 1)]
            # The extended grid includes primes congruent to -1 modulo three.
            accepted = score == n*(1-label**2) % 3
            assert accepted or not prime
            counts["regular"] += 1
            counts["first prime"] += prime
            counts["first composite pass"] += accepted and not prime
            if gcd(1-3*t*t, n) != 1:
                counts["overlap"] += 1
                continue
            alt = scaled_count(n, sum(x*y for x, y in zip(units, auxiliary)))
            assert alt == multiplicative % 3
            assert alt or not prime
            counts["second prime"] += prime
            counts["second composite pass"] += bool(alt) and not prime
    print("literal checks", dict(counts))


def ternary():
    counts = Counter()
    for r in (2, 3, 4):
        vectors = list(product(range(3), repeat=r))
        for signs in product((1, -1), repeat=r):
            scores = [sum(s*(1-j*j) for s, j in zip(signs, v)) % 3 for v in vectors]
            combined = Counter((x+sum(signs)) % 3 for x in scores)
            if r == 2:
                assert 9*combined[0] >= 4*len(vectors)
            if r == 3:
                assert min(combined.values()) >= 6 and len(combined) == 3
            for e in product(range(6), repeat=r):
                if sum(v for v, sign in zip(e, signs) if sign == -1) % 2:
                    continue
                # Kernel vectors satisfy x = diag(signs) e (e^T x).
                singular = sum(sign*v*v for sign, v in zip(signs, e)) % 3 == 1
                kernel = hits = 0
                for v, score in zip(vectors, scores):
                    total = sum(a*b for a, b in zip(v, e)) % 3
                    kernel += all((s*j-a*total) % 3 == 0 for s, j, a in zip(signs, v, e))
                    hits += score == (1-total*total) % 3
                assert kernel == (3 if singular else 1)
                assert 3*hits <= 2*len(vectors)
                if e == (1, 1):
                    assert hits == (2 if signs == (1, 1) else 3)
                counts["patterns"] += 1
                counts["labels"] += len(vectors)
                counts["rank loss"] += singular
    # Fixing every other label leaves a nonzero quadratic part in two variables.
    for s, t, a, b, remaining, constant in product((1, -1), (1, -1), *([range(3)]*4)):
        accepted = sum((s*x*x+t*y*y-(a*x+b*y+remaining)**2+constant) % 3 == 0
                       for x, y in product(range(3), repeat=2))
        assert accepted <= 6
        counts["slices"] += 1
    print("ternary masks", dict(counts))


def unit_arrays(n):
    x = np.arange(n, dtype=np.int64)
    units = np.gcd(x, n) == 1
    cubic = (x**3-3*x) % n
    disjoint = units[(x**3-x) % n]
    return units, cubic, disjoint


def screen(n, words, rule, mode, primes, counts, correct=False):
    if mode == "literal":
        units, cubic, disjoint = unit_arrays(n)
    if mode == "local":
        parts = factor(n, primes)
    for word in words:
        counts["draws"] += 1
        t = word % n
        c = 1+3*t*t
        guard = t*c if rule == "joint" else t*c*(2-c)
        common = gcd(guard, n)
        if common != 1:
            counts["proper gcd" if common < n else "full gcd"] += 1
            if correct and common == n:
                continue
            return False
        if rule == "gcd":
            continue
        counts["counts"] += 1
        if mode == "literal":
            h = 2*(2-c)*pow(c, -1, n) % n
            usable = units[cubic-h]
            if rule == "disjoint":
                usable &= disjoint
            score = scaled_count(n, int(np.count_nonzero(usable)))
        else:
            offset = 1 if rule == "joint" else 2
            score = sum(p*(offset-local((1+t, 2*t), p)**2) for p, _ in parts) % 3
        if rule == "joint":
            accepted = score == (1-jacobi((1+t, 2*t), n)**2) % 3
        else:
            accepted = score != 0
        if not accepted:
            return False
    return True


def compare(correct=False):
    costs = Counter()
    with timed(costs, "common"):
        candidates = {}
        for n in (7, 9, 11):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        trial = primes_through(64)
        pool = [x for x in candidates if all(x % p for p in trial)]
    with timed(costs, "labels"):
        labels = {x: factor(x, primes_through(isqrt(x))) for x in pool}
        positives = [x for x in pool if labels[x] == [(x, 1)]]
    kept = {"uniform": pool}
    with timed(costs, "TF997"):
        deeper = [p for p in primes_through(997) if p > 64]
        kept["TF997"] = [x for x in pool if all(x == p or x % p for p in deeper)]
    for rule, mode in (("gcd", "only"), *product(("joint", "disjoint"), ("local", "literal"))):
        name = rule+"-"+mode
        counts = Counter()
        with timed(costs, name):
            rng = Random(20261216)
            words = [rng.getrandbits(192) for _ in range(56 if rule == "joint" else 96)]
            primes = primes_through(isqrt(max(pool))) if mode == "local" else None
            kept[name] = [x for x in pool if screen(x, words, rule, mode, primes, counts, correct)]
        if mode == "literal":
            assert kept[name] == kept[rule+"-local"]
        print(name, dict(counts))
    for name, selected in kept.items():
        with timed(costs, name):
            found = [x for x in selected if prove(*candidates[x])]
            assert all(replay(*candidates[x]) for x in found)
        assert found == [x for x in selected if x in positives]
        recall = len(found)/len(positives)
        print(name, len(selected), len(found), "recall, lift, ms", recall,
              recall*len(pool)/len(selected) if selected else None,
              1000*(costs["common"]+costs[name]), sorted(set(positives)-set(found)))
    print("labels ms", 1000*costs["labels"])


if __name__ == "__main__":
    direct()
    ternary()
    compare()
