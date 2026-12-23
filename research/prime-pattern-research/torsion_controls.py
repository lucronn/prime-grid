"""Literal q-torsion, power images and Dickson maps on small complete populations."""

from collections import Counter
from math import gcd, isqrt, prod

from binary_rank import lucas_trace, timed
from inverse_block import certify, fibonacci_replay
from overlap_check import factor
from structure import primes_through
from word_sigma import local_sigma


def recurrence(x, q, n):
    last, value = 2, x
    for _ in range(1, q):
        last, value = value, (x*value-last) % n
    return value


def root_values(n, q):
    return [x for x in range(n) if pow(x, q, n) == 1 % n]


def normalized_image(n, q):
    image = set()
    for x in range(n):
        g = gcd(x, n)
        image.add(g*pow(x//g, q, n//g))
    return image


def square_local(tags, q):
    if len(tags) == 1:
        return -tags[0]**2 % q
    if len(tags) == 2:
        return 2*prod(tags) % q
    return 0


def root_checks():
    stats = Counter()
    primes = primes_through(50)
    for q in (3, 5, 7, 11):
        for n in [*range(1, 512, 2), 819, 1729]:
            parts = factor(n, primes)
            roots = root_values(n, q)
            tags = [e*((p-1)//q) % q for p, e in parts if p % q == 1]
            extra = n % (q*q) == 0
            assert len(roots) == q**(len(tags)+extra)
            ratios = [n//gcd(x-1, n) for x in roots]
            literal = sum((v//q)**2 for v in ratios) % q
            assert literal == (square_local(tags, q)-(extra and not tags)) % q
            for w in (1, 2, 7):
                sigma = local_sigma([(p, e*w*(q-1)) for p, e in parts], q)
                assert sigma == prod(1-w*e for p, e in parts if p % q == 1) % q
                stats["sigma checks"] += 1
                if w == 1:
                    stats["sigma vs root mismatches"] += sigma != len(roots) % q
            stats["root checks"] += 1
            stats["q-square"] += extra
            if n % q == 0:
                continue
            assert all(v % q == 1 for v in ratios)
            predicted = prod(1+(p**e-1)//q if p % q == 1 else p**e for p, e in parts)
            actual = len(normalized_image(n, q))
            fixed = [gcd(x-1, n) for x in roots]
            assert actual == predicted and sum(fixed) == actual*len(roots)
            assert n*n*literal % q == sum(((n-f)//q)**2 for f in fixed) % q
            stats["normalized images"] += 1
            stats["ordinary image mismatches"] += actual != len({pow(x, q, n) for x in range(n)})
    print("torsion controls", dict(stats))


def collision_total(p, e, q):
    if p % q not in (1, q-1):
        if p == q and e > 1:
            raise ValueError("Ramified modulus")
        return p**e
    correction = 2 if p % q == q-1 else 0
    base = p+(q-1)//2*(p+correction-q)
    return p**(e-1)*(base+(e-1)*(p-1)*(q-1)**2//2)


def dickson_checks():
    primes = primes_through(4096)
    stats = Counter()
    for q in (3, 5, 7, 11):
        powers = set()
        for p in primes[1:]:
            n = p
            while n <= 4096:
                powers.add(n)
                n *= p
        # For larger primes accumulate fibers by a direct polynomial recurrence.
        for n in sorted(powers | set(range(3, 512, 2))):
            parts = factor(n, primes)
            counts = Counter(recurrence(x, q, n) for x in range(n))
            collisions = sum(v*v for v in counts.values())
            if n <= 511:
                assert counts == Counter(lucas_trace(x, q, n) for x in range(n))
                stats["ladder checks"] += 1
            if n % (q*q) == 0:
                assert len(counts) < n
                stats["ramified"] += 1
                continue
            expected = prod(collision_total(p, e, q) for p, e in parts)
            assert expected == collisions
            stats["collision checks"] += 1
            active = [(p, e) for p, e in parts if p % q in (1, q-1)]
            assert (len(counts) == n) == (not active)
            if not active:
                stats["permutations"] += 1
            if any(e > 1 for p, e in active):
                stats["repeated active"] += 1
                false = prod(collision_total(p, 1, q)**e for p, e in parts)
                stats["naive failures"] += false != collisions
            if len(parts) == 1 and parts[0][1] == 1 and active:
                sign = 1 if n % q == 1 else -1
                assert counts[2] == counts[n-2] == (q+1)//2
                assert len(counts) == n-(q-1)*((n-sign)//(2*q))
                assert Counter(counts.values())[q] == (n-sign)//(2*q)-1
                stats["split" if sign == 1 else "nonsplit"] += 1
    print("Dickson checks", dict(stats))


def candidates():
    seen = set()
    blocks = []
    for q in (7, 11, 23, 47):
        for s in (7, 8, 9):
            row = []
            eligible = 0
            for k in range(1, (150_001 >> s)+1):
                n = (k << s)-1
                if n % 5 != 2 or n % q != 1 or 4*(n+1) >= 1 << (3*s):
                    continue
                eligible += 1
                if n not in seen:
                    seen.add(n)
                    row.append(n)
                if eligible == 8:
                    break
            if row:
                blocks.append((q, row))
    return blocks


def first_collision(n, q, stats):
    used = bytearray(n)
    for x in range(n):
        y = lucas_trace(x, q, n)
        if used[y]:
            stats["probes"] += x+1
            return True
        used[y] = 1
    stats["probes"] += n
    return False


def compare():
    times = Counter()
    with timed(times, "setup"):
        blocks = candidates()
    with timed(times, "trial"):
        trial = primes_through(97)
    with timed(times, "factor setup"):
        primes = primes_through(isqrt(150000))
    labels = {n for q, row in blocks for n in row if factor(n, primes) == [(n, 1)]}
    positives = sum(bool(labels.intersection(row)) for q, row in blocks)
    print("blocks, positions, prime slots, positive blocks", len(blocks),
          sum(len(row) for _, row in blocks), len(labels), positives)
    for method, charge in (("uniform", 0), ("TF97", times["trial"]),
                           ("direct", 0), ("local", times["factor setup"])):
        stats = Counter()
        for q, row in blocks:
            proved = False
            for n in row:
                with timed(times, method):
                    if method == "uniform":
                        take = True
                    elif method == "TF97":
                        take = all(n % p or n == p for p in trial)
                    elif method == "direct":
                        take = first_collision(n, q, stats)
                    else:
                        take = any(p % q in (1, q-1) for p, e in factor(n, primes))
                    if take and not proved:
                        stats["proofs"] += 1
                        proved = certify(n)
                        assert proved == (n in labels)
                        if proved:
                            assert fibonacci_replay(n)
                            stats["hits"] += 1
                stats["kept"] += take
                stats["false passes"] += take and n not in labels
                stats["missed primes"] += not take and n in labels
                if method == "direct":
                    assert take == any(p % q in (1, q-1) for p, e in factor(n, primes))
        assert stats["missed primes"] == 0 and stats["hits"] == positives
        print(method, dict(stats), "ms", 1000*(times["setup"]+times[method]+charge))


if __name__ == "__main__":
    root_checks()
    dickson_checks()
    compare()
