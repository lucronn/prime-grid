"""Cyclic signed-binary certificates and two compressed composite tests."""

from collections import Counter, deque
import json
from math import comb, gcd, isqrt
from pathlib import Path
import sys

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx

from orbit_product import RACE, archive


HERE = Path(__file__).resolve().parent


def words(p, t):
    """Number of cyclic nonadjacent signed words of exactly t positive or negative digits."""
    return (1 << t)*p*comb(p-t, t)//(p-t)


def path(length, limit):
    """Ordinary nonadjacent signed words, listed by their integer values."""
    yield 0
    if limit == 0:
        return
    for top in range(length):
        for low in path(top-1, limit-1):
            yield low + (1 << top)
            yield low - (1 << top)


def cyclic(p, limit):
    yield from path(p-1, limit)
    if limit:
        for low in path(p-3, limit-1):
            yield 2*low + (1 << (p-1))
            yield 2*low - (1 << (p-1))


def root_polynomial(roots, n):
    ring = fmpz_mod_poly_ctx(n)
    level = [ring([-r, 1]) for r in roots]
    while len(level) > 1:
        products = [a*b for a, b in zip(level[::2], level[1::2])]
        if len(level) % 2:
            products.append(level[-1])
        level = products
    return level[0]


def accumulate(start, values, n):
    for value in values:
        start = start*int(value) % n
    return start


def orbit_gcd(p, t):
    """Discriminant on the 2p-th powers of orbit representatives, including a zero test."""
    n = (1 << p)-1
    seen = set()
    roots = []
    for a in cyclic(p, t):
        if a <= 0 or a % n in seen:
            continue
        roots.append(pow(a, 2*p, n))
        z = a
        for _ in range(p):
            seen.update((z, n-z))
            z = 2*z % n
    assert len(seen) == 2*p*len(roots) == sum(words(p, s) for s in range(1, t+1))
    poly = root_polynomial(roots, n)
    disc = accumulate(int(poly[0]), poly.derivative().multipoint_evaluate(roots), n)
    return gcd(disc, n)


def half_gcd(p, h):
    """Find a nonunit of signed weight <=2h by one monic multipoint evaluation."""
    n = (1 << p)-1
    m = p//2
    a = [x for x in path(m, h) if x > 0]
    b = [x << m for x in path(p-m, h) if x > 0]
    poly = root_polynomial([x*x % n for x in a], n)
    values = poly.multipoint_evaluate([x*x % n for x in b])
    singles = accumulate(accumulate(1, a, n), b, n)
    return gcd(accumulate(singles, values, n), n)


def prime_divisors(x):
    return {int(q) for q, _ in fmpz(x).factor()}


def exhaustive(p):
    """Shortest paths using any signed power, allowing repeats and both cyclic neighbors."""
    n = (1 << p)-1
    distance = [-1]*n
    distance[0] = 0
    pending = deque([0])
    moves = [s << j for j in range(p) for s in (-1, 1)]
    while pending:
        x = pending.popleft()
        for move in moves:
            y = (x+move) % n
            if distance[y] == -1:
                distance[y] = distance[x]+1
                pending.append(y)
    pair_checks = 0
    nonempty_classes = 0
    for t in range(p//2+1):
        values = [x % n for x in cyclic(p, t)]
        assert len(values) == len(set(values)) == sum(words(p, j) for j in range(t+1))
        assert set(values) == {x for x, cost in enumerate(distance) if cost <= t}
        if p > 11 or t == 0:
            continue
        for q in {3, 5, 7} | prime_divisors(n):
            classes = {}
            for x in values:
                if distance[x] == t:
                    classes.setdefault(x % q, []).append(x)
            for group in classes.values():
                size = len(group)
                if size < 2:
                    continue
                weights = [distance[(a-b) % n] for i, a in enumerate(group) for b in group[:i]]
                assert min(weights) <= pair_bound(p, t, size)
                assert p*sum(weights) <= size**2*t*(p-t)
                pair_checks += len(weights)
                nonempty_classes += 1
    return n, pair_checks, nonempty_classes


def pair_bound(p, t, size):
    """Round down the off-diagonal mean upper bound."""
    return 2*t*(p-t)*size // (p*(size-1))


def controls():
    distances = [exhaustive(p) for p in (3, 5, 7, 9, 11, 13)]
    checks = 0
    examples = []
    for p in (3, 5, 7, 11, 13, 17, 19, 23):
        n = (1 << p)-1
        factors = prime_divisors(n)
        for t in range(1, min(p//2, 3)+1):
            expected = {q for q in factors
                        if any(x and x % q == 0 for x in cyclic(p, min(2*t, p//2)))}
            folded = orbit_gcd(p, t)
            split = half_gcd(p, t)
            assert prime_divisors(folded) == prime_divisors(split) == expected
            assert {q for q in factors if words(p, t) > q} <= expected
            assert (split == 1) == (not expected)
            checks += 1
            if p in (11, 23):
                examples.append(dict(p=p, t=t, gcd=split))
    decisions = []
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        n = (1 << p)-1
        # An exact square-root bound is sufficient without knowing a factor.
        t = next(j for j in range(1, p//2+1) if words(p, j) > isqrt(n))
        size = (words(p, t)+isqrt(n)-1)//isqrt(n)
        limit = min(2*t, pair_bound(p, t, size))
        split = half_gcd(p, (limit+1)//2)
        assert (split == 1) == bool(fmpz(n).is_prime())
        decisions.append(dict(p=p, t=t, cap=(limit+1)//2, gcd=split))
    return dict(shortest_path_checks=sum(r for r, _, _ in distances),
                distance_pairs=sum(k for _, k, _ in distances),
                classes=sum(c for _, _, c in distances), comparisons=checks,
                samples=examples, decisions=decisions)


def log_choose(n, k):
    return (arb(n+1).lgamma() - arb(n-k+1).lgamma() - arb(k+1).lgamma())/arb(2).log()


def log_words(p, t):
    return t + log_choose(p-t, t) + (arb(p)/(p-t)).log()/arb(2).log()


def floor(x):
    return int(x.floor().unique_fmpz())


def compression(p, log_size):
    """A large equal-residue class and certified lengths of both half lists."""
    low, high = 0, p//6
    assert log_words(p, high) > log_size + 26
    while high-low > 1:
        mid = (low+high)//2
        if log_words(p, mid) > log_size+26:
            high = mid
        else:
            low = mid
    assert log_words(p, low) < log_size+26 < log_words(p, high)
    t = high
    class_size = floor(((log_words(p, t)-log_size)*arb(2).log()).exp())
    limit = pair_bound(p, t, class_size)
    h = (limit+1)//2
    length = (p+1)//2
    # Both lists keep only positive words. Ratio of successive terms backwards.
    largest = h-1 + log_choose(length-h+1, h)
    ratio = arb(h)*(length-h+2)/(2*(length-2*h+3)*(length-2*h+2))
    assert 0 < ratio < 1
    total_upper = largest - (1-ratio).log()/arb(2).log()
    assert floor(largest) == floor(total_upper)
    # One pair with either sign can cover at most two orbits of 2p residues.
    coverage = (log_words(p, 2*h) - arb(4*p).log()/arb(2).log())/2
    return dict(word_weight=t, class_size_lower=class_size, witness_bound=limit, half_limit=h,
                larger_positive_list_log2_floor=floor(largest),
                pair_cover_log2_lower_floor=floor(coverage))


def scale():
    lead = json.loads((RACE / "broad-screen/ranking.json").read_bytes())["leaders"][0]
    p = lead["p"]
    assert p == 337223773 and lead["bits"] == 84
    u = arb(str(lead["odds_denominator"]))
    cutoff = 1 + 83*u*(1-(-arb(2).log()/13).exp())
    bits = floor(cutoff)+1
    assert bits == 9617859
    prime = compression(p, arb(p)/2)
    screen = compression(p, arb(bits))
    hits = Counter()
    proof_sizes = {}
    for exp, q in archive():
        if q <= 2**84:
            continue
        assert pow(2, exp, q) == 1 and fmpz(q).is_prime()
        t = next(j for j in range(1, 6) if words(exp, j) > q)
        hits[t] += 1
    assert hits == {3: 6, 4: 45, 5: 2}
    for t in (3, 4, 5):
        count = words(p, t)
        proof_sizes[str(t)] = dict(log2_words_floor=count.bit_length()-1,
                                   exact_weight_orbits=count//(2*p))
    return dict(exponent=p, sufficient_archived_weights={str(t): hits[t] for t in hits},
                reference_counts=proof_sizes, free_bits_for_13_trials=bits,
                screening=screen, primality=prime)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for the first calculation")
    ctx.prec = 192
    ctx.threads = 1
    result = dict(scale=scale(), small=controls())
    file = HERE / "sparse_witness.json"
    if sys.argv[1:]:
        with file.open("w") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(file.read_bytes())
    print(result)


if __name__ == "__main__":
    main()
