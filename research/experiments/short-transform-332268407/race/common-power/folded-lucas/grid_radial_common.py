"""Find prime labels by sharing a large prime step across divisors of one integer."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
from json import loads
from math import gcd, lcm, prod
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_circle_certified import discriminant_allows_prime
from grid_circle_recursive import CERTIFICATE
from grid_radial_box_transfer import LIFT, STRIDES
from grid_radial_common_density import CAP, LIMIT
from grid_strip_holdout import small_primes

WHEEL = lcm(*range(1, LIMIT+1))


def selected(q, k, coefficients):
    """The caller supplies a proven prime q, q not dividing 2k or any a."""
    if q <= 2 or k < 1 or k % q == 0:
        raise ValueError("Need odd q and a positive k coprime to q")
    rows = {}
    upper = q**3
    for a in coefficients:
        h = 2*k*a
        n = 1+h*q
        if not 0 < a < q or n >= upper:
            raise ValueError("Coefficient outside the order proof")
        if discriminant_allows_prime(h, q):
            rows[a] = fmpz(n)
    return rows


def ratio(modulus, q, exponent, base):
    """A composite contributes identical factors to the two gcds."""
    initial = pow(fmpz(base), exponent, modulus)
    cancel = (initial-1).gcd(modulus)
    numerator = (pow(initial, q, modulus)-1).gcd(modulus)
    return numerator//cancel, cancel


def recover(rows, hit_product, cancel):
    hits = set()
    unresolved = set()
    for a, n in rows.items():
        if hit_product % n == 0:
            hits.add(a)
        elif cancel % n == 0:
            unresolved.add(a)
    return hits, unresolved


def pooled(q, k, coefficients, bases=(2, 3)):
    rows = selected(q, k, coefficients)
    hits = set()
    for base in bases:
        if not rows:
            break
        modulus = prod(rows.values(), start=fmpz(1))
        exponent = 2*k*lcm(*rows)
        product, cancel = ratio(modulus, q, exponent, base)
        found, unresolved = recover(rows, product, cancel)
        hits.update(found)
        rows = {a: rows[a] for a in unresolved}
    return hits, set(rows)


def separate(q, k, coefficients, bases=(2, 3)):
    """Individual order proofs, stopping at the first definitive answer."""
    hits = set()
    unresolved = set()
    for a, n in selected(q, k, coefficients).items():
        for base in bases:
            r = pow(fmpz(base), 2*k*a, n)
            if r == 1:
                continue
            if pow(r, q, n) == 1 and (r-1).gcd(n) == 1:
                hits.add(a)
            break
        else:
            unresolved.add(a)
    return hits, unresolved


def exact_check(q, k, coefficients, base):
    """Compare one shared answer with exact primality flags and an independent witness."""
    rows = selected(q, k, coefficients)
    if not rows:
        return
    exponent = 2*k*lcm(*rows)
    modulus = prod(rows.values(), start=fmpz(1))
    product, cancel = ratio(modulus, q, exponent, base)
    predicted, pending = recover(rows, product, cancel)
    expected = set()
    primes = set()
    for a, value in rows.items():
        n = int(value)
        if not value.is_prime():
            continue
        primes.add(a)
        residue = pow(base, 2*k*a, n)
        if residue != 1:
            assert gcd(residue-1, n) == 1 and pow(residue, q, n) == 1
            expected.add(a)
    assert product == prod(rows[a] for a in expected)
    assert predicted == expected and primes <= predicted | pending


def controls():
    counts = Counter()
    for q in (5, 7, 11, 13, 17, 23, 31, 43, 53, 71):
        for k in range(1, q):
            coefficients = [a for a in range(1, q) if 1+2*k*a*q < q**3]
            rows = selected(q, k, coefficients)
            counts["discriminant drops"] += len(coefficients)-len(rows)
            for a in set(coefficients)-set(rows):
                assert not fmpz(1+2*k*a*q).is_prime()
            for base in (2, 3, 5, 7):
                exact_check(q, k, coefficients, base)
                counts["single-base batches"] += 1
            answer, pending = pooled(q, k, coefficients)
            truth = {a for a, n in rows.items() if n.is_prime()}
            assert answer <= truth <= answer | pending
            counts["labels"] += len(coefficients)
            counts["prime labels"] += len(truth)
            counts["missed primes"] += len(truth-answer)
            counts["pending composites"] += len(pending-truth)
    assert pooled(31, 1, [11], (2,)) == (set(), {11})
    assert pooled(31, 1, [11]) == ({11}, set())
    print("Prime-step controls", dict(counts))

    coefficients = tuple(a//2 for a in STRIDES)
    bases = list(small_primes(1619))
    assert len(bases) == 256
    assert fmpz(1861).is_prime() and 1861 == 1+2*31*30
    assert sum(not pooled(31, 30, (1,), (b,))[0] for b in bases) == 10
    subsets = 0
    for k in (1, 3, LIFT+3):
        for size in range(len(coefficients)+1):
            for subset in combinations(coefficients, size):
                exact_check(LIFT, k, subset, 2)
                subsets += 1
        found, pending = pooled(LIFT, k, coefficients)
        assert all(pooled(LIFT, k, coefficients, (b,)) == (found, set()) for b in bases)
        print("Grid k, recovered labels, pending coefficients", k,
              sorted(1+2*k*LIFT*a for a in found), sorted(pending))
    print("Grid subsets and whole-batch single-base tests", subsets, 3*len(bases))


def compare(q, k, coefficients, repeats):
    """Include selection, product formation, powers, cancellation and location."""
    assert fmpz(q).is_prime()
    expected = separate(q, k, coefficients)
    hits, inconclusive = expected
    assert not inconclusive
    for a in hits:
        n = 1+2*q*k*a
        witness = pow(2, 2*k*a, n)
        if witness == 1:
            witness = pow(3, 2*k*a, n)
        assert pow(witness, q, n) == 1 and gcd(witness-1, n) == 1
    samples = {pooled: [], separate: []}
    for i in range(repeats):
        methods = (pooled, separate) if i % 2 == 0 else (separate, pooled)
        for method in methods:
            start = process_time()
            answer = method(q, k, coefficients)
            samples[method].append((process_time()-start)*1000)
            assert answer == expected
    large, small = median(samples[pooled]), median(samples[separate])
    rows = selected(q, k, coefficients)
    bits = prod(rows.values(), start=fmpz(1)).bit_length()
    print(q.bit_length(), len(rows), max(n.bit_length() for n in rows.values()), bits,
          len(hits), *(round(v, 6) for v in (large, small, large/small)))


def timings():
    print("q bits, labels, max bits, P bits, hits, pooled ms, individual ms, ratio")
    for j, repeats in ((31, 121), (61, 61), (89, 31), (127, 21), (521, 7), (1279, 3)):
        q = 2**j-1
        k = (1 << (2*j-18)) + Random(419+j).getrandbits(2*j-18)
        compare(q, k, [a//2 for a in STRIDES], repeats)
    q = 2**89-1
    k = (1 << 155) + Random(880).getrandbits(155)
    for width in (2, 8, 32, 128):
        compare(q, k, range(1, width+1), 5)


def parent_control():
    """Use a previous certificate to construct a nonempty eight-label benchmark."""
    data = loads(CERTIFICATE.read_text())
    q = int(data["seed"])
    known = int(next(item["prime"] for item in data["parents"] if item["index"] == 854))
    k = (known-1)//(64*q)
    assert known == 1+2*q*k*32
    coefficients = (1, 2, 11, 22, 32, 67, 134, 221)
    assert all(WHEEL % a == 0 for a in coefficients)
    compare(q, k, coefficients, 3)
    assert separate(q, k, coefficients) == ({32}, set())


def scales():
    values = [1]
    for prime, exponent in fmpz(WHEEL).factor():
        powers = [int(prime)**j for j in range(exponent+1)]
        values = [a*b for a in values for b in powers if a*b <= CAP]
    assert len(values) == 920_562 and sum(values) == 6_270_607_477_592_862
    return sorted(values)


def full_width():
    """Use the entire coefficient set on short labels, timing each method end to end."""
    q = 2**61-1
    assert fmpz(q).is_prime()
    k = (1 << 78)+Random(880).getrandbits(78)
    start = process_time()
    values = scales()
    small = fmpz.primorial_ui(4096)
    keep = [a for a in values if small.gcd(1+2*q*k*a) == 1]
    prep = process_time()-start
    assert len(keep) == 240608
    print("Full scale set, k, survivors, setup seconds", len(values), k, len(keep), prep)
    results = []
    for method in (pooled, separate):
        start = process_time()
        hits, pending = set(), set()
        for i in range(0, len(keep), 8):
            found, unresolved = method(q, k, keep[i:i+8])
            hits.update(found)
            pending.update(unresolved)
        elapsed = process_time()-start
        print(method.__name__, len(hits), len(pending), "test and total seconds", elapsed, elapsed+prep)
        assert not pending
        results.append(hits)
    assert results[0] == results[1]
    hits = sorted(results[0])
    digest = sha256(b"".join(a.to_bytes(5, "little") for a in hits)).hexdigest()
    assert len(hits) == 30582
    assert digest == "db88f35e9433ab0d2f876866d931b1011d1fc50b7ee387749bdbcbb66ff9a26e"
    print("Prime coefficient SHA-256", digest)
    # Independent integer witnesses certify every reported label.
    for a in hits:
        n = 1+2*q*k*a
        r = pow(2, 2*k*a, n)
        assert pow(r, q, n) == 1 and gcd(r-1, n) == 1
        assert n < q**3 and discriminant_allows_prime(2*k*a, q)
    print("First and last hits", [(a, 1+2*q*k*a) for a in (hits[0], hits[-1])])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    controls()
    timings()
    parent_control()
    full_width()
