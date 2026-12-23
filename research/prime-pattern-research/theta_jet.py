"""Recover a prime-power class bit by independent Hasse and cyclic transforms."""

from collections import Counter
from math import isqrt

from binary_rank import timed
from dyadic import prove
from dyadic_check import replay
from half_theta import half, pack, symmetric
from overlap_check import factor
from primitive import multiply
from structure import primes_through


def translate(poly, size):
    """Substitute 1+T for X in a polynomial of degree below the power of two size."""
    step = 1
    while step < size:
        mask = ((1 << step)-1)*(((1 << size)-1)//((1 << (2*step))-1))
        poly ^= (poly >> step) & mask
        step *= 2
    return poly


def reciprocal(odd, size):
    """T / (1+(1+T)^odd) through degree size-2, by series division."""
    denominator = translate(1 << (odd % size), size) >> 1
    result = 0
    remainder = 1
    for j in range(size-1):
        if (remainder >> j) & 1:
            result |= 1 << j
            remainder ^= denominator << j
    assert remainder & ((1 << (size-1))-1) == 0
    return result


def insert(basis, poly, label):
    while poly:
        pivot = poly & -poly
        if pivot not in basis:
            basis[pivot] = (poly, label)
            return
        column, tag = basis[pivot]
        poly ^= column
        label ^= tag
    assert label == 0


def decode(basis, poly):
    label = 0
    while poly:
        column, tag = basis[poly & -poly]
        poly ^= column
        label ^= tag
    return label


def jet_basis(size):
    count = size//4
    mask = (1 << (size-4))-1
    basis = {}
    insert(basis, mask ^ 1, 1 << count)  # T/(1+T) for the orientation.
    columns = []
    for i in range(count):
        c = pow(5, i, size)
        term = reciprocal(c, size)
        columns.append(term)
        insert(basis, multiply(term, mask) & mask, 1 << i)
    assert sorted(p.bit_length()-1 for p in basis) == [0, 1]+list(range(3, size-4, 4))
    # (1+shift)^j F_1 is the XOR of columns with indices contained in j.
    for j in range(1, count):
        total = 0
        i = j
        while True:
            total ^= columns[i]
            if not i:
                break
            i = (i-1) & j
        assert total & ((1 << (4*j+1))-1) == 3 << (4*j-1)
    dual = 0
    for pivot in sorted(basis, reverse=True):
        column, label = basis[pivot]
        if ((dual & column).bit_count() ^ label) & 1:
            dual |= pivot
    assert dual.bit_length() == size-4
    return basis, dual


def cyclic(a, b, length):
    raw = multiply(a, b)
    return (raw & ((1 << length)-1)) ^ (raw >> length)


def residue_weights(size):
    """A cyclic inverse followed by the boundary of the selected prefix queries."""
    length = size//4
    powers = [pow(5, i, 2*size) for i in range(length+1)]
    word = sum(int(bool((x ^ y) & size)) << i
               for i, (x, y) in enumerate(zip(powers, powers[1:])))
    assert word.bit_count() % 2
    inverse = 1
    power = word
    for _ in range(length.bit_length()-1):
        inverse = cyclic(inverse, power, length)
        power = cyclic(power, power, length)
    assert cyclic(word, inverse, length) == 1
    weights = 0
    for i in range(length):
        if inverse >> (-i % length) & 1:
            a, b = powers[i] % size, powers[i+1] % size
            weights ^= (1 << a)-1
            weights ^= (1 << b)-1
    assert weights & 1 == weights >> (size-1) == 0
    reverse = int(f"{weights:0{size}b}"[::-1], 2)
    return inverse, weights, weights ^ reverse


def geometric(n, d, size):
    """Fold the canonical order-d subgroup sum first in X, then modulo X^size+1."""
    periods, tail = divmod(d, size)
    word = ((1 << size)-1) if periods % 2 else 0
    for j in range(tail):
        word ^= 1 << (j*(n//d) % size)
    return word


def folded_axes(n, parts, size):
    result = 0
    for p, e in parts:
        if p % 4 == 3:
            for j in range(1, e+1):
                result ^= 1 ^ geometric(n, p**j, size)
    return result


def labels(n, parts, size):
    log = {pow(5, i, size): i for i in range(size//4)}
    result = 0
    for p, e in parts:
        if p % 4 == 3:
            for j in range(1, e+1):
                c = n//p**j
                if c % 4 == 3:
                    c = -c
                    result ^= 1 << (size//4)
                result ^= 1 << log[c % size]
    return result


def fold(poly, size):
    result = 0
    mask = (1 << size)-1
    while poly:
        result ^= poly & mask
        poly >>= size
    return result


def leading(n, paired, size):
    return sum((paired >> (size*(j*j % n)//n)) & 1 for j in range(1, (n+1)//2)) % 2


def leading_control():
    times = Counter()
    with timed(times, "grid"):
        candidates = {}
        base = primes_through(64)
        for n in range(7, 12, 2):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        pool = [v for v in candidates if all(v % p for p in base)]
    with timed(times, "weights"):
        _, _, paired = residue_weights(128)
    with timed(times, "scan"):
        selected = [v for v in pool if leading(v, paired, 128) == 0]
    with timed(times, "prove/replay"):
        hits = [v for v in selected if prove(*candidates[v])]
        assert all(replay(*candidates[v]) for v in hits)
    primes = primes_through(isqrt(max(pool)))
    assert hits == [v for v in pool if factor(v, primes) == [(v, 1)]]
    print("leading TF64, selected, proven, lift, seconds", len(pool), len(selected),
          len(hits), len(pool)/len(selected), sum(times.values()), dict(times))


def controls():
    tables = {}
    primes = primes_through(1024)
    previous_inverse = 1
    for s in range(3, 11):
        size = 1 << s
        basis, dual = jet_basis(size)
        inverse, weights, paired = residue_weights(size)
        length = size//4
        difference = sum((5*pow(5, i, size)//size % 2) << i for i in range(length))
        squared = multiply(previous_inverse, previous_inverse)
        assert cyclic(difference, squared, length) == inverse
        previous_inverse = inverse
        tables[size] = basis, dual, weights, paired
        print("s, rank, jet, inverse, residue, paired weights",
              s, len(basis), dual.bit_count(), inverse.bit_count(),
              weights.bit_count(), paired.bit_count())
        # Check the cyclic functional on every possible cofactor class, both signs.
        for c in range(1, size, 2):
            d = -pow(c, -1, 2*size) % (2*size)
            support = geometric(c*d, d, size)
            tag = int(c % size in (1, size-1))
            assert (support & weights).bit_count() % 2 == tag ^ 1
            jets = translate(support, size)
            assert (jets & dual).bit_count() % 2 == tag
    totals = Counter()
    for n in range(3, 512, 2):
        parts = factor(n, primes)
        q = half(n)
        a = pack(symmetric(q))
        for size, (basis, dual, weights, paired) in tables.items():
            word = fold(a, size)
            assert word == folded_axes(n, parts, size)
            expected_sum = sum(p**j % size not in (1, size-1)
                               for p, e in parts if p % 4 == 3 for j in range(1, e+1))
            assert leading(n, paired, size) == expected_sum % 2
            totals["leading terms"] += (n-1)//2
            totals["all folds"] += 1
            if (n+1) % size:
                continue
            expected = labels(n, parts, size)
            assert (fold(pack(q), size) & paired).bit_count() % 2 == 1 ^ (expected & 1)
            totals["literal masks"] += 1
    outcomes = Counter()
    for s in range(3, 11):
        d = 1 << s
        for k in range(d//2+1, d, 2):
            n = d*k-1
            parts = factor(n, primes)
            prime = parts == [(n, 1)]
            totals["wide"] += 1
            totals["prime"] += prime
            word = folded_axes(n, parts, d)
            jet = translate(word, d)
            template = ((1 << (d-1))-1) ^ 1
            different = jet ^ template
            if not prime:
                assert different
                first = (different & -different).bit_length()-1
                assert first == 1 or first % 4 == 3
                totals["first at 1"] += first == 1
                totals["first at 3"] += first == 3
            for size, (basis, dual, weights, _) in tables.items():
                if size > d:
                    continue
                target = labels(n, parts, size)
                known = (jet ^ 1) & ((1 << (size-4))-1)
                assert decode(basis, known) == target
                tag = target & 1
                assert (known & dual).bit_count() % 2 == tag
                assert (fold(word, size) & weights).bit_count() % 2 == 1 ^ tag
                assert tag or not prime
                assert tag == prime or size < d
                outcomes[size, "tests"] += 1
                outcomes[size, "extra"] += tag and not prime
                outcomes[size, "full jet extra"] += not prime and target == 1
    print("controls", dict(totals))
    for size in tables:
        print("R, tests, class false passes, full signature false passes",
              size, outcomes[size, "tests"], outcomes[size, "extra"],
              outcomes[size, "full jet extra"])


if __name__ == "__main__":
    controls()
    leading_control()
