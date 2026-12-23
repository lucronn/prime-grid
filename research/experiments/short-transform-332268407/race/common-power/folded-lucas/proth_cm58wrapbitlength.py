"""Group screening and recovery using only the size of a pooled idempotent count."""

from bisect import bisect_left, bisect_right
from functools import lru_cache
from itertools import product
from math import gcd, prod
from random import Random
from statistics import median
from sys import argv
from time import process_time

from flint import arb, ctx, fmpz

from proth_cm58wrapkernel import mask
from proth_cm58wrapmoment import (
    CAP, FIRST, GROUPS, HIGH, M, N, SIZE, divisor_table, multiplier, parts, proth, short_pools,
)

D = 1 << 36
NOISE = 10


def literal(n, d, t):
    idempotents = [e for e in range(n) if e*(e-1) % n == 0]
    return sum(sum(e * gcd(n, *xs) % n == 0 for e in idempotents)**t
               for xs in product(range(n), repeat=d))


def identities():
    tests = 0
    for n in (3, 5, 9, 15, 21, 25, 27, 33, 35, 45, 49, 63, 75):
        for d in (1, 2):
            table = divisor_table(n, d, full_powers=True)
            for t in (1, 3, 8):
                local = prod(p**(a*d) - 1 + (1 << t) for p, a in parts(n))
                assert int(table(1 << t)) == literal(n, d, t) == local
                tests += 1
    print("Full-power literal, divisor and CRT comparisons", tests)


def short_search():
    """Time the entire divisor-table readout including splitting every nonempty block."""
    batches = short_pools()
    timings = []
    for _ in range(3):
        begin = process_time()
        hits = []
        calls = 0
        for m, labels in batches:
            table = {n: divisor_table(n, 8, full_powers=True) for n in labels}
            t = 8 * (m + 4)
            pending = [labels[j:j+3] for j in range(0, len(labels), 3)]
            while pending:
                block = pending.pop()
                pooled = prod(table[n] for n in block)
                length = int(pooled(1 << t)).bit_length() - 1
                calls += 1
                if length % t < 8:
                    continue
                if len(block) == 1:
                    hits.extend(block)
                else:
                    middle = len(block) // 2
                    pending.extend((block[:middle], block[middle:]))
        split = process_time()
        expected = [n for _, labels in batches for n in labels if proth(n)]
        timings.append((split-begin, process_time()-split))
        assert sorted(hits) == sorted(expected)
    print("Factor-free hits, probes, median CPU ms ours and Proth",
          len(hits), calls, *(round(1000*median(a), 5) for a in zip(*timings)))


def present(estimate, t):
    r = estimate % t
    return min(r, t-r) > 15


def small_bands():
    m = 67
    tests = 0
    for lo, indices in GROUPS.items():
        t = 8 * (m + lo - 4)
        values = [1 + (multiplier(i) << m) for i in indices]
        flags = list(map(proth, values))
        factors = list(map(parts, values))
        assert all(p > HIGH for fs in factors for p, _ in fs)
        for mask in range(1, 1 << len(values)):
            chosen = [i for i in range(len(values)) if mask >> i & 1]
            total = prod(p**(a*8) - 1 + (1 << t) for i in chosen for p, a in factors[i])
            expected = any(flags[i] for i in chosen)
            for error in range(-NOISE, NOISE+1):
                assert present(total.bit_length()-1+error, t) == expected
                tests += 1
    print("Bit length checks with errors", tests)


@lru_cache(maxsize=4096)
def score(index, lo):
    # The omitted +1 inside n_i shifts this score by less than 2^-58 for m >= 67.
    bits = arb(multiplier(index)).log() / arb(2).log() - lo + 4
    return int((D*bits).floor().unique_fmpz())


def recover(labels, lo, m, read):
    """Each call to read returns a possibly perturbed integer exponent."""
    calls = 0

    def query(block):
        nonlocal calls
        values = []
        for offset in (0, 1):
            t = D * (m + lo - 4 + offset)
            residue = read(block, t) % t
            calls += 1
            # An empty block can produce a small negative error.
            values.append(0 if min(residue, t-residue) <= NOISE else residue)
        h = (values[0] - values[1] + D//2) // D
        assert 0 <= h <= len(block)
        return h, values[0]

    def visit(block, h, total):
        if h == 0:
            return []
        if h == 1:
            j = bisect_right(block, total + 256, key=lambda i: score(i, lo)) - 1
            assert j >= 0 and abs(score(block[j], lo) - total) <= 256
            return [block[j]]
        cut = bisect_right(block, total, key=lambda i: h*score(i, lo))
        assert 0 < cut < len(block)
        left, right = block[:cut], block[cut:]
        count, subtotal = query(left)
        assert 0 < count < h
        return visit(left, count, subtotal) + visit(right, h-count, total-subtotal)

    h, total = query(labels)
    if h > CAP:
        return (h, None), calls
    result = visit(labels, h, total)
    assert calls == 2*max(h, 1)
    return (h, result), calls


def factored_exponent(factors, t):
    """Within 1 of the exact log on the 67-bit-exponent controls, with local factors given."""
    result = 0
    for q in factors:
        logq = arb(q).log()/arb(2).log()
        difference = D*logq - t
        assert abs(difference) > 100
        result += D*logq if difference > 0 else t
    return int(arb(result).floor().unique_fmpz())


def location_controls():
    m = 67
    count = calls = 0
    for lo, indices in GROUPS.items():
        ns = {i: 1+(multiplier(i) << m) for i in indices}
        factors = {i: [p**a for p, a in parts(n)] for i, n in ns.items()}
        for mask in range(1, 1 << len(indices)):
            block = [i for j, i in enumerate(indices) if mask >> j & 1]

            def read(labels, t):
                local = [q for i in labels for q in factors[i]]
                # Use 9 units of adversarial error to leave one for the real rounding.
                return factored_exponent(local, t) + (9 if t % (2*D) else -9)

            expected = [i for i in block if proth(ns[i])]
            decoded, used = recover(block, lo, m, read)
            assert decoded == (len(expected), expected)
            count += 1
            calls += used
    print("Reduced location groups and queries", count, calls)


def stress():
    # The plant supplies the predicted contribution of each unknown prime at target scale.
    rng = Random(2026121703)
    tests = 0
    for lo, labels in ((28, range(250000)), (46, range(400000, SIZE))):
        assert (1 << lo) <= multiplier(labels[0]) < multiplier(labels[-1]) < 1 << (lo+18)
        for h in range(CAP+2):
            for planted in (list(labels[:h]), list(labels[len(labels)-h:]), sorted(rng.sample(labels, h))):
                truth = {i: arb(multiplier(i)).log()/arb(2).log() + M for i in planted}

                def read(block, t):
                    # Two artificial proper components per losing label.
                    active = [i for i in planted if i in block]
                    value = 2 * (len(block)-len(active)) * t
                    value += sum(D * truth[i] for i in active)
                    return int(arb(value).floor().unique_fmpz()) + rng.choice((-9, 9))

                result, _ = recover(labels, lo, M, read)
                assert result == (h, planted if h <= CAP else None)
                tests += 1
    print("Planted large-domain location sets", tests)


def current_bands():
    """Validate actual membership and use synthetic signals on the two real index ranges."""
    live = mask()
    cut = bisect_left(range(SIZE), 1 << 46, key=multiplier)
    for lo, block in ((28, range(cut)), (46, range(cut, SIZE))):
        actual = live.count(1, block.start, block.stop)
        assert 2**lo <= multiplier(block[0]) < multiplier(block[-1]) < 2**(lo+18)
        edge = live.index(1, block.start, block.stop)
        planted = []
        for _ in range(CAP):
            planted.append(edge)
            edge = live.index(1, edge+1, block.stop)

        def read(segment, t):
            size = live.count(1, segment.start, segment.stop)
            active = [i for i in planted if i in segment]
            value = 2 * (size - len(active)) * t
            value += sum(D * (M + arb(multiplier(i)).log()/arb(2).log()) for i in active)
            return int(arb(value).floor().unique_fmpz()) - 9

        result, calls = recover(block, lo, M, read)
        assert result == (CAP, planted)
        print("Band, raw start, stop, active, planted calls", lo, block.start, block.stop, actual, calls)


def semiprime_check():
    """Test the general bit-length oracle reduction at small and near-equal factors."""
    primes = [p for p in range(3, 120, 2) if fmpz(p).is_prime()]
    checks = 0
    for j, p in enumerate(primes):
        for q in primes[j+1:]:
            n = p*q
            d = 1 << (n.bit_length()+6)
            t = int((arb(n).log() / arb(2).log() * (d//2)).floor().unique_fmpz())
            # Compute the actual log without expanding a power of d bits.
            log_count = sum((arb(a)**d - 1 + arb(2)**t).log() for a in (p, q)) / arb(2).log()
            exponent = int(log_count.floor().unique_fmpz())
            for error in (-NOISE, NOISE):
                recovered = arb(2)**(arb(exponent + error - t) / d)
                assert abs(recovered - q) < arb(1)/2
                checks += 1
    print("General semiprime rounding checks", checks)


def bounds():
    assert N < 2**24 and HIGH > 2**29
    assert 176*N + 32 < 8*(M+24)
    assert 22*N+1 < M+24
    error = N * (arb(2)**-32 + 2 * arb(2)**-56) / arb(2).log()
    assert error < arb("0.004")
    largest = FIRST + 6*(SIZE-1)
    separation = D * (12*largest-36) / ((largest**2 + 1) * arb(2).log())
    assert separation > 2900
    print("Error bound, minimum separation", float(error), float(separation))
    print("Bit-length output width bound", ((M+64)*D * (N*(M+63)//29 + 1)).bit_length())


if __name__ == "__main__":
    start = process_time()
    ctx.prec = 160
    ctx.threads = 1
    bounds()
    identities()
    short_search()
    small_bands()
    location_controls()
    stress()
    semiprime_check()
    if "--mask" in argv:
        current_bands()
    print("CPU seconds", process_time()-start)

