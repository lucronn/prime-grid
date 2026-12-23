"""Compare a single periodic Jacobi bit with an exact wide Lucas batch."""
from itertools import combinations
from math import prod
from statistics import median
from time import process_time, process_time_ns

import numpy as np
from flint import ctx, fmpz

from principal_mersenne import individual


def mersenne(p):
    return (fmpz(1) << p)-1


def advance(x, steps, modulus):
    for _ in range(steps):
        x = (x*x-2) % modulus
    return x


def wide_batch(labels):
    """Compute the prime product on sorted prime exponents in [a,4a]."""
    first, last = labels[0], labels[-1]
    assert 13 <= first <= last <= 4*first
    modulus = prod(mersenne(p) for p in labels)
    if first == last:
        return modulus if advance(fmpz(4), last-2, modulus) == 0 else fmpz(1)
    # At last-2 all smaller hits are already fixed at 2.
    x = advance(fmpz(4), first-1, modulus)
    lower = modulus.gcd(x-2)
    x = advance(x, last-first-1, modulus)
    upper = modulus.gcd(x-2)
    assert upper % lower == 0
    top = mersenne(last)
    return upper//lower*(top if x % top == 0 else 1)


def split_batch(labels):
    """Drop the smaller labels when their last possible prime has reached 2."""
    first, last = labels[0], labels[-1]
    assert 13 <= first <= last <= 4*first
    if len(labels) == 1:
        return wide_batch(labels)
    top = mersenne(last)
    smaller = prod(mersenne(p) for p in labels[:-1])
    modulus = smaller*top
    if len(labels) == 2:
        end = first-2
        x = advance(fmpz(4), end, modulus)
        hits = smaller if x % smaller == 0 else fmpz(1)
    else:
        end = labels[-2]
        start = advance(fmpz(4), first-1, modulus)
        x = advance(start, end-first+1, modulus)
        upper = smaller.gcd(x-2)
        hits = fmpz(1)
        if upper >= mersenne(first):
            hits = upper//upper.gcd(start-2)
    tail = advance(x % top, last-2-end, top)
    return hits*top if tail == 0 else hits


def read_hits(value):
    """Remove the least exponent from a product of distinct Mersenne hits."""
    hits = []
    while value > 1:
        even = value+1 if value % 4 == 3 else value-1
        p = int((even & -even).bit_length())-1
        assert p >= 3 and value % mersenne(p) == 0
        hits.append(p)
        value //= mersenne(p)
    return hits


def period_signs(labels, stride, limit=5_000_000):
    """Jacobi(2 a_(n 2^stride), product) < 0, through one complete cycle."""
    modulus = prod(mersenne(p) for p in labels)
    trace = advance(fmpz(4), stride, modulus)
    left, right = fmpz(2), trace
    data = bytearray()
    while True:
        data.append(left.jacobi(modulus) < 0)
        left, right = right, (trace*right-left) % modulus
        if left == 2 and right == trace:
            return data
        if len(data) >= limit:
            raise RuntimeError("Reduced replay exceeded the intended cycle size")


def pole_order(data):
    """Expand the numerator about X=1, retaining only the relevant coefficients."""
    width = len(data) & -len(data)
    blocks = np.frombuffer(data, dtype=np.uint8).reshape(-1, width)
    coef = np.bitwise_xor.reduce(blocks, axis=0)
    step = 1
    while step < width:
        rows = coef.reshape(-1, 2*step)
        rows[:, :step] ^= rows[:, step:]
        step *= 2
    nonzero = np.flatnonzero(coef)
    return width-int(nonzero[0]) if len(nonzero) else 0


def mirror_period(labels, stride, limit=2_500_000):
    """Check the two possible reflection centers at each step."""
    modulus = prod(mersenne(p) for p in labels)
    trace = advance(fmpz(4), stride, modulus)
    previous, current = fmpz(2), trace
    if current == previous:
        return 1
    for n in range(1, limit+1):
        following = (trace*current-previous) % modulus
        if following == previous:
            return 2*n
        if following == current:
            return 2*n+1
        previous, current = current, following
    raise RuntimeError("No reflection in the reduced replay window")


def independent_half(labels, stride, length):
    # The center of the period via quadratic-ring powering, without the recurrence.
    if length % 2:
        return 0
    modulus = prod((1 << p)-1 for p in labels)
    a, b = 1, 0
    for digit in bin((length//2) << stride)[2:]:
        a, b = (a*a+3*b*b) % modulus, 2*a*b % modulus
        if digit == "1":
            a, b = (2*a+3*b) % modulus, (a+2*b) % modulus
    assert b == 0 and a*a % modulus == 1
    return int(fmpz(a).jacobi(modulus) == -1)


def cycles():
    for labels in ((13,), (13, 17), (13, 17, 19), (23,), (13, 23)):
        top = max(labels)
        hits = [p for p in labels if mersenne(p).is_prime()]
        for stride in sorted({(top-1)//4, min(labels)-1}):
            if labels == (13, 23) and stride != 12:
                continue
            start = process_time_ns()
            data = period_signs(labels, stride)
            order = pole_order(data)
            full_ms = (process_time_ns()-start)/1e6
            start = process_time_ns()
            period = mirror_period(labels, stride)
            mirror_ms = (process_time_ns()-start)/1e6
            assert period == len(data)
            assert order == (0 if period % 2 else period & -period)
            assert order == (1 << (max(hits)-stride) if hits else 0)
            assert independent_half(labels, stride, len(data)) == bool(hits)
            alias = data[(1 << (top-stride-1)) % len(data)]
            print("Cycle", labels, stride, len(data), order, alias, full_ms, mirror_ms)


def signature(labels, stride, count):
    """Pack the batch-size parity, then the Jacobi signs starting at time 1."""
    modulus = prod(mersenne(p) for p in labels)
    trace = advance(fmpz(4), stride, modulus)
    previous, current = fmpz(2), trace
    packed = len(labels) % 2
    for j in range(1, count+1):
        sign = current.jacobi(modulus)
        assert sign != 0
        if sign < 0:
            packed |= 1 << j
        previous, current = current, (trace*current-previous) % modulus
    return packed


def same_prefix():
    """Construct equal-sized real batches with identical initial sign bits."""
    stride = 520
    winner = 607
    candidates = [p for p in range(523, 2084) if fmpz(p).is_prime()]
    assert individual(candidates) == [607, 1279]
    controls = [p for p in candidates[1:-1] if p not in (607, 1279)]
    count = len(controls)+24
    basis = {}
    for index, p in enumerate(controls):
        value, subset = signature([p], stride, count), 1 << index
        while value:
            pivot = (value & -value).bit_length()-1
            if pivot not in basis:
                basis[pivot] = value, subset
                break
            column, code = basis[pivot]
            value ^= column
            subset ^= code
    value, subset = signature([winner], stride, count), 0
    while value:
        pivot = (value & -value).bit_length()-1
        if pivot not in basis:
            break
        column, code = basis[pivot]
        value ^= column
        subset ^= code
    assert value and pivot > 1
    selected = [p for i, p in enumerate(controls) if subset >> i & 1]
    ends = [candidates[0], candidates[-1]]
    half = len(selected)//2
    yes = sorted(ends+[winner]+selected[:half])
    no = sorted(ends+selected[half:])
    assert len(yes) == len(no) and yes[0] == no[0] and yes[-1] == no[-1]
    # Independent of the XOR construction, calculate directly on the products.
    assert signature(yes, stride, pivot) ^ signature(no, stride, pivot) == 1 << pivot
    assert all(bool(mersenne(p).is_prime()) == (p == winner) for p in yes+no)
    print("Composite controls, rank, size per batch, identical signs through, first difference",
          len(controls), len(basis), len(yes), pivot-1, pivot)


def short_windows():
    primes = [p for p in range(13, 1322, 2) if fmpz(p).is_prime()]
    hits = set(individual(primes))
    aliases = []
    for p in primes:
        modulus = mersenne(p)
        sign = advance(fmpz(4), p-1, modulus).jacobi(modulus)
        if p in hits:
            assert sign == -1
        elif sign == -1:
            aliases.append(p)
    print("Single dyadic windows, hits, false hits, first five",
          len(primes), len(hits), len(aliases), aliases[:5])
    assert 37 in aliases


def batches():
    labels = [p for p in range(13, 133, 2) if fmpz(p).is_prime()]
    known = {p for p in labels if mersenne(p).is_prime()}
    assert sorted(known) == individual(labels)
    total = wider = nonempty = many = 0
    for size in range(1, 5):
        for group in combinations(labels, size):
            if group[-1] > 4*group[0]:
                continue
            hits = [p for p in group if p in known]
            answer = wide_batch(group)
            assert split_batch(group) == answer
            assert read_hits(answer) == hits
            total += 1
            wider += group[-1] > 2*group[0]-2
            nonempty += bool(hits)
            many += len(hits) >= 2
    print("Batches, wider than old range, nonempty, multiple", total, wider, nonempty, many)


def census_size():
    from grid_census import FILES, read

    pages = sorted(k for k in FILES if k.startswith("rows"))
    parts = []
    for tag in pages+["short.csv", "deep.csv", "pm1.csv", "tf77.csv", "tail78.csv"]:
        rows = read(tag).partition(b"\r\n\r\n")[0].splitlines()[1:]
        parts.append(np.fromiter((int(row.partition(b",")[0]) for row in rows), dtype="<u4"))
    labels = np.unique(np.concatenate(parts))
    assert len(labels) == 2_329_806
    first, last = int(labels[0]), int(labels[-1])
    shorter = labels[labels < 450_000_000]
    assert len(shorter) == 2_328_349 and int(shorter.sum()) == 910_917_655_318_663
    assert last < 4*first and last > 2*first
    width = int(labels.sum())
    annual_bits = 8*320_000_000_000*365*86_400
    print("First, last two, minimum stride exponent, full state bits",
          first, labels[-2:].tolist(), (last-1)//4, width)
    print("Dense write years for full batch, split, separate and stride initialization",
          width*(last-2)/annual_bits,
          (width*int(labels[-2])+last*(last-2-int(labels[-2])))/annual_bits,
          sum(int(p)*(int(p)-2) for p in labels)/annual_bits,
          width*((last-1)//4)/annual_bits)


def benchmark():
    labels = [p for p in range(521, 2085) if fmpz(p).is_prime()]
    for count, prefix in ((4, labels), (16, labels), (64, labels), (16, labels[:30])):
        group = [prefix[i*(len(prefix)-1)//(count-1)] for i in range(count-1)]
        group.append(labels[-1])
        assert 2*min(group) < max(group) <= 4*min(group)
        expected = [p for p in group if mersenne(p).is_prime()]
        methods = (individual, lambda values: read_hits(wide_batch(values)),
                   lambda values: read_hits(split_batch(values)))
        times = [[], [], []]
        for trial in range(3):
            for offset in range(3):
                index = (trial+offset) % 3
                start = process_time_ns()
                answer = methods[index](group)
                elapsed = process_time_ns()-start
                assert answer == expected
                times[index].append(elapsed/1e6)
        separate, shared, split = map(median, times)
        print("Wide", group[0], group[-2:], count, expected, separate, shared, split,
              "split speedup vs full, slowdown vs individual", shared/split, split/separate)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.threads = 1
    cycles()
    short_windows()
    same_prefix()
    batches()
    census_size()
    benchmark()
    print("CPU seconds", process_time()-start)
