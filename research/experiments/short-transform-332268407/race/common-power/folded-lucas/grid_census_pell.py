"""A fixed-seed Pell sequence that separates Mersenne hits at all times."""

from functools import cache, reduce
from itertools import combinations
from math import isqrt, prod
from operator import xor
from statistics import median
from time import process_time, process_time_ns

from flint import ctx, fmpz, fmpz_poly, fq_default_ctx
import numpy as np

from principal_mersenne import individual, pooled
from principal_mersenne_runs import rank as binary_rank

DEGREES = tuple(r for r in range(3, 84, 2) if fmpz(r).is_prime())
FIRST_READ = tuple(r for r in DEGREES if r <= 61)
WIDTH = (449_999_999-332_192_807)//2


def bits(element):
    return sum(int(c) << i for i, c in enumerate(element.to_list()))


@cache
def field_readout(r):
    """Prepare powers of w in class order, and a binary change of basis."""
    field = fq_default_ctx(2, r, "z")
    z = field.gen()
    w = z/(1+z)**2
    columns = [bits(w**(1 << ((j-2) % r))) for j in range(r)]
    assert reduce(xor, columns) == 0
    # p is a prime bigger than r. Its residue is one of 1,...,r-1.
    pivots = {}
    for j in range(1, r):
        value, mask = columns[j], 1 << j
        while value:
            pivot = value.bit_length()
            if pivot not in pivots:
                pivots[pivot] = value, mask
                break
            row, code = pivots[pivot]
            value ^= row
            mask ^= code
    assert len(pivots) == r-1
    return z, columns, pivots


def decode(value, pivots):
    bins = 0
    while value:
        row, code = pivots[value.bit_length()]
        value ^= row
        bins ^= code
    return bins


def moment(p, exponent):
    """Sum the monomial over the nonzero field elements, by enumeration."""
    field = fq_default_ctx(2, p, "x")
    answer = field.zero()
    for i in range(1, 1 << p):
        x = field([(i >> j) & 1 for j in range(p)])
        answer += x**exponent
    return bits(answer)


def literal_series(labels, length):
    """Direct power sums via the geometric sum test, with a common Pell pair."""
    moduli = [(1 << p)-1 for p in labels]
    a, b = 1, 0
    modulus = prod(moduli)
    answer = bytearray(length)
    for n in range(length):
        answers = sum(a % m == 0 for m in moduli)
        assert answers <= 1
        answer[n] = answers
        a, b = (2*a+3*b) % modulus, (a+2*b) % modulus
    return answer


def at_point(seq, z):
    """Evaluate the finite time polynomial in 8-bit chunks."""
    blocks = [z-z]
    for i in range(8):
        power = z**i
        blocks += [v+power for v in blocks]
    packed = np.packbits(np.frombuffer(seq, np.uint8), bitorder="little")
    value = z-z
    shift = z**8
    for block in packed[::-1]:
        value = value*shift+blocks[block]
    return value/(1+z**len(seq))


def recurrence_checks():
    for p in (3, 5, 7, 11):
        m = (1 << p)-1
        a = 2
        for k in range(p+1):
            assert moment(p, a) == int(a == 0)
            a = (2*a*a-1) % m

    labels = list(range(3, 20, 2))
    primes = [p for p in labels if fmpz((1 << p)-1).is_prime()]
    length = 1 << (labels[-1]-1)
    seq = literal_series(labels, length)
    expected = bytearray(length)
    for p in primes:
        start = 1 << (p-2)
        expected[start::2*start] = bytes([1])*(length//(2*start))
    assert seq == expected
    prefix = np.bitwise_xor.accumulate(np.frombuffer(seq, np.uint8))
    for mask in range(1 << len(labels)):
        endpoint = sum(1 << (p-2) for j, p in enumerate(labels) if (mask >> j) & 1)
        assert prefix[endpoint] == sum((endpoint >> (p-2)) & 1 for p in primes) % 2

    indices = np.flatnonzero(np.frombuffer(seq, np.uint8))
    for r in DEGREES:
        z, columns, _ = field_readout(r)
        series = at_point(seq, z)
        assert bits(series) == reduce(xor, (columns[p % r] for p in primes))
    print("Literal Pell times, signals, prefix subsets, fields", length, len(indices),
          1 << len(labels), len(DEGREES))

    # For exponents above 103, exercise the full readout on genuine hits.
    actual = [p for p in range(107, 1322) if fmpz(p).is_prime()]
    hits = individual(actual)
    assert hits == [107, 127, 521, 607, 1279]
    for end in (4, 20, 80):
        labels = actual[:end]
        answers = compressed(labels)
        assert answers == [p for p in hits if p in labels] and len(answers) <= 3
        assert recover(np.array(labels), inject(answers)) == answers
    print("Independent LL controls", len(actual), hits)


def compressed(labels):
    """Read one time per label, retaining a shared residue only for pending tests."""
    moduli = [(fmpz(1) << p)-1 for p in labels]
    packet = prod(moduli)
    trace = fmpz(4)
    step = 0
    hits = []
    for p, m in zip(labels, moduli):
        for _ in range(p-2-step):
            trace = (trace*trace-2) % packet
        step = p-2
        if trace % m == 0:
            hits.append(p)
        packet //= m
        if packet != 1:
            trace %= packet
    return hits


def benchmark():
    labels = [p for p in range(521, 948) if fmpz(p).is_prime()]
    assert len(labels) == 64
    for width in (4, 16, 64):
        chosen = labels[:width]
        target = [p for p in (521, 607) if p <= chosen[-1]]
        expected = prod((1 << p)-1 for p in target)
        methods = (individual, compressed, pooled)
        times = {f: [] for f in methods}
        for turn in range(5):
            for f in methods[turn % 3:]+methods[:turn % 3]:
                start = process_time_ns()
                value = f(chosen)
                times[f].append((process_time_ns()-start)/1e6)
                if f == pooled:
                    assert value[0] == expected
                else:
                    assert value == target
        print("Width and median CPU ms, individual, shrinking, two gcds", width,
              *(round(median(times[f]), 4) for f in methods))


def lift(residues):
    value, modulus = 0, 1
    for r, residue in residues.items():
        value += modulus*((residue-value)*pow(modulus, -1, r) % r)
        modulus *= r
    return value-modulus if 2*value > modulus else value


def recover(labels, reads):
    """Recover up to three distinct hits. Request more fields on heavy collisions."""
    assert len(reads) in (len(FIRST_READ), len(DEGREES))
    assert WIDTH % 2 == 0 and 4*prod(FIRST_READ) > WIDTH**3
    assert prod(DEGREES) > 3*WIDTH**4
    start = int(labels[0])
    assert start > max(DEGREES) and int(labels[-1])-start <= 2*WIDTH
    bins = {}
    for r, value in zip(DEGREES, reads):
        mask = decode(value, field_readout(r)[2])
        bins[r] = [((j-start)*pow(2, -1, r)-WIDTH//2) % r
                   for j in range(1, r) if mask & (1 << j)]
    count = max(map(len, bins.values()))
    if not count:
        return []
    if count > 3 or any((len(row)-count) % 2 for row in bins.values()):
        return None
    clear = {r: sum(row) for r, row in bins.items() if len(row) == count}
    if prod(clear) <= 3*WIDTH:
        return None
    total = lift(clear)
    polynomials = {}
    for r, row in bins.items():
        if len(row) < count:
            repeated = (total-sum(row))*pow(2, -1, r) % r
            row.extend([repeated, repeated])
        polynomials[r] = prod(fmpz_poly([-x, 1]) for x in row)
    coefficients = [lift({r: int(poly[i]) for r, poly in polynomials.items()})
                    for i in range(count+1)]
    roots = fmpz_poly(coefficients).roots()
    hits = sorted(start+2*int(x)+WIDTH for x, _ in roots)
    if len(hits) != count:
        return None
    for p in hits:
        i = labels.searchsorted(p)
        if i == len(labels) or labels[i] != p:
            return None
    return hits if inject(hits)[:len(reads)] == reads else None


def inject(hits):
    """Produce the predicted field evaluations only for decoder validation."""
    reads = []
    for r in DEGREES:
        _, columns, _ = field_readout(r)
        reads.append(reduce(xor, (columns[p % r] for p in hits), 0))
    return reads


def check_joint_rank(labels, fields):
    """Every field reports the same total hit parity across its bins."""
    upper = 1 + sum(r-2 for r in fields)
    columns = []
    for p in labels[:1024]:
        column = 0
        for r in fields:
            value = field_readout(r)[1][int(p) % r]
            column = (column << r) | value
        columns.append(column)
    measured = binary_rank(columns)
    assert measured == upper
    print("Stored bits, sum of field ranks, joint rank", sum(fields),
          sum(r-1 for r in fields), measured)


def exhaustive_decoder():
    labels = np.array([107, 113, 127, 131, 137, 149, 151, 163, 179, 181])
    trials = 0
    for count in range(4):
        for hits in combinations(labels.tolist(), count):
            reads = inject(hits)
            assert recover(labels, reads) == list(hits)
            assert recover(labels, reads[:len(FIRST_READ)]) == list(hits)
            trials += 1
    print("Exhaustive decoder cases through three hits", trials)
    # All three differences collide in different sets of fields.
    hard = [332_194_529, 352_263_403, 386_593_237]
    assert all(fmpz(p).is_prime() for p in hard)
    reads = inject(hard)
    assert recover(np.array(hard), reads[:len(FIRST_READ)]) is None
    assert recover(np.array(hard), reads) == hard


def scalar_orbits(p):
    """Compute the unweighted Pell constant term by summing field traces."""
    m = (1 << p)-1
    z = fq_default_ctx(2, p, "z").gen()
    power = z**0
    traces = np.empty(m, np.uint8)
    for j in range(m):
        traces[j] = int(power.trace())
        power *= z
        assert power != 1 or j == m-1
    # a_{n+2} = 4 a_{n+1} - a_n, starting at 1, 2.
    exponents = np.empty((m+1)//2, np.int64)
    a, b = 1, 2
    for n in range(len(exponents)):
        exponents[n] = a
        a, b = b, (4*b-a) % m
    # One absolute trace per doubling orbit. Shorter orbit lengths divide
    # the odd integer p, so every distinct conjugate occurs an odd number of times.
    seen = bytearray(m)
    answers = []
    for j in range(1, m):
        if seen[j]:
            continue
        k = j
        while not seen[k]:
            seen[k] = 1
            k = 2*k % m
        indices = (j*exponents) % m
        answers.append(int(np.bitwise_xor.reduce(traces[indices])))
    assert all(seen[1:])
    return answers


def scalar_checks():
    for p in range(3, 16, 2):
        start = process_time_ns()
        answers = scalar_orbits(p)
        ms = (process_time_ns()-start)/1e6
        expected = int(fmpz((1 << p)-1).is_prime())
        assert sum(answers) % 2 == expected == int(bool(individual([p])))
        # Independently verify the first orbit without using the trace table.
        m = (1 << p)-1
        z = fq_default_ctx(2, p, "z").gen()
        value = z-z
        a, b = 1, 0
        for _ in range((m+1)//2):
            value += z**a
            a, b = (2*a+3*b) % m, (a+2*b) % m
        assert int(value.trace()) == answers[0]
        print("p, orbits, ones, first orbit, actual, scalar CPU ms",
              p, len(answers), sum(answers), answers[0], expected, round(ms, 3))


def orbit_test():
    """Check coefficient support, rank and rational compression on small primes."""
    z = field_readout(5)[0]
    assert z != 1 and z**31 == 1
    for p in (3, 5, 7, 13, 17):
        m = (1 << p)-1
        assert fmpz(m).is_prime()
        a, b = 1, 0
        coeffs = {}
        half = {}
        weight = z**0
        for n in range(m+1):
            assert (a*a-3*b*b) % m == 1 and (a, b) not in coeffs
            coeffs[a, b] = weight
            if n < (m+1)//2:
                assert a not in half
                half[a] = bits(weight)
            a, b = (2*a+3*b) % m, (a+2*b) % m
            weight *= z
        assert (a, b) == (1, 0)
        assert len(half) == (m+1)//2 and 1 in half and m-1 not in half
        assert half[0] == bits(z**((m+1)//4))
        # The axis blocks have rank one. The other connected components
        # have two rows and two columns, paired by negating the coordinates.
        rank = 2
        for (a, b), entry in coeffs.items():
            if 0 < a <= m//2 and 0 < b <= m//2:
                det = entry*coeffs[m-a, m-b]-coeffs[a, m-b]*coeffs[m-a, b]
                rank += 1+int(det != 0)
        assert rank == (m+1)//2-((m+1)//4-1)//31
        # Multiply by a sparse denominator, folding exponents modulo m.
        terms = [(0, 0), (1, 0), (0, 1), (2, 1)]
        numerator = {}
        for i, j in terms:
            for (a, b), value in coeffs.items():
                key = ((a+i) % m, (b+j) % m)
                numerator[key] = numerator.get(key, 0) ^ bits(value)
        count = sum(value != 0 for value in numerator.values())
        assert count >= len(terms)*(m+1-2*(len(terms)-1))
        # Differences of two force shared roots in adjacent quadratic factors.
        # This is the non-disjoint case in the one-dimensional bound.
        slots = np.zeros(m, np.uint8)
        for position, value in half.items():
            slots[position] = value
        for s in (2, 3, 4):
            rotated = [np.roll(slots, 2*j) for j in range(s)]
            exclusive = sum(row != 0 for row in rotated) == 1
            floor = m//(1 << s)-s*(isqrt(m)+1)-2*s
            assert all(np.count_nonzero(exclusive & (row != 0)) >= floor for row in rotated)
            result = reduce(xor, rotated)
            assert np.all(result[exclusive])
        print("p, orbit size, rank, 2D and 1D four-term support", p, m+1, rank, count,
              np.count_nonzero(result))


def census():
    from grid_census import DATA, GAMMA, pm1_model, range_data

    labels, depths, _, work = range_data()
    assert len(labels) == 2_328_349 and (int(labels[-1])-int(labels[0]))//2 <= WIDTH
    probs = (depths-1)/(GAMMA*labels)
    survival = pm1_model(DATA/"pm1prob.c")
    for p, row in work.items():
        if p <= labels[-1]:
            i = labels.searchsorted(p)
            assert labels[i] == p
            probs[i] /= survival(p, *row)
    print("Labels, interval, expected hits", len(labels), labels[0], labels[-1], probs.sum())
    assert .77999 < probs.sum() < .78001
    for r in (3, 5):
        groups = labels % r
        assert min(groups) > 0
        counts = np.bincount(groups)[1:]
        same = np.bincount(groups, weights=np.log1p(-2*probs))[1:]
        no_signal = np.prod((1+np.exp(same))/2)
        print("Field degree, class sizes, chance of odd class", r, counts, 1-no_signal)
    # Elementary symmetric sums of the odds give the probabilities of
    # exactly one, two and three hits, relative to the empty case.
    odds = probs/(1-probs)
    a = odds.sum()
    b = (odds**2).sum()
    c = (odds**3).sum()
    empty = np.exp(np.log1p(-probs).sum())
    terms = empty*np.array([a, (a*a-b)/2, (a**3-3*a*b+2*c)/6])
    print("Probabilities of 1, 2, 3, total, higher counts", terms, terms.sum(), 1-empty-terms.sum())
    assert prod(FIRST_READ[-5:]) > 3*WIDTH
    collision = 0.
    for r in FIRST_READ[-5:]:
        sums = np.bincount(labels % r, weights=odds)
        collision += empty*a*float(sums@sums)/2
    print("Triple collision upper bound, guaranteed modeled coverage", collision, terms.sum()-collision)
    for fields in (FIRST_READ, DEGREES):
        check_joint_rank(labels, fields)
    answers = [int(labels[i]) for i in (0, len(labels)//2, -1)]
    reads = inject(answers)
    start = process_time()
    assert recover(labels, reads[:len(FIRST_READ)]) == answers
    assert recover(labels, reads) == answers
    print("Injected triple and decoding CPU seconds", answers, process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    ctx.threads = 1
    start = process_time()
    recurrence_checks()
    exhaustive_decoder()
    scalar_checks()
    orbit_test()
    benchmark()
    census()
    print("CPU seconds", process_time()-start)
