"""Test the Mersenne Pell inversion defect and its first signed moment."""

from statistics import median
from time import process_time_ns

from flint import arb, ctx, fmpz, fq_default_ctx
import numpy as np

from grid_census_pell import bits
from principal_mersenne import individual
from principal_mersenne_runs import rank as binary_rank


def twice_moment(p):
    """Twice sum(a_n for 1 <= n < 2^(p-1)), reduced modulo 2^p-1."""
    modulus = (fmpz(1) << p)-1
    trace = fmpz(4)
    difference = fmpz(1)
    for _ in range(p-2):
        trace, difference = (trace*trace-2) % modulus, (trace*difference+1) % modulus
    return (trace*difference) % modulus


def by_moment(labels):
    return [p for p in labels if twice_moment(p) == 0]


def independent_moment(p):
    """Evaluate a_L - a_(L-1) - 1 by exponentiating in the quadratic ring."""
    m = (1 << p)-1
    a, b = 2, 1
    for _ in range(p-1):
        a, b = (a*a+3*b*b) % m, (2*a*b) % m
    assert (a*a-3*b*b) % m == 1
    return (3*b-a-1) % m


def rank_field(matrix, p, modulus):
    """Multiply each row by 1,z,...,z^(p-1) and expand in the binary basis."""
    def rows():
        for row in matrix:
            for _ in range(p):
                yield int.from_bytes(row.astype("<u4").tobytes(), "little")
                row = (row << 1) ^ ((row >> (p-1))*modulus)
    dimension = binary_rank(rows())
    assert dimension % p == 0
    return dimension//p


def table(p):
    """T[k] = z^k + z^(-k) for the first half of the field indices."""
    z = fq_default_ctx(2, p, "z").gen()
    poly = (1 << p) + bits(z**p)
    half = 1 << (p-1)
    values = np.empty(half, dtype=np.uint32)
    last, current = 0, 2 ^ (poly >> 1)
    values[0] = 0
    # Multiply by z + z^(-1) via a left and a right polynomial shift.
    for i in range(1, half):
        values[i] = current
        left = (current << 1) ^ (poly if current & half else 0)
        right = (current ^ (poly if current & 1 else 0)) >> 1
        last, current = current, last ^ left ^ right
    assert current == last and not np.any(values[1:] == 0)
    for i in (1, half//2, half-1):
        assert values[i] == bits(z**i+z**(-i))
    return values, poly


def direct(p):
    """Generate the defect at one field node, with the n=0 term omitted."""
    values, poly = table(p)
    m = (1 << p)-1
    half = (m+1)//2
    indices = np.empty(half, np.uint32)
    a, b = 1, 2
    for n in range(half):
        indices[n] = min(a, m-a)
        a, b = b, (4*b-a) % m
    signal = np.bitwise_xor.reduce(values[indices[1:]])
    return int(signal), values, poly, indices


def check_node(p, signal):
    """Re-evaluate with field powers and the two-coordinate Pell recurrence."""
    m = (1 << p)-1
    z = fq_default_ctx(2, p, "z").gen()
    a, b = 2, 1
    total = 0
    exact = z-z
    for _ in range(1, (m+1)//2):
        total += a
        exact += z**a + z**(-a)
        a, b = (2*a+3*b) % m, (a+2*b) % m
    assert bits(exact) == signal
    assert 2*total % m == twice_moment(p)


def node_checks():
    for p in range(3, 24, 2):
        start = process_time_ns()
        signal, values, poly, indices = direct(p)
        elapsed = (process_time_ns()-start)/1e6
        if p <= 15:
            check_node(p, signal)
        m = (1 << p)-1
        prime = bool(fmpz(m).is_prime())
        assert (signal == 0) == prime  # Observed at this generator on these small inputs.
        assert (twice_moment(p) == 0) == prime
        parity = np.zeros(len(values), np.uint8)
        np.bitwise_xor.at(parity, indices[1:], 1)
        pairs = int(parity[1:].sum())
        assert pairs % 2 == 1-int(prime)
        assert (pairs == 0) == prime
        print("p, prime, nonzero coefficient pairs, generator value, CPU ms",
              p, prime, pairs, signal, round(elapsed, 3))
        if prime and p <= 17:
            width = 1 << ((p-1)//2)
            nodes = range(1, m) if p <= 7 else (1,)
            for j in nodes:
                selected = j*indices % m
                matrix = values[np.minimum(selected, m-selected)].reshape(width, width)
                assert rank_field(matrix, p, poly) == width
            print("Field ranks at p, nodes, width", p, len(nodes), width)


def overlap_checks():
    """Enumerate unsigned time indices and test membership irrespective of order."""
    for p in range(3, 24, 2):
        m = (1 << p)-1
        half = (m+1)//2
        values = np.empty(half, np.int64)
        a, b = 1, 0
        for n in range(half):
            values[n] = a
            a, b = (2*a+3*b) % m, (a+2*b) % m
        active = np.zeros(m, dtype=bool)
        active[values] = True
        x = np.flatnonzero(active)
        triples = np.count_nonzero(active[-x] & active[(1-2*x*x) % m])
        mirrored = np.count_nonzero((values[1:]+values[:0:-1]) % m == 0)
        prime = bool(fmpz(m).is_prime())
        assert triples == mirrored == (half-1 if prime else 0)
        assert active[2] and bool(active[-2] and active[-7]) == prime
        if p == 9:
            assert values[19] == m-2
        if p == 15:
            assert values[530] == m-7
        print("p, occupied, triples, mirrored, -2, -7", p, len(x), triples,
              mirrored, int(active[-2]), int(active[-7]))


def check_moments():
    checked = 0
    for p in range(3, 1322, 2):
        residue = twice_moment(p)
        assert residue == independent_moment(p)
        assert (residue == 0) == bool(individual([p]))
        checked += 1
    print("Odd exponents through 1321, independently computed moments", checked)

    # At small p, use the exact integer LL factor before reducing modulo M.
    cases = 0
    for p in range(3, 12, 2):
        half = 1 << (p-1)
        terms = [1, 2]
        while len(terms) < half:
            terms.append(4*terms[-1]-terms[-2])
        factor = terms[half//2]
        for r in range(1, 18, 2):
            value = sum(a**r for a in terms[1:])
            assert value > 0 and value % factor == 0
            cases += 1
    print("Exact odd moments divisible by the central term", cases)


def benchmark():
    labels = [p for p in range(521, 948) if fmpz(p).is_prime()]
    assert len(labels) == 64
    target = [p for p in labels if fmpz((fmpz(1) << p)-1).is_prime()]
    assert target == [521, 607]
    methods = (individual, by_moment)
    samples = {f: [] for f in methods}
    for turn in range(7):
        for f in (methods if turn % 2 == 0 else methods[::-1]):
            start = process_time_ns()
            hits = f(labels)
            samples[f].append((process_time_ns()-start)/1e6)
            assert hits == target
    single, moment = [median(samples[f]) for f in methods]
    print("64 cases, median CPU ms for LL, signed moment, ratio",
          round(single, 3), round(moment, 3), round(moment/single, 3))


def scale():
    ctx.prec = 128
    p = 332_192_807
    width = 1 << 29
    log_columns = p-30
    log_alpha = (2+arb(3).sqrt()).log()/arb(2).log()
    # If d < lower, then h = ceil((d+1)/2) <= h_max.
    h_max = 87_420_595
    lower = 2*h_max
    assert width-1 >= 2*lower
    assert 1+2*h_max*log_alpha < log_columns
    assert 1+2*(h_max+1)*log_alpha > log_columns
    print("Rank floor, log2 columns, log2 intersection bound",
          lower, log_columns, 1+2*h_max*log_alpha)
    # Height bound for rational identities, normalized by 2^(p-2).
    for exponent, saving in ((p, 27), (999_999_999, 28)):
        assert arb(exponent+1)/(1 << (saving+1)) < log_alpha
        assert arb(exponent+1)/(1 << saving) > log_alpha
        print("p, minimum binary depth, maximum saved layers vs LL",
              exponent, exponent-2-saving, saving)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    overlap_checks()
    node_checks()
    check_moments()
    benchmark()
    scale()
