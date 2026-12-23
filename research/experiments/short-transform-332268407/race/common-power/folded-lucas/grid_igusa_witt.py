"""Filtered unit-root distributions, sparse readout and Hankel determinant checks."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_run_theta import odd_pairs
from proth_diffusion_character import reduced
from proth_diffusion_orbit_trace import unit_root, negative_log_quarter

BITS = 6
LIMIT = 1 << BITS
MASK = (1 << LIMIT)-1
# A primitive binary polynomial at each tested odd degree.
POLYS = {1: 3, 3: 11, 5: 37, 7: 131, 9: 529, 11: 2053, 13: 8219, 15: 32771}


def bits(value):
    while value:
        low = value & -value
        yield low.bit_length()-1
        value ^= low


def multiply(a, b):
    """Binary polynomial multiplication, truncated at W^LIMIT."""
    if a.bit_count() < b.bit_count():
        a, b = b, a
    result = 0
    for k in bits(b):
        result ^= a << k
    return result & MASK


def artin_hasse():
    series = 1
    for k in range(1, LIMIT, 2):
        exponent = -int(fmpz(k).moebius_mu()) * pow(k, -1, LIMIT) % LIMIT
        for j in bits(exponent):
            series ^= series << (k << j)
            series &= MASK
    return series


def splitting(series):
    """Return [t^k]G(W,t), including all the active nonlinear Witt terms."""
    coeff = [1]+[0]*(LIMIT-1)
    for d, gamma in reduced(BITS).items():
        for j in bits(gamma):
            assert (1 << j) >= d
            for t in range(LIMIT-1, -1, -1):
                for k in bits(series):
                    if k*d > t or k << j >= LIMIT:
                        break
                    if k:
                        coeff[t] ^= (coeff[t-d*k] << (k << j)) & MASK
    return coeff


def transfer(series):
    g = splitting(series)

    def term(i, j, shift):
        k = 2*i-j+shift
        if not 0 <= k < LIMIT:
            return 0
        # Conjugate by W^i. Each row now has order at least i+shift.
        return ((g[k] >> k) << (i+shift)) & MASK

    def build(shift):
        return [[term(i, j, shift) for j in range(LIMIT)] for i in range(LIMIT)]

    return build(0), build(1)


def times(left, right):
    rows = []
    for row in left:
        output = [0]*LIMIT
        for k, a in enumerate(row):
            if a:
                for j, b in enumerate(right[k]):
                    if b:
                        output[j] ^= multiply(a, b)
        rows.append(output)
    return rows


def traces(left, right, end):
    step = times(left, right)
    current = left
    for m in range(end+1):
        value = 0
        for i, row in enumerate(current):
            value ^= row[i]
        yield value
        if m < end:
            current = times(step, current)


def field(degree, poly):
    """Kloosterman sums by cyclic convolution, independent of the transfer."""
    q = 1 << degree
    period = q-1
    powers = []
    x = 1
    for _ in range(period):
        powers.append(x)
        x <<= 1
        if x >= q:
            x ^= poly
    assert x == 1 and len(set(powers)) == period
    trace = []
    for i in range(period):
        bit = 0
        for j in range(degree):
            bit ^= powers[(i << j) % period]
        assert bit in (0, 1)
        trace.append(bit)
    signs = nmod_poly([1-2*t for t in trace], 65537)
    conv = signs*signs
    values = []
    cube_inverse = pow(3, -1, period)
    for i in range(period):
        a = (-int(conv[i])-int(conv[i+period])) % 65537
        if a > 32768:
            a -= 65537
        assert a*a <= 4*q
        assert (a % 3 != 0) == bool(trace[i*cube_inverse % period])
        if a % 3:
            values.append(a)
    return values


def field_checks(values, series):
    powers = [1]
    for _ in range(1, LIMIT):
        powers.append(multiply(powers[-1], series))
    checks = selected = 0
    for degree, poly in POLYS.items():
        q = 1 << degree
        traces_by_field = field(degree, poly)
        cached = {}
        total = 0
        for a in traces_by_field:
            if a not in cached:
                root = unit_root(a, q, BITS)
                cached[a] = powers[negative_log_quarter(root, BITS)]
            total ^= cached[a]
        assert total == values[degree//2]
        checks += q-1
        selected += len(traces_by_field)
    print("Parameters, filtered parameters, matching distributions", checks, selected, len(POLYS))


def reader(value, precision, c):
    multipliers = (4, 3, 2) if c == 1 else (4, 3, 1)
    result = 0
    for j in range(precision):
        for a in multipliers:
            k = (a << (precision-2))-(1 << j)
            if k >= 0:
                result ^= value >> k & 1
    return result


def direct(m, precision):
    """Factor the admissible complements to recover the two parities."""
    n = 1 << (2*m+3)
    out = {1: 0, 3: 0}
    for z in range(1, isqrt(n)+1, 2):
        if not z % 3:
            continue
        label = z if z % 4 == 1 else -z
        if (label-1) % (1 << precision):
            continue
        c = ((label-1) >> precision) & 3
        if c & 1:
            out[c] ^= int(odd_pairs(n-z*z))
    return out


def reader_checks(values):
    tested = ones = 0
    for m in range(2, len(values)):
        for precision in range(3, min(BITS, 2*m-1)+1):
            for c, bit in direct(m, precision).items():
                assert reader(values[m], precision, c) == bit
                tested += 1
                ones += bit
    print("Reader comparisons against divisor parity, ones", tested, ones)


def determinant(rows):
    """Subset expansion of a small determinant in characteristic two."""
    accum = {0: 1}
    for row in rows:
        following = {}
        for mask, x in accum.items():
            for i, a in enumerate(row):
                if (mask >> i) & 1:
                    continue
                key = mask | (1 << i)
                following[key] = following.get(key, 0) ^ multiply(x, a)
        accum = following
    return accum[(1 << len(rows))-1]


def hankel(values):
    checked = 0
    for start in range(4):
        for n in range(1, 6):
            order = n*(n-1)//2+start*n*n+n*(n-1)*(2*n-1)//3
            if order >= LIMIT:
                break
            rows = [values[start+j:start+j+n] for j in range(n)]
            actual = determinant(rows)
            assert actual & -actual == 1 << order
            checked += 1
    print("Hankel valuations checked", checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    series = artin_hasse()
    values = list(traces(*transfer(series), 14))
    field_checks(values, series)
    reader_checks(values)
    hankel(values)
    print("CPU seconds", round(process_time()-start, 3))
