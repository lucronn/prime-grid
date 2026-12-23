"""Exact simultaneous checks on binary masks of the physical ternary cells."""
from time import process_time

import numpy as np
from flint import ctx, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx, nmod_poly

from grid_record_ternary import X, fractions, gather, graph
from grid_run_theta import odd_pairs


def normalized(h):
    """Find the row annihilator and replay it, retaining the normalized output."""
    q = 3**h
    b = q//3
    edges, values, source = graph(h)
    bound = len(edges)-b+2
    a, middle, c = np.ascontiguousarray(edges.T)
    f = np.random.default_rng(447).integers(0, 256, len(edges), dtype=np.uint8)
    samples = np.empty(2*bound, np.uint8)
    for j in range(len(samples)):
        samples[j] = f[source]
        f = f[a] ^ f[middle] ^ f[c]
    poly = X**0
    for j in range(8):
        extra = fractions((samples >> j) & 1)[0]
        poly = poly*extra//poly.gcd(extra)
    assert poly.degree() <= bound and poly[0] and not poly(1)

    log = np.full(q, -1, np.int64)
    for j in range(b):
        log[pow(4, j, q)] = j
    sites = log[(8-values) % q]
    assert sites.min() >= 0
    relation = np.zeros(len(values), np.uint8)
    rows = np.empty((poly.degree(), b), np.uint8)
    path = gather(edges, source)
    for i in range(poly.degree()+1):
        state = next(path)
        if poly[i]:
            relation ^= state
        if i:
            rows[i-1] = np.bincount(sites[state != 0], minlength=b) & 1
            rows[i-1, 1] ^= 1
    assert not relation.any()
    return poly, rows


def separate(factors, h):
    """Check distinct roots stay distinct under all powers of three."""
    radical = X**0
    limit = h-1
    for factor, _ in factors:
        radical *= factor
        degree = factor.degree()
        n = 1
        while degree % 3 == 0:
            degree //= 3
            n += 1
        limit = max(limit, n)
    for _ in range(limit):
        coeffs = radical.coeffs()
        a, b, c = (nmod_poly(coeffs[j::3], 2) for j in range(3))
        radical = a**3 + X*b**3 + X**2*c**3 + X*a*b*c
    assert radical.gcd(radical.derivative()).is_one()


def physical(denominator, rows):
    """Order of each primitive Fourier coefficient times the orbit length."""
    v = rows.shape[1]//3
    cyclotomic = fmpz_mod_poly_ctx(2)([int(j % v == 0) for j in range(2*v+1)])
    field = fq_default_ctx(modulus=cyclotomic)
    ring = fq_default_poly_ctx(field)
    reduced = rows[:, :2*v] ^ np.tile(rows[:, 2*v:], (1, 2))
    series = ring([field(row.tolist()) for row in reduced])
    den = ring(list(map(int, denominator.coeffs())))
    num = (den*series).truncate(den.degree())
    return 2*v*(den.degree()-den.gcd(num).degree())


def rank(columns, modulus):
    pivots = {}
    for column in columns:
        bits = int.from_bytes(bytes(map(int, (column % modulus).coeffs())), "little")
        while bits:
            j = bits.bit_length()
            if j not in pivots:
                pivots[j] = bits
                break
            bits ^= pivots[j]
    return len(pivots)


def frozen(denominator, factors, rows, previous):
    """All pairs of siblings and a lower bound valid for every fresh mask."""
    b = rows.shape[1]
    v = b//3
    columns = rows.T ^ np.roll(rows.T, -v, axis=0)
    nums = [(denominator*nmod_poly(col.tolist(), 2)).truncate(denominator.degree())
            for col in columns]
    orders = [denominator.degree()-denominator.gcd(num).degree() for num in nums]
    lower = 0
    for factor, power in factors:
        if power*factor.degree() < 2*v or (previous % factor).is_zero():
            continue
        modulus = factor.reverse()**power
        if rank(nums[:2*v], modulus) == 2*v:
            lower += factor.degree()
    assert 0 < lower <= min(orders)
    return lower, min(orders), max(orders)


def check_direct(h, denominator, rows, fresh, total):
    """Independent divisor counts and scalar recurrence fits on small grids."""
    b = rows.shape[1]
    for m in range(1, min(len(rows), 11)+1):
        expected = np.zeros(3*b, np.uint8)
        for t in range(1, 2**(m+2), 2):
            n = 2**(2*m+3)-t*t
            if n > 0 and t % 3 and odd_pairs(n):
                expected[n % (3*b)] ^= 1
        assert np.array_equal(rows[m-1], [expected[pow(4, m+j, 3*b)] for j in range(b)])
    if h > 4:
        return
    order = denominator.degree()
    taps = np.flatnonzero(np.array(denominator.coeffs()[1:], np.uint8)) + 1
    data = np.empty((2*order*b, b), np.uint8)
    data[:order] = rows
    for j in range(order, len(data)):
        data[j] = np.bitwise_xor.reduce(data[j-taps])
    i = np.arange(len(data))
    first = data[i, (-i-1) % b]
    second = data[i, (b//3-i-1) % b]
    assert fractions(first ^ second)[0].degree() == fresh
    assert fractions(first)[0].degree() == total


def main():
    ctx.threads = 1
    start = process_time()
    total = 0
    previous = X**0
    print("h, row, fresh, singleton, subsequence lower bound, frozen pair min/max")
    for h in range(2, 7):
        poly, rows = normalized(h)
        factors = poly.factor()[1]
        separate(factors, h)
        denominator = poly.reverse()
        fresh = physical(denominator, rows)
        total += fresh
        lower, low, high = frozen(denominator, factors, rows, previous)
        check_direct(h, denominator, rows, fresh, total)
        print(h, poly.degree(), fresh, total, lower, low, high)
        previous = poly
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
