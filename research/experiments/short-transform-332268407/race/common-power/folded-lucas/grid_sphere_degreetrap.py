"""Sharp subfield filters and a direct outside-mass check using Prime Grid."""
from collections import defaultdict
from math import gcd, isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_poly

from grid_igusa_witt import POLYS
from grid_record_level7_predict import LAST, WIDTH, pixels
from grid_sphere_liftmarks import direct_pair, mark
from grid_sphere_tracegroup import square_parts, traces
from grid_translate_family import E, R
from proth_diffusion_orbit_trace import negative_log_quarter, unit_root


def representatives(source, odd_degree):
    """One monomial per doubling orbit on subfield-indicator exponents."""
    order = (1 << odd_degree)-1
    step = (1 << source)-1
    count = order//step
    seen = set()
    exponents = []
    for a in range(count):
        if a in seen:
            continue
        exponents.append(a*step)
        while a not in seen:
            seen.add(a)
            a = 2*a % count
    assert len(exponents)*odd_degree == sum(
        gcd(count, (1 << i)-1) for i in range(odd_degree))
    return exponents


def trace_table(degree):
    """All signed Kloosterman traces in generator order via cyclic convolution."""
    order = (1 << degree)-1
    polynomial = (1 << 18)+129 if degree == 18 else POLYS[degree]
    powers = np.empty(order, dtype=np.int64)
    x = 1
    for i in range(order):
        powers[i] = x
        x <<= 1
        if x > order:
            x ^= polynomial
    assert x == 1 and len(np.unique(powers)) == order
    indices = np.arange(order, dtype=np.int64)
    field_trace = np.zeros(order, dtype=np.int64)
    for _ in range(degree):
        field_trace ^= powers[indices]
        indices = (2*indices) % order
    assert np.all(field_trace < 2)
    signs = nmod_poly((1-2*field_trace).tolist(), 65537)
    conv = np.array((signs*signs).coeffs(), dtype=np.int64)
    values = -conv[:order]
    values[:-1] -= conv[order:]
    values = (values+32768) % 65537-32768
    assert np.max(values**2) <= 4*(order+1)
    assert np.all(values % 4 == 1)
    return powers, values


def algebraic_degree(powers, values, degree):
    """Boolean Möbius transform, using zero at the zero parameter."""
    coefficients = np.zeros(1 << degree, dtype=np.uint8)
    coefficients[powers] = values
    for i in range(degree):
        block = 1 << i
        parts = coefficients.reshape(-1, 2*block)
        parts[:, block:] ^= parts[:, :block]
    return max(int(i).bit_count() for i in np.flatnonzero(coefficients))


def filtered_moment(degree, source, values, powers, weights, logs):
    bit = (source-1)//2
    cubes = 3*np.arange(len(powers)) % len(powers)
    receiver = (values[cubes] % 3 != 0) & ((logs[cubes] & bit) == bit)
    assert np.bitwise_xor.reduce(weights[receiver]) == 1
    assert algebraic_degree(powers, receiver, degree) == source


def check_extension(source, multiplier):
    degree = source*multiplier
    twos = multiplier & -multiplier
    odd_degree = degree//twos
    enlarged_source = source*twos
    order = (1 << degree)-1
    norm = order//((1 << odd_degree)-1)
    period = ((1 << odd_degree)-1)//((1 << source)-1)
    sparse = representatives(source, odd_degree)
    exponents = [norm*e for e in sparse]
    assert max(e.bit_count() for e in exponents) == degree-enlarged_source

    powers, values = trace_table(degree)
    residues = np.arange(period, dtype=np.int64)
    weights = np.zeros(period, dtype=np.int64)
    for e in exponents:
        weights ^= powers[(residues*e) % order]
    weights = np.tile(weights, order//period)
    stride = order//((1 << enlarged_source)-1)
    expected = set()
    for t, n in traces(source+2):
        if mark(n):
            expected.add(direct_pair(t, 1 << source, multiplier)[1])
    actual = {t for t, n in traces(degree+2) if mark(n)}
    assert expected <= actual
    source_only = set()
    outside = set()
    trace_values, indices = np.unique(values, return_inverse=True)
    for t in trace_values:
        take = values == t
        selected = np.bitwise_xor.reduce(weights[take])
        enlarged = int(take[::stride].sum()) % 2
        assert selected == enlarged == int(t in expected)
        if selected:
            source_only.add(int(t))
        if selected ^ (int(take.sum()) % 2):
            outside.add(int(t))
    assert source_only == expected and outside == actual-expected

    coordinates = [negative_log_quarter(unit_root(int(t), 1 << degree, 8), 8)
                   for t in trace_values]
    logs = np.array(coordinates)[indices]
    first = enlarged_source
    receiver = (logs & first) == first
    assert np.bitwise_xor.reduce(weights[receiver]) == 1
    assert algebraic_degree(powers, receiver, degree) == first
    if multiplier % 2:
        filtered_moment(degree, source, values, powers, weights, logs)
    print("Source, multiplier, raw orbit terms, sparse terms, degree, image, outside",
          source, multiplier, period, len(exponents), degree-first, len(expected), len(outside))


def corrected_cofactor(n, square):
    p = n//(square*square)
    assert p >= 7
    while square % (p*p) == 0:
        square //= p*p
    return p if square % p else None


def viewer():
    groups = defaultdict(list)
    for t, n in traces(11):
        u = direct_pair(t, 512, 3)[1]
        groups[u % 64].append((t, n, u))
    singles = {r: rows[0] for r, rows in groups.items() if len(rows) == 1}
    source = {n for _, n, _ in singles.values()}
    squares = square_parts(29)
    rows = defaultdict(list)
    for u, n in traces(29):
        residue = u % 64
        if residue not in singles or u == singles[residue][2]:
            continue
        square = squares.get(abs(u), 1)
        rows[residue].append((corrected_cofactor(n, square), square))
    requests = {p for row in rows.values() for p, _ in row if p}
    withheld = source | {(1 << 29)-u*u for _, _, u in singles.values()}
    assert not withheld.intersection(requests)
    visible = pixels([p for p in requests if p <= LAST])
    above = {n: int(all(n % d for d in range(3, isqrt(n)+1, 2)))
             for n in requests if n > LAST}
    answers = {**visible, **above, None: 0}
    predicted = {}
    for residue, (t, n, u) in sorted(singles.items()):
        prime_hits = sum(answers[p] for p, s in rows[residue] if s == 1)
        extra = sum(answers[p] for p, s in rows[residue] if s > 1)
        inferred = int(residue == 1) ^ ((prime_hits+extra) % 2)
        predicted[n] = inferred
        print("Cell, source, lifted trace, outside, primes, extras, mark",
              residue, n, u, len(rows[residue]), prime_hits, extra, inferred)
    assert len(predicted) == 9 and all(mark(n) == bit for n, bit in predicted.items())
    assert all(fmpz(n).is_prime() == flag for n, flag in answers.items() if n)
    resolved = [n for n, bit in predicted.items()
                if bit and all(n % (d*d) for d in range(3, isqrt(n)+1, 2))]
    assert sorted(resolved) == sorted(n for n in source if fmpz(n).is_prime())
    verification = pixels(sorted(withheld))
    assert all(verification[n] == (n in resolved) for n in withheld)
    print("Viewer pixels, above, prime labels", len(visible), len(above), sorted(resolved))
    for n in (1759, (1 << 29)-21199**2):
        y, x = divmod(LAST-n, WIDTH)
        print("Example label and upper pixel", n, x, y)


def target():
    source = E-2
    assert R == 166_096_393 and source.bit_length() < R-2
    print("Minimum nonlinear depth at the original strip", R-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    for d, k in ((3, 3), (3, 5), (5, 3), (3, 6)):
        check_extension(d, k)
    viewer()
    target()
    print("CPU seconds", round(process_time()-started, 4))
