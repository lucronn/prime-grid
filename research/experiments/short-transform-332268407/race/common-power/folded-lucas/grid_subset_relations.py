"""Carry the shared Proth power as an integer lattice of polynomial relations."""
from itertools import combinations, combinations_with_replacement
from math import gcd, lcm, prod
from random import Random
from time import process_time

from flint import ctx, fmpz, fmpz_mat, fmpz_poly

from grid_subset_budget import common_bits, loss, trial_count
from grid_subset_round import BITS, COUNT, K, M, Q, build, decode


def initial(modulus, value, degree):
    rows = [[modulus]+[0]*degree]
    for j in range(degree):
        rows.append([0]*j+[-value, 1]+[0]*(degree-1-j))
    return fmpz_mat(rows).lll()


def polar(left, right):
    """Even part of left(X) right(-X), compressed in Y=X²."""
    output = [0]*len(left)
    for i, x in enumerate(left):
        for j in range(i % 2, len(right), 2):
            output[(i+j)//2] += x*right[j] if i % 2 == 0 else -x*right[j]
    return output


def polarized_step(basis):
    rows = basis.tolist()
    products = [polar(a, b) for a, b in combinations_with_replacement(rows, 2)]
    reduced = fmpz_mat(products).lll().tolist()
    return fmpz_mat(reduced[-len(rows):])


def contracted_step(basis, multiplier=1):
    """Keep F(multiplier X²), then restore degree by monic shifts."""
    d = basis.ncols()-1
    assert d >= 2
    half = d//2
    rows = basis.tolist()
    if multiplier == 1:
        odd = fmpz_mat([row[1::2] for row in rows])
        even = fmpz_mat([row[::2] for row in rows])
        hnf, transform = odd.hnf(transform=True)
        assert hnf.tolist()[-half-1:] == [[0]*odd.ncols()]*(half+1)
        compressed = (transform*even).tolist()[-half-1:]
    else:
        for j in range(half+1):
            rows.append([0]*(2*j)+[-multiplier**j]+[0]*(d-2*j))
        _, transform = fmpz_mat(rows).hnf(transform=True)
        compressed = [row[d+1:] for row in transform.tolist()[-half-1:]]
    shorter = fmpz_mat(compressed).lll()
    lead, combine = fmpz_mat([[row[-1]] for row in shorter.tolist()]).hnf(transform=True)
    assert lead[0, 0] == 1
    monic = (combine*shorter).tolist()[0]
    extended = [row+[0]*(d-half) for row in shorter.tolist()]
    for j in range(1, d-half+1):
        extended.append([0]*j+monic+[0]*(d-half-j))
    return fmpz_mat(extended).lll()


def projection(basis):
    return [int(sum(row[::2])-sum(row[1::2])) for row in basis.tolist()]


def validate(basis, x, modulus):
    assert abs(basis.det()) == modulus
    for row in basis.tolist():
        value = 0
        for c in reversed(row):
            value = (value*x+c) % modulus
        assert value == 0
    assert gcd(*projection(basis)) == gcd(int(x)+1, modulus)


def divisors(factors):
    values = [1]
    for p in factors:
        values += [v*p for v in values]
    return values[1:]


def sample_grids():
    for pair in combinations((7, 13, 19, 31, 37), 2):
        start = 6*((prod(pair)**4).bit_length()//6+1)
        for m in range(start, start+36, 6):
            yield pair, m
    yield (7, 13, 19), 72
    yield (7, 13, 31), 48
    yield (7, 13, 31, 61), 96


def run_grids():
    counts = [0]*4
    steps = total = common = shortest_zero = shortest_extra = 0
    for factors, m in sample_grids():
        r = prod(factors)
        assert r**4 < 1 << m and m % 6 == 0
        labels = [1+(r**3*v << m) for v in divisors(factors)]
        total += len(labels)
        modulus = lcm(*labels)
        common += modulus != prod(labels)
        hits = [n for n in labels if fmpz(n).is_prime()]
        counts[len(hits)] += 1
        start = pow(3, r**4, modulus)
        for step in (polarized_step, contracted_step):
            x = 3 if step == contracted_step else start
            basis = initial(modulus, x, 2)
            validate(basis, x, modulus)
            if step == contracted_step:
                for bit in bin(r**4)[3:]:
                    factor = 3 if bit == "1" else 1
                    basis = contracted_step(basis, factor)
                    x = factor*x*x % modulus
                    validate(basis, x, modulus)
                    steps += 1
                assert x == start
            for _ in range(m-1):
                basis = step(basis)
                x = x*x % modulus
                validate(basis, x, modulus)
                steps += 1
            reads = projection(basis)
            assert gcd(*reads) == prod(hits)
            if step == contracted_step:
                shortest_zero += reads[0] == 0
                shortest_extra += gcd(modulus, reads[0]) != prod(hits)
    print("Grids by hit count, labels, noncoprime grids, step checks", counts, total, common, steps)
    print("Single first-row zeros and wrong gcds", shortest_zero, shortest_extra)


def timing():
    r = 7*13*31
    m = 48
    labels = [1+(r**3*v << m) for v in divisors((7, 13, 31))]
    modulus = lcm(*labels)
    start = pow(3, r**4, modulus)
    target = prod(n for n in labels if fmpz(n).is_prime())
    print("Timing modulus bits, individual bit lengths", modulus.bit_length(),
          [n.bit_length() for n in labels])
    for d in (2, 3, 4, 6):
        for step in (polarized_step, contracted_step):
            basis = initial(modulus, start, d)
            max_width = total_bits = 0
            cost = 0
            for _ in range(m-1):
                begin = process_time()
                basis = step(basis)
                cost += process_time()-begin
                sizes = [int(c).bit_length() for c in basis.entries()]
                max_width = max(max_width, max(sizes))
                total_bits += sum(sizes)
            assert gcd(*projection(basis)) == target
            print(d, step.__name__, "max coefficient bits, mean total bits, seconds",
                  max_width, round(total_bits/(m-1)), round(cost, 6))
    for moduli in ([modulus], labels):
        initial_values = [(fmpz(start % n), fmpz(n)) for n in moduli]
        begin = process_time()
        for _ in range(500):
            final = []
            for x, n in initial_values:
                for _ in range(m-1):
                    x = x*x % n
                final.append(gcd(int(x)+1, int(n)))
        assert prod(final) == target
        print("Direct moduli and seconds", len(moduli), (process_time()-begin)/500)


def sparse_read(residue, r):
    """For at most two hits the product residue alone determines the rounding."""
    c = pow(2, M, K)*pow(r, 3, K) % K
    a = 1+c
    assert Q-1 == 4*13**2*367*541
    assert all(pow(a, (Q-1)//p, Q) != 1 for p in (2, 13, 367, 541))
    count = next((i for i in range(3) if pow(a, i, Q) == residue % Q), None)
    if count is None:
        return None
    lam = c*pow(a, -1, K) % K
    z = residue*pow(a, -count, K) % K
    first = (z-1)//Q*pow(lam, -1, Q) % Q
    head, remainder = divmod(z-1-Q*lam*first, Q**2)
    assert remainder == 0
    second = (2*head+lam*first-lam**2*first**2)*pow(lam-lam**2, -1, Q) % Q
    return -3*r*(count-Q*first+Q**2*((first+second)*pow(2, -1, Q) % Q)) % K


def read_window(low, residue, r, inverse):
    """Use two disjoint windows of the prime product to get the original 82 bits."""
    mask_mod = 1 << (r.bit_length()+COUNT)
    first = low*inverse % mask_mod
    count = first % Q
    assert count < 1 << COUNT
    c = pow(2, M, K)*pow(r, 3, K) % K
    lam = c*pow(1+c, -1, K) % K
    delta = (first-count) % K
    normalized = residue*pow(1+c, -count, K) % K
    second = (delta*delta-2*(normalized-1-lam*delta)*pow(lam, -2, K)) % K
    return -3*r*(count-delta+second) % K


def windows():
    factors, _ = build()
    r = prod(factors)
    width = r.bit_length()+COUNT
    assert width < M
    mod = 1 << width
    c = pow(2, M, K)*pow(r, 3, K) % K
    scale = pow(r, 3, mod)
    inverse = int(pow(fmpz(scale), -1, fmpz(mod)))
    rng = Random(2026121882)
    cases = 0
    for n in (0, 1, 2, 3, 4, 11, 31, 101):
        for _ in range(4):
            masks = sorted(rng.sample(range(1, 1 << COUNT), n))
            vals = [prod(p for i, p in enumerate(factors) if x >> i & 1) for x in masks]
            residue = prod((1+c*v) % K for v in vals) % K
            # Independently build the low window by multiplying in the two-word ring.
            high = 0
            for v in vals:
                high = (high+scale*v) % mod
            got = read_window(high, residue, r, inverse)
            assert got == -3*sum(r//v for v in vals) % K
            assert sparse_read(residue, r) == (got if n <= 2 else None)
            assert decode(got, Q, COUNT) == (n, masks if n <= 2 else None)
            cases += 1
    print("Planted checks, binary window width", cases, width)


def moments(polys, limit, modulus):
    """Check whether the constant moment is forced to zero over Q."""
    rows = []
    cols = 0
    previous = []
    for i, poly in enumerate(polys):
        size = 4*limit-1 if i+1 < len(polys) else 2*limit
        shared = previous[::2]
        current = shared+list(range(cols, cols+size-len(shared)))
        cols += size-len(shared)
        for shift in range(size-poly.degree()):
            row = [0]*cols
            for j, coefficient in enumerate(poly.coeffs()):
                row[current[shift+j]] = coefficient
            rows.append(row)
        previous = current
    for row in rows:
        row.extend([0]*(cols-len(row)))
    matrix = fmpz_mat(rows)
    rank = matrix.rank()
    if fmpz_mat(rows+[[1]+[0]*(cols-1)]).rank() != rank:
        return False
    # Pivot rows after integer row operations still annihilate the true moments.
    pivots = [next(x for x in row if x) for row in matrix.hnf().tolist() if any(row)]
    assert len(pivots) == rank and prod(pivots) % modulus == 0
    return True


def moment_checks():
    x = fmpz_poly([0, 1])
    checked = 0
    for modulus in (17*41, 13**2*19, 29*37*43):
        for seed in (2, 3, 5, 7, 11):
            y = seed
            polys = []
            for i in range(6):
                z = y*y % modulus
                poly = (x*x-(z+modulus)) if i % 2 == 0 else (x-(y+modulus))
                poly *= x-(modulus+i+2)
                assert poly(y) % modulus == 0
                polys.append(poly)
                y = z
            assert moments(polys, 3, modulus)
            assert not moments([f*(x-1) for f in polys], 4, modulus)
            checked += 1
    print("Moment systems and root-of-unity controls", checked)


def budget():
    block = 80
    max_degree = 2**20
    blocks = M//block
    fixed = common_bits()
    for n, free, sparse in ((trial_count(), 23, 6), (22_300_222, 25, 60)):
        count = (n+(1 << (COUNT-free))-1)//(1 << (COUNT-free))
        bits = count*(M+(3*COUNT+1)*BITS)-loss(free, fixed)
        assert 2**(block-1) > 16*max_degree*bits
        dense = bits//4-11*(max_degree+1)*block
        largest = bits//(4*sparse-1)-11*block
        print("Selected, lcm bit floor, blocks", n, bits, blocks)
        for name, charged in (("fixed slots", dense), ("largest coefficient", largest)):
            years = 2*blocks*charged/(8*320*10**9*365*86400)
            assert years > 1
            print(name, "mean GB and dense transfer years", charged/(8*block*10**9), years)


if __name__ == "__main__":
    ctx.threads = 1
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run_grids()
    timing()
    windows()
    moment_checks()
    budget()
