"""Low-bit search and polynomially weighted AP sums for quadratic_projection.md."""

from collections import defaultdict
from itertools import combinations
from math import comb
from random import Random
from time import process_time

from flint import ctx, fmpz, nmod_mat

from cubic_orientation import crt
from quadratic_log import FIRST, M, P, SIZE, is_prime, scalar_log
from quadratic_queries import reduced_rows
from structure import primes_through

MOD = P**2
DEGREE = 5
RNG = Random(9281)
COEFFICIENTS = [RNG.randrange(MOD) for _ in range(2*DEGREE+1)]


def coordinates(i):
    """Integer lifts of the powers of i + theta*floor(i/p), theta^2=3."""
    y = i//P
    a, b = 1, 0
    output = [1]
    for _ in range(DEGREE):
        a, b = (a*i+3*b*y) % MOD, (a*y+b*i) % MOD
        output.extend((a, b))
    return output


def weight(i):
    return sum(c*v for c, v in zip(COEFFICIENTS, coordinates(i))) % MOD


def expansion():
    terms = {(0, 0): COEFFICIENTS[0]}
    for j in range(1, DEGREE+1):
        for b in range(j+1):
            c = COEFFICIENTS[2*j-1+b%2]
            terms[j-b, b] = c*comb(j, b)*3**(b//2) % MOD
    return terms


def prefix_polynomials():
    """Coefficients of sum_{0<=j<n} j^a as polynomials in n."""
    result = []
    for a in range(DEGREE+1):
        row = [0]*(a+1) + [1]
        for k, previous in enumerate(result):
            for j, c in enumerate(previous):
                row[j] -= comb(a+1, k)*c
        result.append([c*pow(a+1, -1, MOD) % MOD for c in row])
    return result


POLY = expansion()
PREFIX = prefix_polynomials()


def evaluate(coefficients, x):
    value = 0
    for c in reversed(coefficients):
        value = (value*x+c) % MOD
    return value


def shift_floor(poly, slope, intercept):
    """Substitute y + slope*j + intercept for the second variable."""
    shifted = defaultdict(int)
    for (a, b), c in poly.items():
        for k in range(b+1):
            base = c*comb(b, k)
            for l in range(b-k+1):
                shifted[a+l, k] += base*comb(b-k, l)*slope**l*intercept**(b-k-l)
    return {key: v % MOD for key, v in shifted.items() if v % MOD}


def floor_sum(n, step, start, modulus, poly):
    """Sum poly(j, floor((step*j+start)/modulus)) by transposing a lattice region."""
    if not n:
        return 0
    slope, step = divmod(step, modulus)
    intercept, start = divmod(start, modulus)
    if slope or intercept:
        poly = shift_floor(poly, slope, intercept)
    height = (step*(n-1)+start)//modulus
    prefix = [evaluate(row, n) for row in PREFIX]
    total = sum(c*prefix[a]*height**b for (a, b), c in poly.items())
    if not height:
        return total % MOD
    # Subtract the vertical differences above the staircase one row at a time.
    transposed = defaultdict(int)
    for (a, b), c in poly.items():
        for l in range(b):
            base = c*comb(b, l)
            for k in range(1, a+2):
                transposed[l, k] += base*PREFIX[a][k]
    correction = floor_sum(height, modulus, modulus-start+step-1, step, transposed)
    return (total-correction) % MOD


def raw_progression(start, step, n):
    poly = defaultdict(int)
    for (a, b), c in POLY.items():
        for k in range(a+1):
            poly[k, b] += c*comb(a, k)*step**k*start**(a-k)
    return floor_sum(n, step, start, P, poly)


def fixed_digit(start, step, n):
    """Independent finite differences on a single low-digit class."""
    assert step % P == 0
    values = [weight(start+step*j) for j in range(min(DEGREE+1, n))]
    total = 0
    for degree in range(len(values)):
        total += values[0]*comb(n, degree+1)
        values = [b-a for a, b in zip(values, values[1:])]
    return total % MOD


def protected(start, step, n, forbidden):
    """Exclude the two classes where the original target is divisible by p."""
    if n <= DEGREE+1:
        return sum(weight(i) for i in range(start, start+step*n, step)
                   if i % P not in forbidden) % MOD
    if step % P == 0:
        return 0 if start % P in forbidden else fixed_digit(start, step, n)
    total = raw_progression(start, step, n)
    for x in forbidden:
        j = (x-start)*pow(step, -1, P) % P
        if j < n:
            total -= fixed_digit(start+step*j, step*P, (n-1-j)//P+1)
    return total % MOD


def grouped(start, step, n, forbidden):
    return sum(fixed_digit(start+step*j, step*P, (n-1-j)//P+1)
               for j in range(min(n, P)) if (start+step*j) % P not in forbidden) % MOD


def zeros(d):
    scale = 29*pow(2, M, d)
    return [i for i in range(d) if (1+scale*(FIRST+6*i)**2) % d == 0]


def progression_checks():
    forbidden = zeros(P)
    assert forbidden == [1768, 3395]
    checks = 0
    for start in (0, 1, P-1, P+7, *forbidden):
        for step in (1, 7, P-1, P, P+1, 2*P, 31*37*64):
            for n in (0, 1, 5, 6, 7, 37, 173):
                direct = sum(weight(start+step*j) for j in range(n)
                             if (start+step*j) % P not in forbidden)
                assert direct % MOD == protected(start, step, n, forbidden)
                checks += 1
    for _ in range(64):
        step = RNG.randrange(1, 2**20)
        start = RNG.randrange(SIZE)
        n = min(113, (SIZE-1-start)//step+1)
        assert raw_progression(start, step, n) == sum(weight(start+step*j) for j in range(n)) % MOD
        checks += 1
    print("Direct AP controls, forbidden residues", checks, forbidden)
    for d in (1, 31, 37, 41, 31*37):
        start = process_time()
        roots = zeros(d)
        rows = [(r, d, (SIZE-1-r)//d+1, forbidden) for r in roots]
        answer = sum(protected(*row) for row in rows) % MOD
        time_fast = process_time()-start
        start = process_time()
        assert answer == sum(grouped(*row) for row in rows) % MOD
        elapsed = process_time()-start
        sign = 1 if d in (31, 37, 41) else -1
        print("d, roots, mass, signed term, Euclidean/grouped CPU",
              d, roots, answer, sign*scalar_log(d)*answer % MOD, time_fast, elapsed)
        for bits in (1, 7, 16, 25):
            residue = (1 << bits)-1
            step = d << bits
            for r in roots:
                first = crt(r, d, residue, 1 << bits)
                length = len(range(first, SIZE, step))
                whole = protected(first, step, length, forbidden)
                children = sum(protected(first+j*step, 2*step, (length+1-j)//2, forbidden)
                               for j in (0, 1))
                assert whole == children % MOD


def locate(values):
    """values contains the nonzero weighted jumps, supplied here by controls."""
    r = 0
    for bit in range(26):
        step = 2 << bit
        query = sum(v for i, v in values.items() if i % step == r) % MOD
        if not query:
            r += step//2
    return r


def decoding():
    assert P**2 > SIZE and pow(3, (P-1)//2, P) == P-1
    rows = reduced_rows()
    count = hits = 0
    for k in range(1, len(rows)+1):
        for group in combinations(rows, k):
            values = {i: weight(i)*scalar_log(length+1) % MOD
                      for i, length, defect in group if not defect}
            if values:
                assert sum(values.values()) % MOD and locate(values) in values
                hits += 1
            count += 1
    print("Reduced subsets and nonempty supports recovered", count, hits)
    cases = [[j*P+3 for j in range(6)], [P+j for j in range(6)],
             [0, 1, SIZE-2, SIZE-1, P, P+1], [j*(P+1) for j in range(6)]]
    ranks = checks = 0
    for group in cases:
        for k in range(1, 7):
            for support in combinations(group, k):
                assert nmod_mat([coordinates(i) for i in support], P).rank() == k
                ranks += 1
                for scale in (1, P):
                    values = {i: weight(i)*scale*(-1)**j*comb(k-1, j) % MOD
                              for j, i in enumerate(support)}
                    if sum(values.values()) % MOD:
                        assert locate(values) in values
                        checks += 1
    assert locate({0: 1, 1: -1}) == 0
    assert locate({0: 1, 2: -1}) == SIZE-1
    # A five-column univariate system cannot detect all six finite-difference weights.
    assert all(sum((-1)**j*comb(5, j)*j**k for j in range(6)) == 0 for k in range(5))
    print("Interpolation ranks, nonzero adversarial roots recovered", ranks, checks)
    print("Root success bound, seconds per raw visit", 47/80*(1-1/P), 26_935_000/(SIZE-1))


def conductors(limit):
    """Generate the multiplicative set by adjoining each splitting prime at most once."""
    orders = {1: 1}
    for r in primes_through(limit):
        if r in (2, 3, 29, P) or pow(-58, (r-1)//2, r) != 1:
            continue
        if 31*r > limit:
            orders[r] = r-1
        else:
            orders.update({r*d: (r-1)*phi for d, phi in orders.items() if d*r <= limit})
    return orders


def rank_checks():
    for limit in (31, 37, 47, 61, 32008, 65536):
        orders = conductors(limit)
        assert [d for d in orders if pow(d, P-1, MOD) == 1] == [1]
        bound = sum(orders.values())
        forced = sum(phi for d, phi in orders.items() if 31*d > limit)
        if limit < 100:
            sequence = [0]*(2*bound-1)
            for d in orders:
                for r in zeros(d):
                    for i in range(r, len(sequence), d):
                        sequence[i] += scalar_log(d)
            rank = nmod_mat([sequence[i:i+bound] for i in range(bound)], P).rank()
            assert forced <= rank <= bound
            print("Small cutoff, forced, measured, possible ranks", limit, forced, rank, bound)
        else:
            print("Cutoff, orders, total frequencies, forced", limit, len(orders), bound, forced)
            if limit == 32008:
                assert 2*bound-1 <= SIZE
            else:
                print("Forced after translation filter", forced-SIZE+1)


def complete_check():
    """Generate all split squarefree orders and their roots on 12 small labels."""
    count = 12
    start = process_time()
    limit = 1+58*(3*count-1)**2
    forbidden = [i for i in range(P) if (1+58*(3*i+2)**2) % P == 0]
    orders = conductors(limit)
    totals = [0, 0]
    incidences = 0
    for d in orders:
        if d == 1:
            continue
        factors = [int(q) for q, _ in fmpz(d).factor()]
        roots = [0]
        modulus = 1
        for q in factors:
            w = int(fmpz(-58).sqrtmod(q))
            pair = [(sign*pow(w, -1, q)-2)*pow(3, -1, q) % q for sign in (-1, 1)]
            roots = [crt(r, modulus, v, q) for r in roots for v in pair]
            modulus *= q
        coefficient = (-1)**(len(factors)+1)*scalar_log(d)
        for r in roots:
            for child in (0, 1):
                first = crt(r, d, child, 2)
                length = len(range(first, count, 2*d))
                if length:
                    incidences += length
                    totals[child] += coefficient*protected(first, 2*d, length, forbidden)
    elapsed = process_time()-start
    start = process_time()
    labels = [is_prime(1+58*(3*i+2)**2) for i in range(count)]
    direct = process_time()-start
    for child in (0, 1):
        expected = sum(weight(i)*scalar_log(1+58*(3*i+2)**2)
                       for i in range(child, count, 2) if labels[i])
        assert totals[child] % MOD == expected % MOD
    print("Complete orders, incidences, primes, two sums, CPU, trial CPU",
          len(orders), incidences, sum(labels), [v % MOD for v in totals], elapsed, direct)


if __name__ == "__main__":
    ctx.threads = 1
    decoding()
    progression_checks()
    complete_check()
    rank_checks()
