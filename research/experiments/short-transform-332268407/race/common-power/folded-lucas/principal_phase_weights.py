"""Weighted binomial sums, cyclic binary carries and phase moments."""

from collections import Counter
from itertools import product
from math import isqrt
from random import Random
from time import process_time

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly, nmod_mat

from principal_phase_table import phase_table, lucas_lehmer


def harmonic(p, cutoff):
    """Sum 1/i^3 over 1..cutoff in F_p from logarithmic derivatives of a block."""
    width = isqrt(cutoff)
    count = cutoff//width
    ring = fmpz_mod_poly_ctx(p)

    def rising(left, right):
        if right == left+1:
            return ring([left, 1])
        mid = (left+right)//2
        return rising(left, mid)*rising(mid, right)

    poly = rising(1, width+1)
    starts = list(range(0, count*width, width))
    values = []
    for _ in range(4):
        values.append(list(map(int, poly.multipoint_evaluate(starts))))
        poly = poly.derivative()
    total = 0
    for a, b, c, d in zip(*values):
        total += (a*a*d-3*a*b*c+2*b**3)*pow(2*a**3, -1, p) % p
    total += sum(pow(i, -3, p) for i in range(count*width+1, cutoff+1))
    return total % p


def support(weights, modulus, first=1):
    p = len(weights)
    return [d for d in range(first, p)
            if sum(w*pow(2, (-d*j) % p, modulus) for j, w in enumerate(weights)) % modulus]


def pascal_rank(weights, q):
    """Construct p-by-p Hankel matrix from actual cyclic binomial coefficients."""
    p = len(weights)
    coeff = [1]+[0]*(p-1)
    terms = []
    for _ in range(2*p-1):
        coeff = [(coeff[j]-coeff[j-1]) % q for j in range(p)]
        terms.append(sum(x*y for x, y in zip(coeff, weights)) % q)
    return nmod_mat([terms[j:j+p] for j in range(p)], q).rank()


def check_norms(p, stats):
    m = 2**p-1
    phi = fmpz_poly.cyclotomic(p)
    rng = Random(p)
    factors = [(int(q), v) for q, v in fmpz(m).factor()]
    assert all(v == 1 for _, v in factors)  # permits independent field-rank checks
    for trial in range(15):
        if trial < 5:
            polynomial = fmpz_poly([1])
            for j in range(1, trial+1):
                polynomial = polynomial*fmpz_poly([2]+[0]*(j-1)+[-1]) % phi
            w = [int(polynomial[j]) for j in range(p)]
        elif trial < 10:
            w = [rng.randint(-20, 20) for _ in range(p)]
        else:
            w = [rng.choice([-1, 1]) << rng.randrange(p) for _ in range(p)]
        assert len(set(w)) > 1
        rank = 0
        for q, _ in factors:
            order = pascal_rank(w, q)
            assert order == len(support(w, q))
            stats["Pascal ranks"] += 1
            rank = max(rank, order)
        norm = abs(int(phi.resultant(fmpz_poly(w))))
        assert norm and norm % m**(p-1-rank) == 0
        variance = p*sum(x*x for x in w)-sum(w)**2
        assert norm**2*(p-1)**(p-1) <= variance**(p-1)
        if trial < 5:
            assert norm == m**trial and rank == p-1-trial
            stats["exact products"] += 1
        stats["norms"] += 1


def graph_histogram(p):
    # Subtract the unique affine function interpolating the first two values.
    counts = Counter()
    for tail in product(range(p), repeat=p-2):
        graph = (0, 0)+tail
        weights = [1 << e for e in graph]
        missing = p-len(support(weights, 2**p-1, first=0))
        permutations = sum(len({(e-d*j) % p for j, e in enumerate(graph)}) == p
                           for d in range(p))
        assert missing == permutations
        if any(tail):
            assert missing <= (p-3)//2
        else:
            assert missing == p-1
        counts[missing] += 1
    return dict(sorted(counts.items()))


def check_phases(p, stats):
    h = harmonic(p, p//2)
    assert h == sum(pow(i, -3, p) for i in range(1, p//2+1)) % p
    assert harmonic(p, p//3) == 2*h % p
    phases = phase_table(p)
    assert h == sum(d*d*e for d, e in enumerate(phases)) % p
    phases[0] = -sum(phases) % p
    m = (1 << p)-1
    missing = set(range(p))-set(support([1 << e for e in phases], m, first=0))
    cubic = [sum((e-d*j)**3 for j, e in enumerate(phases)) % p for d in range(p)]
    assert all((cubic[d-1]-2*cubic[d]+cubic[(d+1) % p]-6*h) % p == 0
               for d in range(p))
    assert all(cubic[d] == 0 for d in missing)
    if h:
        assert len(missing) <= cubic.count(0) <= 2
    stats["phase slopes"] += p
    stats["phase zeros"] += len(missing)
    stats["cubic roots"] += cubic.count(0)

    # A linear graph selects one actual base, including the automatic d=1 case.
    if p <= 43:
        f = fmpz_mod_poly_ctx(m)
        x = f.gen()
        r = (m-1)//p
        coeff = (1-x).pow_mod(r, x**p-1)
        prime = lucas_lehmer(p)
        for d in range(1, p):
            value = sum((1 << (d*j % p))*int(coeff[j]) for j in range(p)) % m
            assert value == pow(1-2**d, r, m)
            match = value == 1 << phases[d]
            if prime or d in (1, p-1):
                assert match
            stats["linear matches" if match else "linear rejections"] += 1


def target(p, direct):
    assert fmpz(p).is_prime()
    start = process_time()
    h = harmonic(p, p//2)
    elapsed = process_time()-start
    third = harmonic(p, p//3)
    assert h == direct and third == 2*h % p and h
    print("target", p, "H", h, "third", third, "half CPU ms", round(1000*elapsed, 3))
    print("orders", p-1-46, p-1-78, p-3, (p+1)//2)
    chunk_count = 100000
    gap = (p+chunk_count-1)//chunk_count
    assert p*p < (p-1)*(1 << 29) and chunk_count < 1 << 17
    print("gap", gap, "guaranteed order", gap-96, "maximum for 110000x", (p-1)//110000)


if __name__ == "__main__":
    stats = Counter()
    for p in (5, 7):
        print("graph", p, graph_histogram(p))
    for p in range(5, 258):
        if fmpz(p).is_prime():
            check_phases(p, stats)
            if p <= 43:
                check_norms(p, stats)
    print(stats)
    target(337223773, 274005262)
    target(332268407, 239697160)
