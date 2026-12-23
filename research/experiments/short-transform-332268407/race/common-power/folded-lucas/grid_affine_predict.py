"""Selection bounds after a free screen, with exact and numerical reduced controls."""
from fractions import Fraction
from math import gcd, prod, sqrt
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_affine_depth import D_BITS, N, TWO, W, mertens
from grid_affine_projection import LIMIT
from grid_affine_support import LINES, WIDTH
from grid_strip_holdout import small_primes


HEIGHT = 215_000_000
MASK_BITS = 6_048_083
START_BITS = HEIGHT//2


def bound(bits, guesses, *, digits=False):
    """Real rank sum at most guesses*2^bits. Never build the full matrix."""
    h = START_BITS if digits else HEIGHT
    b = max(64, (bits+1)//2+36)
    s = (h-b)*b//(2*(b+2))
    assert 2*s*(b+2) <= (h-b)*b and 64 <= b < s < N
    # Sum the two geometric series in the dyadic large-sieve estimate.
    eta = 1-TWO/b
    small = 16*arb.pi()/(1-TWO**(-eta))
    large = 4/(TWO**(2-eta)-1)
    assert small+large < 128
    rho = mertens(b)[1]*(1+TWO**-492)/(s*TWO.log())
    error = TWO**(7-b+arb(bits)/2)
    if digits:
        endpoints = LINES*TWO**-START_BITS
    else:
        endpoints = LINES*2*mertens(28)[1]*(1+TWO**-492)/(h*TWO.log())
    return guesses*rho*(1+error)+endpoints


def budget():
    period = fmpz.primorial_ui(LIMIT)//W
    assert int(period.bit_length()) == MASK_BITS
    assert D_BITS-MASK_BITS-1 >= HEIGHT and LINES*WIDTH == 1 << 26
    print("Bits, guesses, intercept/stride, high/low start")
    for bits, guesses in [(64, 14), (4096, 14), (262_144, 14), (2_000_000, 14),
                          (4_200_000, 14), (1_000_000, 1), (26_000_000, 1),
                          (38_000_000, 1), (52_000_000, 1)]:
        first = bound(bits, guesses)
        second = bound(bits, guesses, digits=True)
        print(bits, guesses, first.str(12), min(arb(1), second).str(12))
    assert bound(4_200_000, 14) < arb("0.492")
    assert bound(52_000_000, 1) < arb("0.491")
    assert bound(2_000_000, 14, digits=True) < arb("0.469")
    assert bound(26_000_000, 1, digits=True) < arb("0.491")
    # Fix other lines and charge only the 23 queries on this line. The four
    # extra bits account for the sum of the 16 separate rank budgets.
    target = arb("0.57129")
    bits = 4+23*1_000_000
    gap = (target-bound(bits, 1))/38
    assert gap > arb("0.00973")
    print("One million bits per query, selection upper, required mean query error",
          bound(bits, 1), gap)
    # The first party can send its half of a rank-r factorization, and
    # the other party sends the zero/nonzero decision that controls descent.
    rank = 369_000
    assert bound(4+23*(7*rank+1), 1) < target
    print("Uniform F_127 rank, implied success upper", rank, bound(4+23*(7*rank+1), 1))
    for word in (7, 8, 14):
        # Grant an arbitrary fixed-length sketch per line and let the
        # recipient publish a 26-bit position and a no-output flag.
        bits = 4+WIDTH*word+27
        print("Bits per position in a line sketch, prime selection upper", word, bound(bits, 1))
    assert bound(4+WIDTH*8+27, 1) < arb("0.30151")
    assert bound(4+WIDTH*14+27, 1) < target
    # With only the public screen, condition on B and vary A over one class.
    no_message = 14*2*mertens(28)[1]*(1+TWO**-492)/(HEIGHT*TWO.log())
    assert no_message < arb("0.0000065")
    print("14 guesses from the public residues and entire strides", no_message)


def ramanujan_check():
    """Expand the square over one short period using exact rational coefficients."""
    primes = (3, 5, 7, 11)
    period = prod(primes)
    moduli = [d for d in range(1, period+1) if period % d == 0]
    factors = {d: [p for p in primes if d % p == 0] for d in moduli}
    phi = {d: prod(p-1 for p in factors[d]) for d in moduli}
    basis = {d: [prod(p*int(n % p == 0)-1 for p in factors[d])
                 for n in range(period)] for d in moduli}
    for z in (11, 22, 55, 231):
        active = [d for d in moduli if d <= z]
        g = sum(Fraction(1, phi[d]) for d in active)
        weight = {d: Fraction((-1)**len(factors[d]), phi[d])/g for d in active}
        square = [sum(weight[d]*basis[d][n] for d in active)**2 for n in range(period)]
        coeff = {l: sum(x*y for x, y in zip(square, basis[l], strict=True))/(period*phi[l])
                 for l in moduli}
        assert coeff[1] == 1/g
        for l in moduli:
            assert abs(coeff[l])*g*phi[l] <= 3**len(factors[l])
            if l > z*z:
                assert not coeff[l]
        for n, value in enumerate(square):
            assert value == sum(coeff[l]*basis[l][n] for l in moduli)
            assert gcd(n, period) != 1 or value == 1
    print("Exact expansion periods, entries", 4, 4*period)


def experiment():
    """Exhaust a public screen class and select positions from compressed strides."""
    q, m, t = 524_287, 256, 385
    assert fmpz(q).is_prime()
    step = 3*m*q
    offset = 1+m*q*pow(m*q, -1, 3)
    x = 1 << 50
    k = (x+step-1)//step
    a = k+t*np.arange(256)[:, None]
    b = 1+t*np.arange(128)[None, :]
    assert int(a.max()) < 2*k and int(b.max()) <= k//32
    indices = [i for i in range(1, 9) if gcd(offset+step*(k+i), t) == 1]
    assert indices == [1, 2, 4, 5, 6, 7]
    labels = np.stack([offset+step*(a+i*b) for i in indices])
    assert x < labels.min() < labels.max() < 3*x < q**3
    truth = np.fromiter((fmpz(int(n)).is_prime() for n in labels.flat), bool,
                        count=labels.size).reshape(labels.shape)
    sieve_primes = [p for p in small_primes(256) if p > 11]
    eligible = [(p,) for p in sieve_primes]
    eligible.extend((p, r) for p in sieve_primes for r in sieve_primes if p < r and p*r <= 256)
    g = 1+sum(1/prod(p-1 for p in factors) for factors in eligible)
    weight = np.ones(labels.shape)
    for factors in eligible:
        term = np.ones(labels.shape)
        for p in factors:
            term *= (1-p*(labels % p == 0))/(p-1)
        weight += term
    square = (weight/g)**2
    assert np.max(np.abs(square[truth]-1)) < 1e-12
    rows, cols = labels.shape[1:]
    norms = np.linalg.svd(square-1/g, compute_uv=False)[:, 0]/sqrt(rows*cols)
    print("Reduced positions, prime occurrences, pairs with a prime",
          labels.size, truth.sum(), truth.any(axis=0).sum())
    print("Constant term and maximum normalized residual norm", 1/g, float(norms.max()))
    for bits in (0, 1, 2, 3, 4, 5, 6, 7):
        buckets = 1 << bits
        # A predictor with the entire truth table gets u and v mod buckets.
        # Choose the index with most prime occurrences among all hidden v.
        group = truth.reshape(len(indices), rows, cols//buckets, buckets)
        winners = group.sum(axis=2).argmax(axis=0)
        chosen = winners[:, np.arange(cols) % buckets]
        proposals = np.arange(len(indices))[:, None, None] == chosen
        rank = int(np.linalg.matrix_rank(proposals.astype(float)).sum())
        assert rank <= buckets*len(indices)
        hits = int(np.sum(truth & proposals))
        assert hits == int(group.sum(axis=2).max(axis=0).sum())
        weighted = np.sum(square*proposals)/(rows*cols)
        upper = 1/g+norms.max()*sqrt(rank)
        assert hits/(rows*cols) <= weighted+1e-12 and weighted <= upper+1e-12
        print("Shared stride bits, rank sum, optimal hits, weighted and spectral bound",
              bits, rank, hits, round(weighted, 6), round(float(upper), 6))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    budget()
    ramanujan_check()
    experiment()
    print("Single-thread CPU seconds", round(process_time()-started, 3))
