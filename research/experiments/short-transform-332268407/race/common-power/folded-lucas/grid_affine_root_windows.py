"""Prime yield in conditional samples from binned vectors of order-256 roots."""
from math import factorial
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz_poly

from grid_affine_distinct import split_moments, split_sieve
from grid_affine_root_filter import family, prime_roots
from grid_affine_root_mass import (
    BITS, DEGREE, DIVISOR_BITS, FAILURE, LEAVES, N, TWO, WHEEL, prime_windows,
)

J = DIVISOR_BITS
BINS = 2048
SCALE = 1 << 43
TERMS = 41
MODES = 120
ROW_BITS = 60
SHAPES = (8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096)


def constants():
    prime_windows()
    small, _, _ = split_moments(split_sieve(), 22)
    assert small > arb("0.40568")
    assert DEGREE == 128 and J == 76_000_000
    log_k = N - BITS*LEAVES - WHEEL.bit_length()
    eps = TWO**-115
    upper = (1+eps)/(1-eps) * (N+2)/(N-J)
    bt = 2*arb(N+2)/((1-eps)*(log_k-2*J))
    assert upper < arb("1.3") and (bt*upper).sqrt() < arb("3.6")
    start = 33*TWO.log()
    error = arb(DEGREE)/840*(1/start+2/start**2)
    mass = arb("0.406") + (arb(J)/33).log() + error
    # All nonconstant modes used in the finite part have small norm.
    assert 2*17*(1 << (MODES+ROW_BITS)) < 1 << 186
    extra = arb(64*127*186)/(22*2**22)
    assert mass + extra < arb("15.08") and mass.exp() < 3_600_000
    assert 2*LEAVES*DEGREE*TWO**-512 < TWO**-470
    tail = 17 * TWO**(29-MODES) * 4**16
    assert tail < TWO**-54
    return error, mass, tail


def cofactor_masses(error, mass):
    """Bound the truncated weighted convolutions by shifting each log prime both ways."""
    lower = [0]
    upper = [0]
    losses = []
    for i in range(1, BINS+1):
        assert J*i > 33*BINS
        log_ratio = (arb(J*i)/(33*BINS)).log()
        low = arb("0.40568") + log_ratio - error - TWO**-470
        high = arb("0.406") + log_ratio + error
        lower.append(int((SCALE*low).floor().unique_fmpz()))
        upper.append(int((SCALE*high).ceil().unique_fmpz()))
        # w(J)-w(t) decreases in t. Round upwards at the left edge.
        numerator = SCALE*N*J*(BINS-i+1)
        denominator = (N+2-J)*((N+2)*BINS-(i-1)*J)
        losses.append((numerator+denominator-1)//denominator)

    def increments(histogram):
        return [b-a for a, b in zip(histogram, histogram[1:])]

    right = fmpz_poly([0]+increments(lower))
    left = fmpz_poly(increments(upper))
    small = large = fmpz_poly([1])
    assert min(left.coeffs()) >= 0 and min(right.coeffs()) >= 0
    w = arb(N)/(N+2-J)
    repeated = DEGREE**2 * (TWO**-44 + TWO**-30)/2
    assert w * repeated * mass.exp() < 36
    levels = {}
    for k in range(1, TERMS+1):
        small = (small*right).truncate(BINS+1)
        large = (large*left).truncate(BINS)
        loss = sum(a*b for a, b in zip(large.coeffs(), losses, strict=True))
        gain = w * arb(sum(small.coeffs())) - arb(loss)/SCALE
        count = gain / (factorial(k)*SCALE**k)
        if k >= 2:
            count -= w * repeated * mass**(k-2)/factorial(k-2)
        assert count > 0
        levels[k] = (1-TWO**-110)*count
    return levels


def fourier_sizes():
    """L1 norms for the supported trapezoids. Bound each dimension by L^bits."""
    pi = arb.pi()
    bounds = {}
    for r in SHAPES:
        width = arb(1)/2
        edge = width/r
        cutoff = 16*r
        size = width-edge
        # Absolute values of both sine factors repeat after 2r.
        values = [abs(((width-edge)*h).sin_pi()*(edge*h).sin_pi())
                  for h in range(2*r)]
        size += 2/(pi**2*edge) * (
            sum(values[h % (2*r)]/(h*h) for h in range(1, cutoff+1)) + arb(1)/cutoff)
        bound = size + TWO**-80
        general = arb("2.25") + 2*arb(r).log()/pi + 2/pi**2
        assert bound < 4
        assert (r-1 < bound**4) or (general < bound**2)
        bounds[r] = bound
    return bounds


def yield_bound(levels, norms, mass, tail, bits, stabilizer, scalar=False):
    """Charge a separate smoothing width for each number of small factors."""
    density = TWO**-bits
    total = arb(0)
    chosen = []
    for k, amount in levels.items():
        error = arb("3.6") * (arb("15.08")*(arb(stabilizer)/128).sqrt())**k/factorial(k)
        best = arb(0)
        shape = 0
        for r, norm in norms.items():
            if scalar:
                area = density * (1-arb(1)/r)
                cost = (arb(r)-1).sqrt()
            else:
                area = density * (1-arb(1)/r)**bits
                cost = norm**bits
            floor = amount*area - cost*error
            if floor > best:
                best, shape = floor, r
        total += best
        if shape and (not chosen or chosen[-1][1] != shape):
            chosen.append((k, shape))
    assert total > 0
    odds = 2 * (total - arb("1.3") * mass.exp() * tail)
    print("Bits, stabilizer, scalar, smoothing by factor count", bits, stabilizer, scalar, chosen)
    return odds


def report(odds):
    # odds bounds composite draws per prime from below.
    miss = odds/(1+odds)
    required = int((-TWO.log()/miss.log()).ceil().unique_fmpz())
    assert 1-miss**(required-1)+FAILURE < arb("0.5")
    print("Composite/prime lower, 14 upper, 731 upper, minimum guesses",
          odds.str(12), (1-miss**14+FAILURE).str(11),
          (1-miss**731+FAILURE).str(11), required)
    return required


def analytics():
    error, mass, tail = constants()
    levels = cofactor_masses(error, mass)
    norms = fourier_sizes()
    print("Unfiltered pairs")
    assert report(sum(levels.values())) >= 1_500_000
    for bits, stabilizer, scalar, minimum in (
            (8, 1, False, 5000), (11, 1, False, 731),
            (16, 1, False, 15), (17, 1, False, 15),
            (16, 2, False, 15), (17, 1, True, 15)):
        odds = yield_bound(levels, norms, mass, tail, bits, stabilizer, scalar)
        assert report(odds) >= minimum


def collision_checks():
    """Check the nonzero-multiplier second moment by direct sums on small primes."""
    checks = 0
    for p in (257, 769, 3329):
        roots = prime_roots(p)
        assert pow(roots[0], 128, p) == p-1
        for poly in ((1,), (1, -1), (3, 1, -2, 4), (257,), (1,)+(0,)*62+(1,)):
            values = [sum(c*pow(x, 2*i+1, p) for i, c in enumerate(poly)) % p
                      for x in roots]
            histogram = np.bincount(values, minlength=p)
            pairs = int(histogram @ histogram)
            fourier = np.fft.fft(histogram)/128
            observed = np.mean(np.abs(fourier[1:])**2)
            expected = (p*pairs-128**2)/((p-1)*128**2)
            assert abs(observed-expected) < 1e-12
            checks += 1
    print("Collision identities", checks)


def controls():
    """Train two bin rankings on one small grid and score the other two grids."""
    seen = set()
    groups = []
    exponents = np.arange(1, 34, 2)
    permutation = ((np.arange(128)[:, None]*2+1)*exponents//2) % 128
    for q in (12289, 16381, 24593):
        table = np.zeros((2, 2, 1 << 17), dtype=np.int64)
        for n, prime, orbits in family(39, q):
            if n in seen:
                continue
            seen.add(n)
            rows = np.array(orbits, dtype=np.int64)
            assert n < 2**45
            # Each orbit has x, x^3, ..., x^255. Odd powering permutes columns.
            signs = (rows*2 > n).astype(np.int64)
            joint = np.zeros_like(rows)
            for indices in permutation.T:
                joint = 2*joint + signs[:, indices]
            assert joint[0, 0] == sum(int(2*pow(int(rows[0, 0]), int(e), n) > n) << (16-j)
                                       for j, e in enumerate(exponents))
            for i, tags in enumerate(((rows << 17)//n, joint)):
                np.add.at(table[i, int(prime)], tags.ravel(), 1)
        groups.append(table)
    training = groups[0]
    holdout = groups[1] + groups[2]
    assert (training+holdout).sum(axis=2).tolist() == [[2_719_744, 1_830_016]]*2
    expected = {
        "one root": ((76_164, 116_026), (63_318, 157_581)),
        "odd powers": ((77_028, 116_592), (63_935, 158_897)),
    }
    for name, train, test in zip(("one root", "odd powers"), training, holdout, strict=True):
        # One pseudocount per outcome. Stable ties use increasing code.
        score = (train[1]+1)/(train.sum(axis=0)+2)
        picks = np.argsort(-score, kind="stable")[:1 << 13]
        for j, (label, matrix) in enumerate((("training", train), ("holdout", test))):
            base = int(matrix[1].sum()) / int(matrix.sum())
            hits = int(matrix[1, picks].sum())
            total = int(matrix[:, picks].sum())
            assert (hits, total) == expected[name][j]
            print(name, label, "hits, selected, selected rate, baseline, ratio",
                  hits, total, round(hits/total, 7), round(base, 7), round(hits/total/base, 7))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    analytics()
    collision_checks()
    controls()
    print("CPU seconds", round(process_time()-start, 3))
