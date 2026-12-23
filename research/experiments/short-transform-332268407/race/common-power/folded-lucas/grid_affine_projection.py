"""Screen a full 16-line draw by its strike classes and materialize one example."""
from hashlib import sha256
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_affine_depth import N, SHRINK, W
from grid_affine_depth_check import segment, strikes
from grid_affine_support import LINES, WIDTH
from grid_radial_walk import saved_step
from grid_strip_holdout import small_primes
from proth_diffusion_auxiliary import crt_tree


LIMIT = 1 << 22
SEED = 2310


def inverse_draw(primes, hits, slopes):
    """Recover the affine constant for a sampled strike or a constant progression."""
    return np.where(slopes == 0, hits, -hits*slopes % primes)


def flags(primes, hits, slopes):
    """Mark both the complete prime screen and the partial 256th-root screen."""
    ordinary = np.ones(WIDTH, dtype=bool)
    partial = np.ones(WIDTH, dtype=bool)
    for p, h, b in zip(primes.tolist(), hits.tolist(), slopes.tolist(), strict=True):
        if not b:
            if h == 0:
                ordinary.fill(False)
                if p % 256 != 1:
                    partial.fill(False)
            continue
        ordinary[h::p] = False
        if p % 256 != 1:
            partial[h::p] = False
    assert np.all(partial | ~ordinary)
    return ordinary, partial


def check_draw():
    # Each pair of residues occurs exactly once, even for a zero slope.
    for p in (23, 29, 257):
        hits, slopes = np.indices((p, p), dtype=np.int64)
        a = inverse_draw(p, hits, slopes)
        assert np.array_equal(np.sort((p*a+slopes).ravel()), np.arange(p*p))
        for i in (0, 1, 11, p-1):
            crosses = np.where(slopes == 0, hits == 0, hits == i)
            assert np.array_equal((a+i*slopes) % p == 0, crosses)


def screen(primes):
    rng = np.random.default_rng(SEED)
    digest = sha256()
    results = []
    first = None
    for j in range(LINES):
        hits = rng.integers(primes)
        slopes = rng.integers(primes)
        ordinary, partial = flags(primes, hits, slopes)
        if j == 0:
            first = inverse_draw(primes, hits, slopes), slopes, ordinary, partial
        results.append((int(ordinary.sum()), int(partial.sum())))
        for mask in (ordinary, partial):
            digest.update(np.packbits(mask, bitorder="little"))
    print("Prime and mark screen counts per line", results)
    total, supported = map(sum, zip(*results))
    assert (total, supported) == (14_571_843, 14_716_564)
    assert digest.hexdigest() == "7634520fc38313dea0f14f74ed14f5b0f355ca7312b724e7bab04214f357cd4c"
    print("Positions, ordinary, partial, difference", LINES*WIDTH, total, supported, supported-total)
    print("Mask digest", digest.hexdigest())
    for count in (results[0][0], total):
        volume = count*N//8
        print("Survivors, minimum product bytes, four-bit write years",
              count, volume, volume*(N-2)/(320_000_000_000*365*86_400))
    return first


def recover(primes, values):
    pairs = [(fmpz(int(v)), fmpz(int(p))) for p, v in zip(primes, values, strict=True)]
    result, checked = crt_tree(pairs)
    assert all(x == int(y) for x, y in zip(checked, values, strict=True))
    return result


def materialize(primes, constant, slope, ordinary, partial):
    started = process_time()
    a0 = recover(primes, constant)
    b0 = recover(primes, slope)
    period = fmpz.primorial_ui(LIMIT)//W
    print("Period bits, CRT seconds", period.bit_length(), round(process_time()-started, 3))
    started = process_time()
    q = saved_step()
    scale = 128*W*q
    # Offset 1 modulo every wheel prime except 3, where it is 2.
    third = scale//3
    offset = 1+third*pow(third, -1, fmpz(3))
    assert 1 < offset < scale and offset % 12 == 5
    x = fmpz(1) << N
    k = (x+scale-1)//scale
    d = k//(SHRINK*WIDTH)
    # Use interior lifts of the prescribed residues for a full-width check.
    a = 3*k//2
    b = d//2
    a += (a0-offset*pow(scale, -1, period)-a) % period
    b += (b0-b) % period
    assert k <= a < 2*k and 1 <= b <= d
    base = offset+scale*a
    step = scale*b
    assert x < base < base+(WIDTH-1)*step < 3*x
    print("Setup seconds, q and first label bits", round(process_time()-started, 3),
          q.bit_length(), base.bit_length())
    started = process_time()
    classes = strikes(base, step, primes.tolist())
    assert classes is not None
    assert np.array_equal(segment(classes, 0, WIDTH), ordinary)
    others = [(p, i) for p, i in classes if p % 256 != 1]
    assert np.array_equal(segment(others, 0, WIDTH), partial)
    for mask in (ordinary, partial & ~ordinary, ~partial):
        i = int(np.flatnonzero(mask)[0])
        n = base+step*i
        divisor = n.gcd(period)
        print("Full-size index, gcd, ordinary and partial flags",
              i, divisor, int(ordinary[i]), int(partial[i]))
        assert (divisor == 1) == ordinary[i]
        if not ordinary[i] and partial[i]:
            assert divisor % 256 == 1
    print("Independent check seconds", round(process_time()-started, 3))
    started = process_time()
    # Any prime shared by two survivors divides b, since their index
    # difference is smaller than the complete trial limit and scale is a unit.
    assert LIMIT >= WIDTH and base.gcd(b) == 1
    print("Verified pairwise coprimality, survivors, seconds",
          int(ordinary.sum()), round(process_time()-started, 3))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    check_draw()
    start = process_time()
    primes = np.fromiter(small_primes(LIMIT), dtype=np.int64)[8:]
    assert primes[0] == 23 and len(primes) == 295_939
    example = screen(primes)
    print("Prime table, projection and masks CPU seconds", round(process_time()-start, 3))
    materialize(primes, *example)
