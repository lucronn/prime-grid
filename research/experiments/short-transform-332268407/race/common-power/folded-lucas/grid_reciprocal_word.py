"""Two rounded sums of the same quadratic score identify up to two prime positions."""
from collections import Counter
from itertools import combinations_with_replacement
from math import comb, gcd, prod
from random import Random

from flint import arb, ctx, fmpz
import numpy as np

from grid_circle_certified import verify
from grid_radial_walk import draw_moves
from grid_radial_walk_bounds import MAX_BITS, spectrum
from grid_reciprocal_density import (
    B, BITS, K_BITS, LEAVES, N, T as WIDTH, pair, parameters, single, wheel,
)

ROWS = 620
COUNT = ROWS*WIDTH
FIELD = 6_944_009
PRECISION = 104
LEADING = 120


def encode(i, field):
    half = field//2
    return (i+half) % field-half, (i*i+half) % field-half


def residues(ranks, field):
    first = second = 0
    for i in ranks:
        a, b = encode(i, field)
        first += a
        second += b
    return first % field, second % field


def decode(word, field, size):
    """A single prime is a pair with zero as the other address."""
    total, squares = word
    delta = (2*squares-total*total) % field
    if delta and pow(delta, (field-1)//2, field) != 1:
        return []
    root = int(fmpz(delta).sqrtmod(field))
    half = (field+1)//2
    pair = sorted(((total+root)*half % field, (total-root)*half % field))
    if pair[1] > size or residues(pair, field) != word:
        return []
    return [i for i in pair if i]


def weight_mass():
    """Keep positive and negative errors separate for the exact normalization."""
    half = FIELD//2
    totals = np.zeros((2, 2), dtype=np.int64)
    batch = 1 << 16
    for start in range(1, COUNT+1, batch):
        rank = np.arange(start, min(start+batch, COUNT+1), dtype=np.int64)
        for lane, values in enumerate((rank, rank*rank)):
            signed = (values+half) % FIELD - half
            totals[lane, 0] += signed[signed > 0].sum()
            totals[lane, 1] -= signed[signed < 0].sum()
    print("Positive and negative weight mass per lane", totals.tolist())
    assert int(totals.max()) == 6_027_407_624_010
    return int(totals.max())


def bounds():
    assert (COUNT, FIELD) == (6_944_000, 6_944_009)
    assert COUNT < FIELD and fmpz(FIELD).is_prime()
    assert 2**45 < COUNT*(COUNT+1) < FIELD**2 < 2**46
    total = (FIELD//2)*COUNT
    # For X=2^N, D=BX and R=qWk, (n-1)d=R+(A-1)d<3D.
    two = arb(2)
    assert K_BITS > 256 and N > 256 and WIDTH < 2**14
    delta = arb(WIDTH)/2**256
    excess = ((1+delta)*(1+two**(-LEADING)))**2-1
    rounding = 9 * two**(-PRECISION)
    # F2 of a composite is bounded by (r-1)^2+(n/r-1)^2, r<=sqrt(n).
    leakage = (1+delta)**2*(arb(1)/B**2 + two**-256)
    # Truncation can have either sign. The exact normalized excess is nonnegative.
    error = weight_mass()*leakage + total*(excess + rounding)
    assert error < arb("0.085655")
    print("Word possibilities, absolute weights upper, per-sum error", FIELD**2, total, error)

    parameters()
    witness = LEAVES*two**(1-BITS)
    assert COUNT*witness < two**-470
    _, ratio = wheel()
    a, high = single(ratio)
    one = WIDTH*a - WIDTH*(WIDTH-1)*pair(ratio)
    empty = 1 - WIDTH*high
    assert one > 0 and empty > 0
    chances = [comb(ROWS, j)*one**j*empty**(ROWS-j) for j in (1, 2)]
    independent = sum(chances) - two**-38 - COUNT*witness
    assert independent > arb("0.50108058839")
    print("One row hit, two singleton rows, certified lower", *chances, independent)
    # One walk on M=K*phi(W) < 2*B*X/q.
    bits = N+24-(BITS-1)*LEAVES
    assert bits < MAX_BITS
    walked = independent - 2*(ROWS-1)*spectrum()
    assert walked > arb("0.50107958")
    print("Stored walk bytes upper and certified lower", (bits+7)//8+16*(ROWS-1), walked)


def address_check():
    rng = Random(6944009)
    field = 257
    checked = 0
    for x, y in combinations_with_replacement(range(field), 2):
        word = residues((x, y), field)
        assert decode(word, field, field-1) == [i for i in (x, y) if i]
        checked += 1
    boundary = [0, 1, WIDTH, WIDTH+1, COUNT//2, COUNT-1, COUNT]
    samples = list(combinations_with_replacement(boundary, 2))
    samples.extend(sorted(rng.choices(range(COUNT+1), k=2)) for _ in range(4096))
    for x, y in samples:
        word = residues((x, y), FIELD)
        assert decode(word, FIELD, COUNT) == [i for i in (x, y) if i]
    assert residues([1, 2, 6], FIELD) == residues([4, 5], FIELD)
    print("All small address pairs, full-width pairs", checked, len(samples))


def coefficient(row, scale):
    """Approximate 2^PRECISION * (scale/row)^2 using just the leading bits."""
    assert scale <= row < 3*scale and scale > 0
    leading = (row << LEADING)//scale
    return (1 << (PRECISION+2*LEADING))//leading**2


def score(n):
    """Exact reference restricted to the reduced experiment."""
    if n >= 2**48:
        raise ValueError("Reference is limited to small inputs")
    return sum(e*(int(p)-1)**2 for p, e in fmpz(n).factor())


def toy(walked):
    """Two rows, four slots each, with a complete order proof after decoding."""
    rng = Random(6112)
    factors = (65537,)
    q = prod(factors)
    width, field = 4, 11
    wheel_value = 2310*12
    first = 2**16
    scale = q*wheel_value*first
    shifts = [c for c in range(wheel_value) if gcd(1+q*c, wheel_value) == 1]
    counts = Counter()
    verified = skips = 0
    worst = 0
    length = first*len(shifts)
    for _ in range(512):
        inputs = []
        reading = [0, 0]
        start = rng.randrange(length)
        if walked:
            (denominator, numerator), = draw_moves(length, 1, rng)
            stop = (start+numerator*pow(denominator, -1, length)) % length
        else:
            stop = rng.randrange(length)
        for position in (start, stop):
            step, shift = divmod(position, len(shifts))
            center = q*wheel_value*(first+step)
            offset = 1 + q*shifts[shift]
            weight = coefficient(center, scale)
            for d in range(1, width+1):
                n = offset + center//d
                assert n < q**3 and gcd(n, wheel_value) == 1
                inputs.append(n)
                value = weight*d**2*score(n)
                for lane, address in enumerate(encode(len(inputs), field)):
                    reading[lane] += address*value
        unit = scale**2 << PRECISION
        ranks = [i for i, n in enumerate(inputs, 1) if fmpz(n).is_prime()]
        counts[len(ranks)] += 1
        for lane in range(2):
            target = sum(encode(i, field)[lane] for i in ranks)
            error = abs(reading[lane]-target*unit)
            worst = max(worst, error/unit)
            assert 2*error < unit
        word = tuple(((value+unit//2)//unit) % field for value in reading)
        assert word == residues(ranks, field)
        proposed = decode(word, field, len(inputs))
        if len(ranks) <= 2:
            assert proposed == ranks
        else:
            skips += 1
        for i in proposed:
            certified = any(verify(inputs[i-1], factors, a) for a in range(2, 8))
            assert certified == (i in ranks)
            verified += certified
    print("Walk" if walked else "Independent", "hit counts, beyond two, verified, max error", sorted(counts.items()),
          skips, verified, worst)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for verification")
    ctx.threads = 1
    ctx.prec = 160
    bounds()
    address_check()
    toy(False)
    toy(True)
