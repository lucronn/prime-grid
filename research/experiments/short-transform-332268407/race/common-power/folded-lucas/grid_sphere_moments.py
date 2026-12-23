"""Decoy sphere positions with the same sieve information and low moments."""
from hashlib import sha256
from itertools import product
from math import prod
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_sphere_sections import PRECISION, TARGET, reduced, residues, transform
from grid_sphere_tree import compile_native
from grid_strip_holdout import small_primes
from grid_translate_family import R, B, E, LIMIT

PRIMES = [p for p in small_primes(LIMIT) if p % 8 in (1, 7)]
POWER = 18
PERIOD = 1 << POWER
SHIFT = R+2-POWER
SEEDS = (729, 731)


def strikes():
    """i for which 1 + i 2^SHIFT is ineligible, including multiples of three."""
    yield 3, (-pow(2, -SHIFT, 3) % 3,)
    for p in PRIMES:
        root = int(fmpz(2).sqrtmod(p))
        offset = pow(2, -SHIFT, p)
        step = pow(2, B+POWER-2, p)*root
        yield p, ((step-offset) % p, (-step-offset) % p)


def representatives():
    """One admissible i per residue modulo 2^18, using at most 88 small blocks."""
    shifts = list(strikes())
    first = np.full(PERIOD, -1, np.int32)
    for base in range(0, 88, 8):
        select = np.ones(8*PERIOD, bool)
        for p, roots in shifts:
            for root in roots:
                select[(root-base*PERIOD) % p::p] = False
        for offset, row in enumerate(select.reshape(8, PERIOD)):
            first[(first < 0) & row] = base+offset
        if first.min() >= 0:
            break
    assert int(first.min()) == 0 and int(first.max()) == 81
    labels = first*PERIOD+np.arange(PERIOD, dtype=np.int32)
    digest = sha256(labels.astype("<u4")).hexdigest()
    assert digest == "6e2c6a83cca3814ef2eaef6a81cea2bd767d4bb39ed24bd3b3ee494568a28efb"
    print("Residues, maximum quotient, maximum i, digest", PERIOD, first.max(), labels.max(),
          digest)
    assert 0 < labels.min() <= labels.max() < 1 << (POWER+7)
    assert SHIFT >= 2*(B+POWER-2)+2 and SHIFT+POWER+7 < R+B
    # z = 1+2^SHIFT i < 2^(R+10) on these representatives.
    assert 2*(R+10) < E-1
    assert (labels[PERIOD//4] >> (POWER-2)) == 9
    assert (labels[3*PERIOD//4] >> (POWER-2)) == 75
    print("One trial survivor in each target class", labels[PERIOD//4] >> (POWER-2),
          labels[3*PERIOD//4] >> (POWER-2))
    return labels


def verify(labels):
    """Reconstruct the forbidden roots from the original equation, in reverse order."""
    table = np.zeros(int(labels.max())+1, np.uint8)
    table[labels] = 1
    assert table.sum() == PERIOD
    assert np.all((1 + pow(2, SHIFT, 3)*labels) % 3)
    for p in reversed(tuple(small_primes(LIMIT))):
        if p < 5:
            continue
        value = pow(2, E, p)
        if p % 8 not in (1, 7):
            assert pow(value, (p-1)//2, p) == p-1
            continue
        root = int(fmpz(value).sqrtmod(p))
        stride = pow(2, SHIFT, p)
        for target in (root, -root):
            i = ((target-1)*pow(stride, p-2, p)) % p
            assert (1+i*stride)**2 % p == value
            assert not table[i::p].any()
    print("All representatives clear through", LIMIT)


def sparse():
    multiplier = 3*prod(PRIMES)
    width = multiplier.bit_length()
    dimension = (R-2)//width
    assert (len(PRIMES), width, dimension) == (3263, 46957, 3537)
    assert width*dimension <= R-2
    gap = (R-2*B-2)//3
    assert R-gap >= 2*(B+gap)+2
    assert gap//width == 1179
    assert 2*(R+10) < E-1
    for j in SEEDS:
        assert j < 1000 and (1+j*pow(2, R, 3)) % 3
        for p in small_primes(LIMIT):
            assert (pow(2, E, p)-(1+pow(2, R, p)*j)**2) % p
    print("Primes, block width, full blocks, unused bits", len(PRIMES), width, dimension,
          (R-2) % width)
    print("Allowed drop in r and full blocks with Lucas proof", gap, gap//width)


def controls():
    """Check the invariant moments and a small Boolean cube by direct enumeration."""
    r, b, k = 12, 5, 6
    e = 2*r+2*b+1
    assert e == 35
    reps = []
    for i in range(1 << k):
        for lift in range(8):
            t = (i+(lift << k)) << (r-k)
            z = 1+4*t
            n = (1 << e)-z*z
            if z % 3 and n % 7 and n % 17:
                assert n > 0
                reps.append(t)
                break
    assert len(reps) == 1 << k
    floor = (1 << r)-(1 << (r-k))
    for shift in (0, 1, 13, -203, 131):
        values = [t+shift for t in reps]
        # (1+X)^v in the truncated ring has period 2^r in v.
        mask = (1 << r)-1
        bins = np.zeros(1 << r, np.uint8)
        bins[[v & mask for v in values]] = 1
        for j in range(r):
            halves = bins.reshape(-1, 2, 1 << j)
            halves[:, 0] ^= halves[:, 1]
        assert np.flatnonzero(bins)[0] == floor
        assert all(sum(v & i == i for v in values) % 2 == bins[i] for i in (0, 3, floor, mask))
    for c in (1, 3):
        assert sum(t % (1 << r) == c << (r-2) for t in reps) == 1

    # D=21 preserves being coprime to three and seven. Test every monomial
    # on the five-bit blocks as well as every toggling subcube.
    d, width = 4, 5
    block = 21
    cube = [sum(block << (width*j) for j in range(d) if choose >> j & 1)
            for choose in range(1 << d)]
    assert all(t % 21 == 0 for t in cube)
    for t in cube:
        z = 1+(3 << 22)+4*t
        assert z % 3 and ((1 << 55)-z*z) % 7
        assert ((z-1) % (1 << 22) == 0) == (t == 0)
    for a, b in product(range(1 << d), repeat=2):
        assert sum(x & cube[a] == cube[a] and x & cube[b] == x for x in cube) % 2 == (a == b)
    print("Control index and number of subcubes", floor, len(cube))


def minimum_weights(moment, costs):
    """Minimum weight of any binary vector with the given prefix of binomial moments."""
    size = len(costs)
    if not len(moment):
        return int(costs.min(axis=1).sum())
    if size == 1:
        return int(costs[0, moment[0]])
    half = size//2
    left, right = costs[:half], costs[half:]
    if len(moment) <= half:
        equal = (left+right).min(axis=1)
        opposite = (left+right[:, ::-1]).min(axis=1)
        return minimum_weights(moment, np.column_stack((equal, opposite)))
    parity = transform(moment[:half])
    # The left bit is now the right bit XOR the known parity.
    combined = right+left[np.arange(half)[:, None], parity[:, None] ^ np.arange(2)]
    return minimum_weights(moment[half:], combined)


def confirm_moments(native):
    depth = reduced(TARGET, PRECISION)
    size = 1 << (depth+PRECISION-1).bit_length()
    result = np.zeros(size, np.uint8)
    native.forward(depth, size, result)
    _, reference = next(residues(size, [depth]))
    assert np.array_equal(result, reference)
    labels = np.flatnonzero(result)
    moments = np.array([np.count_nonzero((labels & d) == d) % 2
                        for d in range(depth+PRECISION)], dtype=np.uint8)
    assert np.flatnonzero(moments)[0] == depth
    # Each high set bit of TARGET forces two equal halves. Other high
    # bits can put all the mass in one half. Only the low 13 bits remain.
    high, low = divmod(TARGET, 8192)
    prefix = np.concatenate((np.zeros(low, np.uint8), moments[depth:]))
    assert low+PRECISION <= 8192 and high.bit_count() == 9
    bound = minimum_weights(prefix, np.tile([0, 1], (8192, 1))) << high.bit_count()
    assert bound == 1_168_384
    print("Independent histogram at depth, bins checked, minimum weight", depth, size, bound)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    controls()
    labels = representatives()
    verify(labels)
    sparse()
    print("CPU seconds", round(process_time()-start, 3))
    with TemporaryDirectory() as folder:
        confirm_moments(compile_native(folder))


if __name__ == "__main__":
    main()
