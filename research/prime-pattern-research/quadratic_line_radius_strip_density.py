"""Finite complete cores and bit-parallel progression multiplicities."""

from hashlib import sha256
from math import comb, fsum, gcd, isqrt, log, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

from quadratic_line_radius_density import FLOOR, SIEVE, local_constant
from structure import primes_through


def rotate(bits, stride, size, mask):
    return (bits >> stride) | ((bits << (size-stride)) & mask)


def counts(bits, stride, size, mask, longest):
    """Bit i records the category for the window starting at residue i."""
    empty, one, two = mask ^ bits, bits, 0
    width = 1
    while True:
        yield width, empty, one, two
        if width == longest:
            return
        offset = stride*width % size
        right0 = rotate(empty, offset, size, mask)
        right1 = rotate(one, offset, size, mask)
        right2 = rotate(two, offset, size, mask)
        two = (two & right0) | (one & right1) | (empty & right2)
        one = (one & right0) | (empty & right1)
        empty &= right0
        width *= 2


def verify(bits, size, strides, starts, longest):
    checks = 0
    mask = (1 << size)-1
    tape = [(bits >> j) & 1 for j in starts] if len(starts) == size else None
    for stride in strides:
        for width, empty, one, two in counts(bits, stride, size, mask, longest):
            for start in starts:
                indices = [(start+stride*k) % size for k in range(width)]
                if tape is None:
                    total = sum((bits >> j) & 1 for j in indices)
                else:
                    total = sum(tape[j] for j in indices)
                observed = tuple((v >> start) & 1 for v in (empty, one, two))
                assert observed == tuple(int(total == j) for j in range(3))
                checks += 1
    return checks


def check_toy():
    checks = 0
    for size in range(1, 8):
        for bits in range(1 << size):
            checks += verify(bits, size, range(size), range(size), 8)
    print("Tiny count checks", checks)


def signed_tape(flags, size):
    packed = bytearray((size+7)//8)
    for i, flag in enumerate(flags):
        if flag:
            for j in (i, size-1-i):
                packed[j//8] |= 1 << (j % 8)
    bits = int.from_bytes(packed, "little")
    assert bits.bit_count() == 2*sum(flags)
    return bits


def observed(bits, size, lengths, strides):
    mask = (1 << size)-1
    bins = {n: [0, 0] for n in lengths}
    for stride in strides:
        for n, empty, one, two in counts(bits, stride, size, mask, lengths[-1]):
            if n in bins:
                bins[n][0] += empty.bit_count()
                bins[n][1] += one.bit_count()+two.bit_count()
    trials = size*len(strides)
    reward = 0
    for n in reversed(lengths):
        empty, good = bins[n]
        reward = (good+empty*reward)/trials
    overload = 1-sum(bins[lengths[-1]])/trials
    return reward, overload


def model(size, positives, lengths):
    x = 2*positives/size
    floor = iid = 0
    for n in reversed(lengths):
        pairs = comb(n, 2)*x*x
        lower = max(0, n*x-pairs)
        assert lower+pairs/3 <= 1
        floor = lower+(1-lower-pairs/3)*floor
        empty = (1-x)**n
        good = n*x*(1-x)**(n-1)+pairs*(1-x)**(n-2)
        iid = good+empty*iid
        if n == lengths[-1]:
            overload = 1-empty-good
    return x, floor, iid, overload


def windows(a, y_floor, prime, live, lengths):
    size = y_floor+1
    while not fmpz(size).is_prime():
        size += 1
    assert size > lengths[-1]
    generator = Random(20261218+a)
    strides = [generator.randrange(size) for _ in range(256)]
    indices = [i for i, survives in enumerate(live) if survives]
    flags = [prime[i] for i in indices]
    generator.shuffle(flags)
    shuffled = bytearray(len(prime))
    for i, flag in zip(indices, flags):
        shuffled[i] = flag
    bits = signed_tape(prime, size)
    control = signed_tape(shuffled, size)
    starts = (0, size-1, size//2-1, size//2, size//2+1)
    checks = verify(bits, size, [0, size-1, *strides], starts, lengths[-1])
    print("Period, widths, position checks", size, lengths, checks)
    print("Signed x, pair floor, iid reward and overload", model(size, sum(prime), lengths))
    print("Empirical reward and overload", observed(bits, size, lengths, strides))
    print("Shuffled reward and overload", observed(control, size, lengths, strides))


def sieve(a, wheel, size, split, bound):
    x = 1 << a
    m = x-1
    assert gcd(m, wheel) == 1
    live = bytearray([1])*size
    merged = []
    for q in split:
        if q <= bound:
            continue
        if m % q:
            denominator = pow(2, (a-1)//2, q)*wheel*int(fmpz(2).sqrtmod(q))
            root = m*pow(denominator, -1, q) % q
            assert (m*m-x*(wheel*root)**2) % q == 0
            residues = (root, -root)
        else:
            merged.append(q)
            residues = (0,)
        for y in residues:
            start = (y-1)*((q+1)//2) % q
            if start < size:
                live[start::q] = bytes(1+(size-1-start)//q)
    return live, merged


def census(a, bound, lengths):
    started = process_time()
    x = 1 << a
    m = x-1
    primes = primes_through(SIEVE)
    primorial = prod(primes)
    split = [q for q in primes if q % 8 in (1, 7)]
    small = [q for q in split if q <= bound]
    wheel = prod(small)
    y_floor = isqrt((x-2)//(wheel*wheel))
    margin = 1 << 27
    core = isqrt((x-2)*(margin-1)**2//(wheel*margin)**2)
    size = (core+1)//2
    assert core**2*x*(wheel*margin)**2 < m*m*(margin-1)**2
    assert (core+1)**2*x*(wheel*margin)**2 > m*m*(margin-1)**2
    step = x*wheel*wheel
    labels = [m*m-step*y*y for y in range(1, 2*size, 2)]
    assert labels[-1] > SIEVE
    generated = process_time()
    live, merged = sieve(a, wheel, size, split, bound)
    sieved = process_time()
    base = fmpz(2)
    prime = bytearray(size)
    for j, keep in enumerate(live):
        if keep:
            value = labels[j]
            prime[j] = pow(base, (value-1)//4, fmpz(value)) == value-1
    proved = process_time()
    checks = set(range(0, size, 1024)) | {size-1}
    checks.update((q-1)//2 for q in merged if q < 2*size)
    for j in checks:
        value = 1+x*(x-2-(wheel*(2*j+1))**2)
        assert value == labels[j]
        assert (gcd(value, primorial) == 1) == live[j]
        assert (pow(2, (value-1)//4, value) == value-1) == prime[j]
        assert bool(fmpz(value).is_prime()) == prime[j]
    print("Height, bound, wheel, Y floor, core floor, merged", a, bound, wheel,
          y_floor, core, merged)
    print("Labels, survivors, primes, independent checks", size, sum(live), sum(prime),
          len(checks), sum(prime[j] for j in checks))
    cz, cb = local_constant(split), local_constant(small)
    raw = cb*fsum(1/log(v) for v in labels)
    exposure = [cz/log(v) if keep else 0 for v, keep in zip(labels, live)]
    total = fsum(exposure)
    ratio = sum(prime)/total
    print("E_B, E_Z, height multiplier, ratio, reject",
          raw, total, raw*(2*a*log(2))/(size*cb), ratio, ratio < FLOOR)
    half = size//2
    print("Half ratios", sum(prime[:half])/fsum(exposure[:half]),
          sum(prime[half:])/fsum(exposure[half:]))
    print("Survival and prime hashes", sha256(live).hexdigest(), sha256(prime).hexdigest())
    checked = process_time()
    windows(a, y_floor, prime, live, lengths)
    finished = process_time()
    print("CPU setup, sieve, proofs, review, windows, total",
          generated-started, sieved-generated, proved-sieved, checked-proved,
          finished-checked, finished-started)
    assert finished-started < 5
    return labels[-1], labels[0]


if __name__ == "__main__":
    ctx.threads = 1
    check_toy()
    last = 0
    for height, cutoff, first in ((67, 31, 2), (113, 73, 2), (193, 127, 4)):
        minimum, maximum = census(height, cutoff, (first, 2*first, 4*first))
        assert minimum > last
        last = maximum
