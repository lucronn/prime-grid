"""Count one mark per integer by paired squarefree-divisor sums on an affine line."""
from bisect import bisect_right
from itertools import accumulate, combinations_with_replacement, product
from math import gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_depth import BITS, LEAVES, N, TWO
from grid_affine_root_mass import DEGREE, DIVISOR_BITS, FAILURE, WHEEL
from grid_affine_support import LINES, WIDTH
from grid_strip_holdout import small_primes


RING = 2**32+1
CHANNELS = 7


def character_table():
    rows = {}
    for k in range(64):
        values = tuple(pow(2, k << j, RING) for j in range(6))
        for sign in (1, -1):
            residue = sign*pow(5, k, 256) % 256
            assert residue not in rows
            rows[residue] = (sign, *values)
    assert set(rows) == set(range(1, 256, 2))
    for residue, row in rows.items():
        assert prod(1+x for x in row) % RING == 128*(residue == 1)
        if residue != 1:
            assert any(x % RING == RING-1 for x in row)
    return rows


CHAR = character_table()
PAIR = {r: tuple((x+y) % RING for x, y in zip(row, CHAR[pow(r, -1, 256)], strict=True))
        for r, row in CHAR.items()}


def correction(g):
    """Sum mu(a) chi(a) over a|g, used only on repeated prime powers."""
    terms = [0]*CHANNELS
    for d in range(1, isqrt(g)+1, 2):
        if g % d:
            continue
        for a in (d,) if d*d == g else (d, g//d):
            mu = int(fmpz(a).moebius_mu())
            if mu:
                for j, value in enumerate(CHAR[a % 256]):
                    terms[j] += mu*value
    return [v % RING for v in terms]


def sweep(first, step, count):
    """One divisor progression shared by all labels and all seven characters."""
    assert first > 1 and first % 256 == 1 and step > 0 and step % 256 == 0
    top = first+step*(count-1)
    sums = [[0]*CHANNELS for _ in range(count)]
    corrections = {}
    for m in range(1, isqrt(top)+1, 2):
        common = gcd(m, step)
        if first % common:
            continue
        period = m//common
        offset = -(first//common)*pow(step//common, -1, period) % period
        for i in range(offset, count, period):
            n = first+step*i
            if m*m > n:
                continue
            weights = CHAR[m % 256] if m*m == n else PAIR[m % 256]
            g = gcd(m, n//m)
            row = sums[i]
            if g == 1:
                for j, weight in enumerate(weights):
                    row[j] += weight
            else:
                if g not in corrections:
                    corrections[g] = correction(g)
                for j, (v, w) in enumerate(zip(corrections[g], weights, strict=True)):
                    row[j] += v*w
    raw = [prod(row) % RING for row in sums]
    marks = [pow(v, 64, RING) for v in raw]
    return raw, marks


def sieve(first, step, count):
    """For a reduced class, remove forbidden primes through the square root."""
    assert gcd(first, step) == 1
    keep = bytearray([1])*count
    for p in small_primes(isqrt(first+step*(count-1))):
        if p % 256 == 1 or step % p == 0:
            continue
        offset = -first*pow(step, -1, p) % p
        if offset < count:
            keep[offset::p] = bytes(1+(count-1-offset)//p)
    return keep


def reciprocal(bits, limit):
    """Upper Euler-product and first-moment constants for split primes."""
    low = max(bits, 33)
    ell = low*TWO.log()
    ratio = (arb(limit)/low).log()
    mass = ratio/DEGREE+(1/ell+2/ell**2)/840
    moment = arb(limit-low)/DEGREE+(ratio+2/ell)/(840*TWO.log())
    if bits < 33:
        extra = arb(4)/256*(1/((bits-8)*TWO.log())+(arb(25)/(bits-8)).log())
        mass += extra
        moment += 33*extra
    return (mass+1/(TWO**bits-1)).exp(), moment/(1-TWO**-bits)


def one_draw():
    """Combine the dP interval estimate with a capped divisor sum on the tail."""
    high = (N+2)//2
    budget = N-BITS*LEAVES-WHEEL.bit_length()-2050
    cap = budget-high
    cutoff = DIVISOR_BITS
    assert 0 < cap < cutoff < high and 4*cap < N
    assert budget == 221_241_865 and high == 166_096_406 and cutoff == 76_000_000
    error = TWO**-115
    for bits in (22, 76):
        short_mass, short_moment = reciprocal(bits, cutoff)
        mass, moment = reciprocal(bits, high)
        for weight in (1, 2):
            envelope = short_mass**weight
            early = envelope-1+weight*envelope*short_moment/(N-cutoff)
            early *= (1+error)*(N+2)/((1-error)*N)
            tail = 2*mass/high+TWO.log()*TWO**-2048
            tail *= weight*(N+2)*mass*moment/((1-error)*cap)
            chance = 1/(1+early+tail)-FAILURE-LEAVES*TWO**-511
            expected = {(22, 1): "0.79468", (22, 2): "0.65137",
                        (76, 1): "0.80983", (76, 2): "0.67420"}
            assert chance > arb(expected[bits, weight])
            print("Trial bits, weight, small D, tail, lower hit probability",
                  bits, weight, early.str(11), tail.str(11), chance.str(11))


def cap_control():
    """Enumerate exponents at synthetic primes with integer log weights."""
    checks = 0
    cap = 4
    for count in range(1, 5):
        for items in combinations_with_replacement(product(range(1, 8), range(1, 4)), count):
            size = sum(x*e for x, e in items)
            if size <= 4*cap or size-max(x for x, e in items) <= cap:
                continue
            # Equal log weights still represent distinct formal primes.
            values = [0]
            for x, e in items:
                values = [v+j*x for v in values for j in range(e+1)]
            mass = sum(min(v, cap) for v in values if 2*v <= size)
            assert mass >= cap and 2*mass >= cap*(1 << (count-1))
            checks += 1
    assert checks > 1000
    print("Capped-divisor controls", checks)


def controls():
    assert pow(2, 32, RING) == RING-1 and pow(2, 64, RING) == 1
    assert LINES*WIDTH == (1 << 26) < RING
    wide = ((N+2)//22+26+31)//32
    assert wide == 471_866 and gcd(7, 64*wide) == 1
    assert 32*wide > (N+2)//22-1+26
    for a in range(64):
        value = pow(128, a, RING)
        assert pow(value, 64, RING) == 1
        assert pow(value, 55, RING) == pow(2, a, RING)
    # Check the unpaired formula against the sweep, including square centers,
    # repeated factors and a common divisor of every label and the stride.
    checked = 0
    for first, step, count in ((257, 256, 1024), (257**2, 256*257, 32),
                               (257*769, 256*769, 16), (257**2*769, 256, 1)):
        raw, marks = sweep(first, step, count)
        for i, value in enumerate(raw):
            n = first+step*i
            sums = [0]*CHANNELS
            for m in range(1, isqrt(n)+1, 2):
                if n % m:
                    continue
                for d in (m,) if m*m == n else (m, n//m):
                    if fmpz(d).moebius_mu():
                        for j, v in enumerate(CHAR[d % 256]):
                            sums[j] += v
            assert value == prod(sums) % RING
            if n <= 8193:
                assert value == sum(pow(x, 128, n) == n-1 for x in range(n))
            checked += 1
        if first == 257**2*769:
            assert raw == [128**2] and marks == [1]
    print("Paired vs full divisor controls", checked)
    print("Odd-divisor loop exponent at target", N//2-1)


def compare(bits, q):
    x = 1 << bits
    step = 768*q
    count = (x+step-1)//step
    first = 1+256*q*pow(256*q, -1, 3)+step*count
    assert fmpz(q).is_prime() and x < first < first+step*(count-1) < 3*x < q**3
    times = [[], [], []]
    for _ in range(3):
        start = process_time()
        raw, marks = sweep(first, step, count)
        times[0].append(process_time()-start)
        start = process_time()
        keep = sieve(first, step, count)
        times[1].append(process_time()-start)
        start = process_time()
        prime = [bool(fmpz(first+step*i).is_prime()) for i in range(count)]
        times[2].append(process_time()-start)
        assert marks == list(keep)
        assert all(not flag or marks[i] for i, flag in enumerate(prime))

    # Drawing a zero-based uniform rank and descending via prefixes is exact.
    prefix = list(accumulate(marks))
    total = sum(marks) % RING
    assert total == prefix[-1]
    selected = [bisect_right(prefix, rank) for rank in range(total)]
    assert selected == [i for i, flag in enumerate(keep) if flag]
    # Check the optional weight-two projection on these small squarefree grids.
    weights = [pow(v, 55, RING)*pow(2, -1, RING) % RING for v in raw]
    assert all(weights[i] == (1 if prime[i] else 2) for i in selected)
    print("Bits, width, marks, primes, sum with weight two, projection / sieve / prime ms",
          bits, count, total, sum(prime), sum(weights),
          *(round(1000*median(samples), 4) for samples in times))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    start_time = process_time()
    controls()
    cap_control()
    one_draw()
    for bits, q in ((24, 541), (32, 4099), (39, 12289)):
        compare(bits, q)
    print("CPU seconds", round(process_time()-start_time, 3))
