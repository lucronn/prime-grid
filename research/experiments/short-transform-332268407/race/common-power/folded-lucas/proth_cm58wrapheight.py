"""Can small rational or quadratic coordinates follow the common squaring chain?"""

from hashlib import sha256
from math import ceil, comb, gcd, isqrt, lcm, log, log1p, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat
import numpy as np

from proth_cm58lowpart import alternate
from proth_cm58momgen import primes
from proth_cm58wrapguide import FIRST, M, SIZE, mask as initial_mask
from proth_cm58wraplcm import odd_exponent, residuals
from proth_cm58wrapphase import witnesses as phase_witnesses

Q = 169_913
N = 12_818_246
MASK_HASH = "98c62ec56c3f2b8f5f0a7d74427624103bcfd61355015bb95dedd66d45396872"
BASES = (2, 29, 5, 7, 11, 13, 17, 3)
CERTIFICATE = (
    (70_343_983, 36_825_416),
    (91_753_021, 50_532_919),
    (180_447_607, 32_168_815),
    (319_436_441, 46_566_659),
    (346_962_347, 18_571_637),
    (400_994_681, 33_601_087),
    (422_403_719, 6_769_084),
    (479_494_487, 50_870_177),
)


def smooth(i):
    return all(p <= 71341 for p, _ in fmpz(FIRST+6*i).factor())


def projection(p):
    """Coordinates in the group of Q-th roots of unity over the prime field."""
    power = (p-1)//Q
    assert power*Q == p-1
    g = pow(2, power, p)
    assert g != 1 and pow(g, Q, p) == 1
    width = isqrt(Q)+1
    baby = {pow(g, j, p): j for j in range(width)}
    stride = pow(g, -width, p)
    row = []
    for base in BASES:
        target = pow(base, power, p)
        shifted = target
        for j in range(width):
            if shifted in baby:
                position = width*j+baby[shifted]
                assert position < Q and pow(g, position, p) == target
                row.append(position)
                break
            shifted = shifted*stride % p
    assert len(row) == len(BASES)
    return row


def check_rank(live):
    assert fmpz(Q).is_prime()
    rows = []
    for p, i in CERTIFICATE:
        assert live[i] and smooth(i) and fmpz(p).is_prime()
        assert (1+29*(FIRST+6*i)**2*pow(2, M, p)) % p == 0
        rows.append(projection(p))
    a = nmod_mat(rows, Q)
    assert int(a.det()) == 69906
    # The dual vector cancels every allowed scale, and sends base 3 to 1.
    vector = [int(x) for x in a.inv().tolist()[-1]]
    for j, column in enumerate(zip(*rows)):
        assert sum(u*v for u, v in zip(vector, column)) % Q == int(j == 7)
    print("Rows, determinant, dual vector", rows, int(a.det()), vector)
    for cutoff in (71341, 169657):
        d = int(odd_exponent(cutoff) % Q)
        assert d
        print("Cutoff, D mod Q", cutoff, d)


def limits(count, cutoff=None):
    """Large-coordinate bound for the original certificate or a successful subset."""
    lower = count*(M+28)-29*(1 << 27)
    b = lower//8-4
    assert 2*(1+lower//8+3*(b+3)) < lower
    assert all(fmpz(-58).jacobi(p) == -1 for p in (3, 5, 7, 11, 13))
    assert 4*b+12 < 4 << 48 and 2*b+6 < 3 << 48
    exceptions = 0
    if cutoff:
        rank = sum(1 for _ in primes(cutoff))
        exceptions = (pow(12*lower*M+1, rank).bit_length()-1)+2
        print("Extended scales, exceptions", rank, exceptions)
    # Every disjoint block of 49 small states would use 49 exceptions.
    blocks = M//49-exceptions//49
    years = blocks*(b+1)/8/320e9/31536000
    print("Labels, lower exponent, b, blocks, TB per block, years", count,
          lower, b, blocks, (b+1)/8e12, years)


def simple_fraction(value, modulus):
    """Euclidean convergents on both sides of the balanced size crossing."""
    high, low = (modulus, 0), (value, 1)
    while low[0] > abs(low[1]):
        q, rem = divmod(high[0], low[0])
        high, low = low, (rem, high[1]-q*low[1])
    centered = value if 2*value <= modulus else value-modulus
    options = [(centered, 1)]
    for num, den in (low, high):
        if den and gcd(den, modulus) == 1:
            options.append((num, den))
    return min(options, key=lambda pair: max(abs(pair[0]), abs(pair[1])))


def chain(a, d, m, compressed):
    start = process_time()
    value = pow(3, d, a)
    sizes = []
    if compressed:
        num, den = simple_fraction(value, a)
        for j in range(m):
            left, right = num.bit_length(), den.bit_length()
            sizes.append((left+right, max(left, right)))
            if j+1 < m:
                squared = num*num*pow(den*den, -1, a) % a
                num, den = simple_fraction(squared, a)
        value = num*pow(den, -1, a) % a
    else:
        for j in range(m):
            sizes.append((value.bit_length(), value.bit_length()))
            if j+1 < m:
                value = value*value % a
    return value, sizes, process_time()-start


def small():
    for m, count in ((127, 4), (127, 12), (311, 8)):
        ks = [29*(FIRST+6*i)**2 for i in range(count)]
        ns = [1+(k << m) for k in ks]
        a = prod(ns)
        d = lcm(*ks)
        expected = prod(n for n in ns if fmpz(n).is_prime())
        assert expected == prod(n for n in ns if pow(3, (n-1)//2, n) == n-1)
        reference = int(pow(fmpz(3), d << (m-1), fmpz(a)))
        measurements = {}
        for compressed in (False, True):
            times = []
            for _ in range(3):
                value, sizes, cost = chain(a, d, m, compressed)
                assert reference == value and gcd(a, value+1) == expected
                times.append(cost)
            measurements[compressed] = (sum(x for x, y in sizes)/m, max(y for x, y in sizes),
                                        1000*median(times))
        print("M, labels, bits, plain and balanced (mean total, peak part, median CPU ms)",
              m, count, a.bit_length(), measurements)


def scan(live):
    """Keep one divisor for each eligible smooth input hit by this progression."""
    found = {}
    for q in range(169659, 171882, 2):
        if not fmpz(q).is_prime():
            continue
        for c in range(SIZE//(2*q)+1, 12*SIZE//(2*q)+1):
            p = 2*c*q+1
            if fmpz(-58).jacobi(p) != 1 or not fmpz(p).is_prime():
                continue
            for i in alternate(p):
                if live[i] and smooth(i):
                    found.setdefault(i, p)
    assert all(found[i] == p for p, i in CERTIFICATE)
    return found


def extend(live, report=False):
    found = scan(live)
    extra = phase_witnesses(live)
    for i, p in extra.items():
        found.setdefault(i, p)
    for i, p in found.items():
        assert live[i] and SIZE < p < 12*SIZE and fmpz(p).is_prime() and smooth(i)
        assert (1+58*(FIRST+6*i)**2*pow(4, (M-1)//2, p)) % p == 0
        live[i] = 0
    assert live.count(1) == N and sha256(live).hexdigest() == MASK_HASH
    if report:
        print("Fresh, phase hits, remaining, excluded, SHA-256", len(found), len(extra),
              N, SIZE-N, MASK_HASH)
    return live


def mask():
    return extend(initial_mask())


def refresh(live):
    histogram = np.zeros(180002, dtype=np.int64)
    for _, row in residuals(live):
        histogram += np.bincount(np.minimum(row, 180001), minlength=len(histogram))
    total = histogram.cumsum()
    assert total[-1] == N and total[71341] == 4968938-852 and total[169657] == 5923746-852
    for mean, expected in ((1.78825, 71359), (1.5, 169709)):
        needed = ceil(log(0.5)/log1p(-mean/N))
        bound = int(np.searchsorted(total, needed))
        size = int(total[bound])
        assert bound == expected and fmpz(bound).is_prime()
        p = arb(str(mean))/N
        chance = sum(comb(size, r)*p**r*(1-p)**(size-r) for r in range(1, 9))
        assert chance > arb(1)/2 and (1-p)**(needed-1) > arb(1)/2
        print("Mean, required, new cutoff, previous and current counts, D bits, probability",
              mean, needed, bound, total[bound-1], size, odd_exponent(bound).bit_length(),
              chance.str(13))
        limits(size, bound)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 192
    start_time = process_time()
    limits(4_968_938)
    limits(5_923_746)
    small()
    before_mask = process_time()
    live = initial_mask()
    check_rank(live)
    refresh(extend(live, True))
    print("CPU controls, total", before_mask-start_time, process_time()-start_time)

