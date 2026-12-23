"""Share a lifted circle sweep on the common 3-power progression."""
from collections import Counter
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_parallel_sqjointgoldhold import OFFSET, POWER, ROWS
from grid_parallel_sqjointgoldlift import core
from grid_parallel_sqjointpath import lift_square


def sweep(power, block, start, length):
    """Yield address, odd coordinate and twice the other odd coordinate."""
    step = 4*block
    limit = isqrt(1+power*(start+8*(length-1)))
    assert step*step % power == 0 and 2*limit < power
    for first in range(3, min(step, limit+1), 3):
        if first % 4 == 0:
            continue
        root = lift_square(1-first*first, power)
        slope = -step*first*pow(root, -1, power) % power
        second = (step*step+slope*slope)//power
        diff = 2*((first*step+root*slope)//power)+second
        norm = (first*first+root*root-1)//power
        for u in range(first, limit+1, step):
            # Center the second coordinate before reading the norm quotient.
            delta = norm-start
            if 2*root > power:
                delta += power-2*root
            if 0 <= delta < 8*length and delta % 8 == 0:
                v = min(root, power-root)
                x, z = (u, v) if u % 2 else (v, u)
                yield delta//8, x, z
            norm += diff
            diff += 2*second
            root += slope
            if root >= power:
                norm += power-2*root
                diff -= 2*slope
                root -= power


def direct(m):
    count = 0
    for z in range(2, isqrt(m)+1, 4):
        x = isqrt(m-z*z)
        count += x*x+z*z == m
    return count


def split_rank(points, block, bits):
    """Rank of the actual low/high incidence matrix over F₂ for class zero."""
    columns = {}
    rows = {}
    for index, x, z in points:
        if index % (1 << bits):
            continue
        u, low_x = divmod((x-1)//2, block)
        v, low_z = divmod((z-2)//4, block)
        row = low_x, low_z
        col = columns.setdefault((u, v), len(columns))
        rows[row] = rows.get(row, 0) ^ (1 << col)
    basis = {}
    for value in rows.values():
        while value:
            pivot = value.bit_length()-1
            if pivot not in basis:
                basis[pivot] = value
                break
            value ^= basis[pivot]
    return len(basis)


def check_modes():
    """Direct numerical check of the Fourier bound on small complete conics."""
    largest = 0
    for a in range(1, 6):
        power = 3**a
        x = np.arange(power)
        squares = x*x
        table = (squares[:, None]+squares[None, :]) % power == 1
        assert table.sum() == 4*power//3
        amplitudes = abs(np.fft.fft2(table))
        amplitudes[0, 0] = 0
        common = np.gcd(np.gcd(x[:, None], x[None, :]), power)
        largest = max(largest, float((amplitudes/np.sqrt(power*common)).max()))
    assert largest < 4
    print("Largest reduced nonconstant Fourier ratio", largest)


def check_minor(bits, address):
    """Place one point on each of 16 different slopes in the specified class."""
    high = 3**137
    block = 3*high
    power = high*block
    length = 1 << (power.bit_length()-10)
    first = 1+4*power*(24*length+1)
    stride = 1 << bits
    threshold = high >> (54+2*bits)
    lows, highs = [], []
    for j in range(16):
        slope = 3*((threshold+2)//3+j)
        x = lift_square(pow(1+slope*slope, -1, block), block)
        if x % 2 == 0:
            x += block
        z = slope*x % block
        z += block*((2-z)*pow(block, -1, 4) % 4)
        intercept = -((x*x+z*z-1)//block)*pow(8*x, -1, high) % high
        u = (high+15)//16
        v = (53*high+1023)//1024
        v += -v % stride
        for bit in range(bits):
            delta = (x+4*block*u)**2+z*z-first-8*power*address
            if delta & (8 << bit):
                u += 1 << bit
        rem = (intercept-u-slope*v)*pow(stride, -1, high) % high
        dv, du = divmod(rem, slope)
        lows.append((x, z))
        highs.append((u+stride*du, v+stride*dv))
    for i, (x, z) in enumerate(lows):
        for j, (u, v) in enumerate(highs):
            m = (x+4*block*u)**2+(z+4*block*v)**2
            index, rem = divmod(m-first, 8*power)
            assert 0 <= index < length
            assert (rem == 0 and index % stride == address) == (i == j)
    print("Explicit 16-row minor, index bits, residue", bits, address)


def reduced(a):
    power = 3**a
    block = 3**((a+1)//2)
    offset = power.bit_length()-7
    start = 4*(3*(1 << offset)+1)
    length = 1 << (offset-3)
    labels = [1+power*(start+8*i) for i in range(length)]
    begin = process_time()
    points = list(sweep(power, block, start, length))
    counts = Counter(i for i, x, z in points)
    elapsed = process_time()-begin
    assert len(points) == len(set(points))
    assert all(x % 2 and z % 4 == 2 and x*x+z*z == labels[i] for i, x, z in points)
    if a <= 11:
        begin = process_time()
        reference = [direct(m) for m in labels]
        print("Direct count CPU ms", round(1000*(process_time()-begin), 3))
        assert reference == [counts[i] for i in range(length)]
    else:
        # Check a subset of the large row by direct circle enumeration too.
        assert all(direct(labels[i]) == counts[i] for i in range(0, length, 256))
    expected = [core(m) for m in labels]
    assert all(bool(counts[i] % 2) == bool(p) for i, p in enumerate(expected))
    begin = process_time()
    primes = [i for i, m in enumerate(labels) if fmpz(m).is_prime()]
    prime_time = process_time()-begin
    assert primes == [i for i, p in enumerate(expected) if p == labels[i]]
    ranks = [split_rank(points, block, bits) for bits in (0, 1, 3)]
    print("a, addresses, points, odd counts, primes, ranks, sweep ms, FLINT prime ms",
          a, length, len(points), sum(map(bool, expected)), len(primes), ranks,
          round(1000*elapsed, 3), round(1000*prime_time, 3))


def scale():
    assert OFFSET == ROWS+3 and POWER % 2 == 1
    log3 = arb(3).log()/arb(2).log()
    ratio = arb(2)**(POWER*log3-ROWS)
    # Norm bounds after dividing by P², with slack for the endpoint offsets.
    assert 96/ratio+arb("1e-10") < arb(64**2+53**2)/256**2
    assert arb(65**2+54**2)/256**2 < 104/ratio-arb("1e-10")
    assert 104/ratio < arb(1)/4
    steps = (104*ratio).sqrt()/4
    assert 78 < steps < arb("78.153")
    assert 1+POWER*arb(3).log() < 2**27
    assert 2*29+73-POWER*log3/4 < -41_942_890
    print("Points per address, relative sampling success", float(arb.pi()/3),
          float(3/arb.pi()))
    b = POWER//2
    log_s = b*log3
    assert 83_886_048 < log_s < 83_886_049 and b+1 < 2**26
    for bits in (0, 7, 29):
        assert log_s-(54+2*bits)-1-(12+bits) > 3
        print("Index bits, rank strictly above 2^", bits, 83_886_048-57-2*bits)
    print("P / addresses, updates per address", float(ratio), float(steps))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 140
    scale()
    check_modes()
    check_minor(0, 0)
    check_minor(7, 5)
    check_minor(29, 123_456_789)
    for exponent in (7, 9, 11, 13):
        reduced(exponent)
