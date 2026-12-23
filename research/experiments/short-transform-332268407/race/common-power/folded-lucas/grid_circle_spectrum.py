"""Measure exact characteristic-two spectral support on the cyclic Prime Grid."""
from fractions import Fraction
from math import gcd

from flint import ctx, nmod_mat, nmod_poly
import numpy as np

from grid_circle_cyclic import EXP, FIELD, GEN, GROUPS, LENGTH, ORDER, SIZE, probability
from grid_circle_tracks import Q, RESIDUE, weighted_row
from grid_record_pixels import LAST, viewer_rows
from proth_eta import generator


def support(bits):
    """Count nonzero Fourier values via roots shared with z^M+1."""
    m = len(bits)
    assert m % 2
    period = nmod_poly([1]+[0]*(m-1)+[1], 2)
    row = nmod_poly(bits.tolist(), 2)
    count = m-row.gcd(period).degree()
    if m <= 127:
        shifts = nmod_mat([np.roll(bits, i).tolist() for i in range(m)], 2)
        assert count == shifts.rank()
    return count


def first_read(bits, step):
    """Evaluate every start at once using the full 31 groups, each of size C."""
    width = SIZE
    block = bits
    group = np.zeros_like(bits)
    span = 1
    offset = 0
    while width:
        if width & 1:
            group ^= np.roll(block, -offset*step)
            offset += span
        width >>= 1
        if width:
            block = block ^ np.roll(block, -span*step)
            span *= 2
    assert offset == SIZE
    words = np.zeros_like(bits)
    for g in range(1, GROUPS+1):
        words ^= g*np.roll(group, -(g-1)*SIZE*step)
    return words


def compare(bits, step, count):
    """The lost frequencies are precisely supported roots of order dividing d."""
    d = gcd(step, len(bits))
    folded = np.bitwise_xor.reduce(bits.reshape(-1, d), axis=0)
    expected = count-support(folded)
    words = first_read(bits, step)
    for bit in range(5):
        assert support((words >> bit) & 1) == expected
    return expected


def separated_check(marks, mark_rank):
    """Direct start-by-step matrices with one position per group."""
    m = len(marks)
    assert all(gcd(i, m) == 1 for i in range(1, GROUPS))
    steps = np.arange(m)
    starts = steps[:, None]
    table = np.zeros((m, m), np.uint8)
    for i in range(GROUPS):
        table ^= (i+1)*marks[(starts+i*steps) % m]
    nonconstant = mark_rank-int(marks.sum() % 2)
    ranks = []
    for bit in range(5):
        rank = nmod_mat(((table >> bit) & 1).tolist(), 2).rank()
        assert rank*(16-int(bit == 0)) >= nonconstant
        ranks.append(rank)
    print("  ranks across starts and steps, C=1", *ranks)


def grid_check(p):
    m = (1 << p)-1
    assert gcd(7*SIZE, m) == 1
    maximum = RESIDUE+Q*(2*m-1)
    assert maximum <= LAST
    raw = viewer_rows(f"process.stdout.write(primeProgression({maximum},{m},{Q}).reverse());")
    primes = np.frombuffer(raw, np.uint8)
    sums, counts = weighted_row(2*m-1, m)
    marks = (counts & 1).astype(np.uint8)
    assert np.array_equal(marks, sums & 1)
    assert np.any(primes) and np.all(primes <= marks)

    a = (-RESIDUE*pow(Q, -1, 7)-m) % 7
    first = RESIDUE+Q*(m+a)
    assert first % 7 == 0
    c = (-(first//7)*pow(Q, -1, 7)) % 7
    column = marks[a::7]
    assert not np.any(primes[a::7])
    assert not np.any(column[np.arange(len(column)) % 7 != c])
    prime_rank, mark_rank = support(primes), support(marks)
    assert prime_rank > len(column) and 2*mark_rank > len(column)
    result = compare(marks, 1, mark_rank)
    print(p, m, int(primes.sum()), int(marks.sum()), len(column), int(column.sum()),
          prime_rank, mark_rank, result)
    if p in (5, 7):
        separated_check(marks, mark_rank)
    if p == 11:
        for step in (0, 23, 89):
            print("  step, support per first bit", step, compare(marks, step, mark_rank))


def constants():
    """Check the prize-size inequalities using small integers and interval bounds."""
    generator()
    probability()
    assert GROUPS == 31 and SIZE == 5 << 19
    assert gcd(EXP, 26) == 1 and LENGTH < EXP
    assert gcd(pow(2, EXP, 7*SIZE)-1, 7*SIZE) == 1
    for groups in (15, 16):
        assert groups*SIZE < ORDER
        assert GEN**(groups*SIZE) != FIELD.one()
    # M > 128. Deduct at most 1/2 for rounding and M/(2p+1) for the kernel.
    assert Fraction(1, 14)-Fraction(1, 256)-Fraction(1, 2*EXP+1) > Fraction(129, 128*16)
    assert 16*SIZE < 1 << 26


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    constants()
    print("p M primes marks seventh-column marks-in-column prime-rank mark-rank first-bit-rank")
    for exponent in (5, 7, 11, 13, 17):
        grid_check(exponent)
