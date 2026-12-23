"""Inverse graph rectangles, full-phase jumps and clipped minors for dyadic.md."""

from collections import defaultdict
from itertools import combinations, permutations
from math import comb, gcd, isqrt, prod

from overlap_check import factor
from primitive import divisors
from smooth import row_rank
from structure import primes_through


TARGET = 332_192_807


def inverse_pair(i, modulus):
    d = 4*i+1
    e = (-pow(d, -1, modulus)) % modulus
    return e, (d*e+1)//modulus


def cut_rank(points, mask, size):
    """Count rectangles by their two columns, retaining original bit positions."""
    rows = defaultdict(list)
    column_bits = {}
    for point in points:
        column = point & ~mask
        rows[point & mask].append(column)
        if column not in column_bits:
            column_bits[column] = 1 << len(column_bits)
    rank = row_rank(sum(column_bits[c] for c in columns) for columns in rows.values())
    # The first differing bit is the same in both coordinates. Row and
    # column degrees thus cost only the slots paired entirely on one side.
    split = ((mask % size) ^ (mask // size)).bit_count()
    assert rank >= 1 << split
    seen = defaultdict(list)
    rectangles = 0
    for row, columns in rows.items():
        for left, right in combinations(sorted(columns), 2):
            previous = seen[left, right]
            u = (right % size) - (left % size)
            for other in previous:
                x = (row % size) - (other % size)
                assert x and u and (8*x*u) % size == 0
            rectangles += len(previous)
            previous.append(row)
    return rank, rectangles


def graph_controls():
    for n in (5, 6, 7, 9):
        width = n-2
        size = 1 << width
        outputs = []
        for i in range(size):
            e, _ = inverse_pair(i, 4*size)
            j = (e+1)//4
            assert 1 <= j <= size and (j*(1+4*i)-i) % size == 0
            outputs.append(j-1)
        assert sorted(outputs) == list(range(size))
        for i, k in permutations(range(size), 2):
            change = outputs[k]-outputs[i]
            assert (change*(1+4*i)*(1+4*k) - (k-i)) % size == 0
            assert (change & -change) == ((k-i) & (i-k))

        points = [i + size*y for i, y in enumerate(outputs)]
        balanced = []
        halves = []
        rectangles = 0
        for mask in range(size**2):
            slots = mask.bit_count()
            if 2*width <= 3*slots <= 4*width:
                rank, count = cut_rank(points, mask, size)
                rectangles += count
                balanced.append(rank)
                if slots == width:
                    halves.append(rank)
        assert len(halves) == comb(2*width, width)
        print("graph n, ordered pairs, balanced cuts/min rank, equal cuts/min rank, rectangles",
              n, size*(size-1), len(balanced), min(balanced), len(halves), min(halves),
              rectangles)


def slope_prefix(slope, length, order):
    """Lift slope*(1+4a)^2=1 one bit at a time, starting modulo eight."""
    a = 0
    for bit in range(length.bit_length()-4):
        if slope*(1+4*a)**2 % (1 << (bit+4)) != 1:
            a += 1 << bit
    if a == 0 or (1+4*a) % order == 0:
        a += length//8
    assert 0 < a < length and (1+4*a) % order
    assert pow(1+4*a, -2, length) == slope
    return a


def phase_jumps(n, order, bound):
    modulus = 1 << n
    length = 1 << ((n-2)//2)
    low = modulus//(4*length)
    assert 8*order*bound**2 < length
    last = (length-1)//order
    jumps = {}
    for slope in range(bound+1, 2*bound, 8):
        a = slope_prefix(slope, length, order)
        b = a*pow(1+4*a, -1, low) % low
        carry = ((1+4*a)*b-a)//low
        start = -carry*pow(1+4*a, -1, length) % length
        step = order*slope
        # Locate each wrap independently of the full-modulus inverse below.
        positions = {(k*length-start+step-1)//step for k in range(1, slope+1)}
        positions = {j for j in positions if j <= last}
        assert len(positions) >= slope-1
        for j in positions:
            before = a + low*order*(j-1)
            e0, h0 = inverse_pair(before, modulus)
            e1, h1 = inverse_pair(before+low*order, modulus)
            assert (e0+1)//4 == b + low*((start+(j-1)*step) % length)
            assert (e1+1)//4 == b + low*((start+j*step) % length)
            assert (h1-h0) % order == -(1+4*a) % order != 0
        for other, previous in jumps.items():
            assert len(previous & positions) <= gcd(slope, other)
        jumps[slope] = positions
    private = [positions.difference(*(v for t, v in jumps.items() if t != slope))
               for slope, positions in jumps.items()]
    assert all(private)
    print("phase n, slopes, jumps, private jumps, minimum private per row",
          n, len(jumps), sum(map(len, jumps.values())), sum(map(len, private)),
          min(map(len, private)))


def clipped_minor(n, low, length, blocks):
    """Use one block of seven to orient each subset product modulo four."""
    modulus = 1 << n
    number = 2*modulus-1
    products = [1]
    for block in blocks:
        products += [d*block for d in products]
    endpoints = [d if d % 4 == 3 else 7*d for d in products]
    rows = []
    columns = []
    for e in endpoints:
        d, remainder = divmod(number, e)
        assert not remainder and gcd(d, e) == 1 and d % 4 == 1
        x, a = divmod((d-1)//4, low)
        assert x == 2*length//e and x*e >= length
        rows.append(a)
        columns.append(x)
    assert len(set(rows)) == len(set(columns)) == len(endpoints)
    for r, a in enumerate(rows):
        for c, x in enumerate(columns):
            i = a+low*x
            e, h = inverse_pair(i, modulus)
            if h <= 4:
                assert e < 4*low
            assert (h <= 4 and gcd(4*i+1, e) == 1) == (r == c)
            if r == c:
                assert (e, h) == (endpoints[r], 2)
    return len(endpoints)


def clipped_controls():
    primes = primes_through(1000)
    for n in (17, 23, 29, 35, 47):
        number = (1 << (n+1))-1
        powers = factor(number, primes)
        assert all(p in primes for p, _ in powers) and (7, 1) in powers
        blocks = sorted(p**e for p, e in powers if p != 7)
        ranks = []
        for bits in range(3, n-4):
            low, length = 1 << bits, 1 << (n-2-bits)
            whole = 7
            chosen = []
            for block in blocks:
                if whole*block > min(low, 2*length):
                    break
                chosen.append(block)
                whole *= block
            assert whole <= low and whole <= 2*length
            ranks.append(clipped_minor(n, low, length, chosen))
        print("clipped n, minors, entries, largest minor rank",
              n, len(ranks), sum(r*r for r in ranks), max(ranks))


def target_bounds():
    exponent = TARGET+1
    primes = primes_through(isqrt(exponent))
    assert exponent % 3 == 0 and exponent % 7 != 0
    # Orders 1 and 6 are the Zsigmondy exceptions; order 3 supplies seven.
    totients = []
    for t in divisors(exponent):
        if t not in (1, 3, 6):
            totients.append(prod((p-1)*p**(e-1) for p, e in factor(t, primes)))
    totients.sort()
    assert len(totients) == 93
    selected = totients[:90]
    assert sum(selected) == 145_097_059
    # Each cyclotomic logarithm loses <2 bits. All extra LTE factors divide E.
    height = sum(selected) + 2*len(selected) + (7*exponent).bit_length()
    first_low = height + 27 - 2
    # 2L >= Q gives distinct floor(2L/e) for e | Q, with floor(2L/e)*e >= L.
    last_low = TARGET - 2 - height + 1
    assert first_low <= last_low
    assert first_low + 2 >= height + 27 and TARGET-2-last_low+1 >= height
    print("target totient sum, Q bit ceiling, first/last low width, cuts, rank exponent",
          sum(selected), height, first_low, last_low, last_low-first_low+1, len(selected))
    # For S=2^v the private-jump pruning keeps at least S/(4096(1+log(2S))).
    length_bits = (TARGET-2)//2
    v = (length_bits-32)//2
    assert 32+2*v <= length_bits
    assert 100+70*(v+1) < 100*(1 << 26)
    print("target phase slope bits, rank exponent above", v, v-38)


if __name__ == "__main__":
    graph_controls()
    for case in ((36, 5, 32), (37, 5, 32), (42, 17, 64)):
        phase_jumps(*case)
    clipped_controls()
    target_bounds()
