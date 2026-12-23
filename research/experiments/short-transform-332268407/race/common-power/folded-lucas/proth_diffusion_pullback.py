"""Independent finite checks for the gap change of variables and its rank."""

from math import isqrt
from time import process_time

from proth_diffusion_walk import EXPONENT


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            pivot = row.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return len(pivots)


def coordinates(width, layer):
    """Map (x,y) to the class of the squared gap, using actual odd lifts."""
    modulus = 1 << width
    size = modulus//4
    lifts = {(a*a-1)//8 % size: a for a in range(1, modulus//2, 2)}
    assert len(lifts) == size
    table = []
    unit = 4**(layer-1)
    for x in range(size):
        a = lifts[x]
        row = []
        for y in range(size):
            t = lifts[y]
            gap = (a+4*unit*t*t*pow(a, -1, modulus)) % modulus
            z = (gap*gap-1)//8 % size
            shift = unit*(1+8*y)
            assert z == (x+shift+2*shift**2*pow(1+8*x, -1, size)) % size
            row.append(z)
        table.append(row)
    return table


def boolean_checks():
    total = 0
    for width in range(3, 10):
        size = 1 << (width-2)
        for layer in range(1, 5):
            table = coordinates(width, layer)
            unit = 4**(layer-1)
            rows = [sum((z == 0) << y for y, z in enumerate(row)) for row in table]
            assert rank(rows) == max(1, size//(8*unit))
            # A bit h of the packed value stores binom(z,h) mod 2.
            values = [1]
            for _ in range(1, size):
                values.append(values[-1] ^ (values[-1] << 1))
            coeff = [values[z] ^ values[x] for x, row in enumerate(table) for z in row]
            for bit in range(2*(width-2)):
                mask = 1 << bit
                for slot in range(size*size):
                    if slot & mask:
                        coeff[slot] ^= coeff[slot ^ mask]
            for slot, word in enumerate(coeff):
                i, k = divmod(slot, size)
                assert word & ((1 << (i+4*k+unit))-1) == 0
                if k == 0 and i+unit < size:
                    assert word >> (i+unit) & 1
            total += size*size
    print("Checked binomial coefficient words", total)


def false_edge(r, width, layer, f, offset, t):
    """Locate an unmarked reduced edge via a monotone integer search."""
    scale = 1 << r
    base = 1 << (r//2-2)
    period = 1 << (width+layer)
    assert base >= (1 << 14)*period**3
    target = 58*scale**2
    root = isqrt(target)

    def data(slot):
        z = offset+slot*period
        u = base+z
        a = f*u*u-58//f
        k = (scale*f*u-root+a-1)//a
        return k-16*base+16*z, a, scale*f*u-k*a

    first, a, _ = data(0)
    residue = (16*offset-(t << layer)*pow(a, -1, period)) % period
    goal = first+1+(residue-first-1) % period
    low = 0
    high = (isqrt(period*base)-offset)//period
    assert data(high)[0] >= goal
    while high-low > 1:
        mid = (low+high)//2
        if data(mid)[0] < goal:
            low = mid
        else:
            high = mid
    value, a, b = data(high)
    c, remainder = divmod(target-b*b, a)
    assert value == goal and remainder == 0
    assert 0 < b <= root and root-b < a <= root+b
    assert b % period == t << layer and c-a > 4*scale
    assert a % 8 == (7 if f == 1 else 3)
    return a


def witness_checks():
    count = 0
    for width, layer in ((4, 1), (5, 1), (5, 2), (5, 3), (7, 1)):
        r = 6*(width+layer)+32
        size = 1 << (width-2)
        seen = set()
        for f in (1, 29):
            for offset in range(1, 1 << (width+layer), 2):
                for t in range(1, 1 << width, 2):
                    a = false_edge(r, width, layer, f, offset, t)
                    seen.add(((a*a-1)//8 % size, (t*t-1)//8 % size))
                    count += 1
        assert len(seen) == size**2
    target_r = (EXPONENT-3)//2
    assert target_r % 2 == 0 and (target_r-32)//6 == 27_682_728
    print("Verified false edges and target bound on w+j", count, (target_r-32)//6)


if __name__ == "__main__":
    start = process_time()
    boolean_checks()
    witness_checks()
    print("CPU seconds", round(process_time()-start, 4))
