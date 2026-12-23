"""Constant-size evaluation of the fixed multiplicity-two sums."""

from itertools import combinations
from time import process_time


LABELS = (5, 21, 29)
PERIOD = sum(1 << i for i in (0, 1, 2, 3, 5, 7, 8, 11))


def reciprocal(index):
    """Coefficient in 1/(1+X^8+X^32) over F2."""
    if index < 0 or index % 8:
        return 0
    return (PERIOD >> ((index//8) % 15)) & 1


def distinct(m, x, y):
    """Sum the unequal-weight binomials for a single pair of high weights."""
    z = m-4-3*x
    low = (m+y-1) % 8
    other = (z-4*low) % 8
    if z < 4 or low & other:
        return 0
    power = 1 << (z.bit_length()-3)
    if power < 8:
        value = int(z == 4*low+other and low > other)
    else:
        index = z-4*power-4*low-other
        value = reciprocal(index) ^ reciprocal(index-power)

    # The high-bit comparison includes j=0 whenever k>q there.
    weight, remainder = divmod(m+x+y, 5)
    if not remainder and weight % 2 == 0:
        k = m+y-1-4*weight
        q = z-4*k
        value ^= int(k > q >= 0 and not k & q)
    return value


def parallel(left, right, minimum, parity):
    """Count nonnegative disjoint left-4a and right-4a for the allowed a."""
    maximum = max(left, right)
    gap = abs(left-right)
    assert gap <= 5
    count = 0
    for large in range(gap, 8):
        weight, remainder = divmod(maximum-large, 4)
        allowed = not remainder and weight >= minimum and weight % 2 == parity
        if allowed and not large & (large-gap):
            count += 1
    for tail in range(gap):
        if tail & ((tail-gap) % 8):
            continue
        if (maximum-tail-4*parity) % 8:
            continue
        limit = maximum-4*minimum-tail
        if limit >= 8:
            count += limit.bit_length()-3
    return count % 2


def components(m, u):
    assert m >= 15 and m % 2 and u in LABELS
    first = second = overflow = high = repeat = 0
    for v in range(u):
        w = u-1-v
        x, y = v.bit_count(), w.bit_count()
        first ^= distinct(m, x, y)
        if v > w:
            continue
        for parity in (0, 1):
            if ((2*m+x+y-1+parity)//2) % 2:
                second ^= parallel(m+y-1, m+x-1-int(v == w), (m+x+y+4)//5, parity)
    for v in range((u-1)//2):
        x, y = v.bit_count(), (u-2-v).bit_count()
        overflow ^= parallel(m+y, m+x, (m+x+y+6)//5, (m+x+y) % 2)
    for shift in range(1, u.bit_length(), 2):
        total = u-1-(1 << shift)
        for v in range(total//2+1):
            w = total-v
            x, y = v.bit_count(), w.bit_count()
            weight, remainder = divmod(m+x+y+1, 5)
            k, q = weight-x-1, weight-y-1-int(v == w)
            if not remainder and min(k, q) >= 0 and not k & q:
                high ^= 1
    f = u-1
    weight, remainder = divmod(m-1+f.bit_count(), 4)
    if not remainder and weight % 2:
        low = m-1-3*weight
        repeat = ((f & (f >> 1)).bit_count()+max(0, low-2)) % 2
    return first, second, overflow, high, repeat


def direct(m, u):
    """Generate odd indices by choosing their high one bits, then look up complements."""
    target = u << (m-3)
    factors = {}
    for weight in range(1, m//3+1):
        for positions in combinations(range(1, m+5-3*weight), weight-1):
            d = 1+sum(1 << j for j in positions)
            factors[d << (3*weight-3)] = d
    bits = [0]*5
    for s in range(1, target.bit_length(), 2):
        for degree, d in factors.items():
            rest = target-degree-(1 << s)
            if rest < degree or rest not in factors:
                continue
            partner = factors[rest]
            if rest == degree:
                bits[4] ^= ((d >> 1) & (d >> 2)).bit_count() % 2
            elif s > m-3:
                bits[3] ^= 1
            elif d.bit_count() != partner.bit_count():
                bits[0] ^= 1
            else:
                width = m-3*d.bit_count()
                carry = (d >> width) + (partner >> width) == u-2
                bits[1+carry] ^= 1
    return tuple(bits)


def interior(exponent):
    """Map an interior band to one of four small binary lengths and 120 residues."""
    n = exponent.bit_length()-1
    left = 1 << n
    middle = 5*left//4
    right = 2*left
    assert n >= 11 and min(exponent-left, abs(exponent-middle), right-exponent) >= 128
    anchor = 1 << (12+n%4)
    lower = (anchor if exponent < middle else 5*anchor//4) + 128
    return lower+(exponent-lower) % 120


if __name__ == "__main__":
    started = process_time()
    assert PERIOD ^ (PERIOD << 1) ^ (PERIOD << 4) == 1+(1 << 15)
    checked = 0
    for exponent in range(15, 24, 2):
        for label in LABELS:
            assert components(exponent, label) == direct(exponent, label)
            checked += 5
    print("Direct component checks", checked)
    for exponent in (27, 93, 332_192_807):
        tick = process_time()
        values = [components(exponent, label) for label in LABELS]
        print("Exponent, components, bits, CPU", exponent, values,
              [sum(row) % 2 for row in values], round(process_time()-tick, 6))
    for exponent in (5403, 9001, 17509, 56237, 332_192_807):
        reduced = interior(exponent)
        for label in LABELS:
            assert components(exponent, label) == components(reduced, label)
    print("Prize exponent representative", interior(332_192_807))
    print("CPU seconds", round(process_time()-started, 5))
