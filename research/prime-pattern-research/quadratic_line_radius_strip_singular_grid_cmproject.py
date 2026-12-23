"""Single-bit cost of moving the common prefix up to the last parent."""

from collections import Counter
from math import ceil, isqrt, log

from quadratic_line_radius_strip_singular_grid_cmdyadic import delta, multiply, positions
from quadratic_line_radius_strip_singular_grid_cmratio import small_masks
from quadratic_line_radius_strip_singular_grid_cmsection import mark, product


def section(word, stride, limit):
    return sum(((word >> i) & 1) << (i//stride) for i in range(0, limit+1, stride))


def inverse(sparse, limit):
    assert sparse & 1
    mask = (1 << (limit+1))-1
    result = 1
    power = 1
    while power <= limit:
        factor = sum(1 << (power*i) for i in positions(sparse) if power*i <= limit)
        result = multiply(factor, result, mask)
        power *= 2
    return result


def projected_streams(common, q, b, width, target):
    """Collect same index progressions before multiplying by the relative masks."""
    stride = 4*q
    mask = (1 << (target//stride+1))-1
    low = [section(common << shift, stride, target) for shift in range(stride)]
    streams = {}
    for sign in (-1, 1):
        base = 2*q+sign*b
        row = [0]*width
        for n in range(1, target//base+1):
            carry, residue = divmod(base*n, stride)
            sample = (low[residue] << carry) & mask
            i = 0
            while sample:
                row[i % width] ^= sample
                sample = (sample << n) & mask
                i += 1
        streams[sign] = row
    return low[0], streams


def paired(central, streams, masks, address, bound, reflect=True):
    width = len(masks)
    a = min(address, width-address)
    total = 0
    for j in range(width//2):
        if j >= a:
            total ^= multiply(masks[j], central, bound)
    for sign, row in streams.items():
        shift = sign*address if reflect else address
        for i, word in enumerate(row):
            total ^= multiply(masks[(i-shift) % width], word, bound)
    return total


def cases(q, r, stats):
    target = q*4**r
    stride = 4*q
    length = target//stride+1
    mask = (1 << (target+1))-1
    limit = q*target
    coeffs = product(delta(limit) ^ delta(limit, 5), 2*limit, limit)
    packed = coeffs.to_bytes((limit+8)//8, "little")
    for residue in range(1, 4*q, 4):
        b = residue if residue < 2*q else residue-4*q
        c = (b*b-1)//8
        common_input = 0
        for i in range(0, limit+1, q):
            if i >= c:
                common_input |= ((packed[(i-c)//8] >> ((i-c) % 8)) & 1) << (i//q)
        shifts = {}
        denominator = 0
        for z in range(-(1 << r), (1 << r)+1):
            exponent = 2*q*z*z+b*z
            if exponent > target:
                continue
            denominator ^= 1 << exponent
            label = 8*limit-(b+4*q*z)**2
            truth = label > 0 and label % 5 in (2, 3) and mark(label)
            shifts[z] = exponent, truth
        common = multiply(denominator, common_input, mask)
        inv = inverse(denominator, target)
        for h in range(1, r+1):
            width = 1 << h
            masks = small_masks(width, length)
            central, streams = projected_streams(common, q, b, width, target)
            for a in range(width):
                numerator = bit = 0
                for z, (i, truth) in shifts.items():
                    if z % width == a:
                        numerator ^= 1 << i
                        bit ^= truth
                ratio = multiply(numerator, inv, mask)
                direct = multiply(numerator, common_input, mask)
                result = paired(central, streams, masks, a, (1 << length)-1)
                assert result == section(direct, stride, target)
                assert (result >> (length-1)) == bit
                assert sum(common >> (target-i) & 1 for i in positions(ratio)) % 2 == bit
                wrong = paired(central, streams, masks, a, (1 << length)-1, False)
                stats["wrong reflection"] += result != wrong
                stats["odd"] += bit
                stats["groups"] += 1
                stats["negative b"] += b < 0
                stats["bits"] += length
                if width == 2:
                    period = (target//(2*q+b))+(target//(2*q-b))
                    injective = period < 4*q
                    expected = int(a == 0)
                    for sign in (-1, 1):
                        base = 2*q+sign*b
                        expected += sum(target//d for d in range(base, target+1, 4*q))
                    if injective:
                        assert ratio.bit_count() == expected
                    stats["injective pairs"] += injective
                    stats["collision losses"] += ratio.bit_count() < expected


def rectangle():
    for h in range(2, 8):
        width = 1 << h
        rows = small_masks(width, 1 << 14)
        weight = min(word.bit_count() for word in rows)
        if h == 2:
            squares = 0
            for j in range(1, 128):
                squares ^= 1 << (j*j)
                if 2*j*j < 1 << 14:
                    squares ^= 1 << (2*j*j)
            assert rows == [squares ^ 1, squares, squares, squares ^ 1]
        else:
            assert weight >= 4096
        print("H, minimum weight through 16383", h, weight)


def sparse_offsets():
    """Use fully sparse powers where the two signs are guaranteed disjoint."""
    checks = 0
    for r in (3, 4, 5):
        q = 1 << (2*r+4)
        bound = 1 << (2*r-1)
        limit = 2*q*bound
        for b in (1, -3, q+1, 1-q, 3*q//2+1, 1-3*q//2):
            for h in range(1, r+1):
                width = 1 << h
                masks = small_masks(width, bound//2+1)
                for a in range(width):
                    residues = set()
                    weight = 0
                    for sign in (-1, 1):
                        base = 2*q+sign*b
                        for n in range(1, limit//base+1):
                            max_power = (limit-base*n)//(4*q)
                            block = 0
                            for i in range(max_power//n+1):
                                block ^= masks[(i-sign*a) % width] << (n*i)
                            block &= (1 << (max_power+1))-1
                            residue = base*n % (4*q)
                            assert residue not in residues
                            residues.add(residue)
                            weight += block.bit_count()
                            if bound//8 <= n < 3*bound//8:
                                assert base*n+4*q*(bound//8-1) < limit
                                low = (1 << (bound//8))-1
                                assert block & low == masks[(-sign*a) % width] & low
                                checks += 1
                    if width == 2:
                        expected = sum(limit//(2*q*u+sign*b)
                                       for u in range(1, 2*bound+1, 2) for sign in (-1, 1))
                        assert weight == expected
    print("Sparse rectangle checks", checks)


def price():
    for lag in (20, 21, 22):
        bound = 1 << (2*lag+7)
        theta = 2.0**(lag-66)
        central = 1+bound*(log(2*bound)+2*0.577215664901533-1)
        error = ceil(48*isqrt(bound)+100+8*bound*theta)
        traffic = 8.8789*86400*320e9*8
        print("Lag, estimate, error, bits per input, required rate/s", lag,
              round(central), error, round(traffic/(central+error), 4),
              round((central+error)/(8.8789*86400)))


if __name__ == "__main__":
    for window in ((1, 2, 3), (4, 5)):
        counts = Counter()
        for s in window:
            for r in (2, 3, 4):
                cases(1 << s, r, counts)
        print("Levels", window, dict(counts))
    rectangle()
    sparse_offsets()
    price()
