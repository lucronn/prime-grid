"""Check the common tail and the exceptional pole of the normalized circle word."""

from math import isqrt


def mul(a, b):
    product = 0
    while b:
        if b & 1:
            product ^= a
        a <<= 1
        if a & 256:
            a ^= 0x11b
        b >>= 1
    return product


def powers(point, top):
    values = [1]
    for _ in range(top):
        values.append(mul(point, values[-1]))
    return values


def evaluate(mask, values):
    total = 0
    for j, value in enumerate(values):
        if mask >> j & 1:
            total ^= value
    return total


def leading_mask(j):
    n = 1+4**j
    first = 0
    for k in range(2, j+1):
        for y in range(1, (1 << (j-k))+1, 2):
            residual = n-(y*y << (2*k))
            if isqrt(residual)**2 == residual:
                first ^= 1 << k

    second = 0
    for a in range(2, (1 << j)+1, 2):
        if isqrt(n-a*a)**2 == n-a*a:
            second ^= a & -a
    assert first == second and first.bit_length() == j+1
    return first


def check_poles():
    for j in range(3, 10):
        g = 4**(j-1)
        orders = [None]*g
        for m in range(1, 2*g, 2):
            pole, residue = divmod((m*m-1)//8, g)
            assert orders[residue] is None
            orders[residue] = pole
        assert orders[g//2] == g//2-1
        assert max(value for i, value in enumerate(orders) if i != g//2) == g//2-2
        assert sum(orders) == (g-1)*(g-2)//6
        mask = leading_mask(j)
        print("j, conjugates, peak, leading mask", j, g, max(orders), hex(mask))
        if j <= 5:
            roots = [a for a in range(256) if not evaluate(mask, powers(a, j))]
            assert 0 in roots and len(roots) <= j
            print("Byte roots", roots)


def clipped_leaders():
    tests = 0
    first = None
    for j in range(3, 16):
        terms = leading_mask(j)
        for clip in range(2, j+1):
            active = min(clip+1, j)
            folded = 0
            for k in range(2, j+1):
                if terms >> k & 1:
                    assert k == j or 2*k-1 <= j
                    folded ^= 1 << min(k, clip+1)
            if j <= 2*clip:
                assert folded.bit_length() == active+1
                tests += 1
            elif j == 2*clip+1 and folded.bit_length() <= active and first is None:
                first = (clip, j, hex(terms), hex(folded))
    print("Clipped leaders checked, first loss outside", tests, first)


def circulants():
    checked = 0
    for length in (2, 4, 8):
        mask = (1 << length)-1
        for word in range(1 << length):
            row = word
            basis = {}
            for _ in range(length):
                reduced = row
                while reduced and reduced.bit_length() in basis:
                    reduced ^= basis[reduced.bit_length()]
                if reduced:
                    basis[reduced.bit_length()] = reduced
                row = ((row << 1) & mask) | (row >> (length-1))
            assert (len(basis) == length) == bool(word.bit_count() % 2)
            checked += 1
    print("Circulant ranks", checked)


def check_tail():
    limit = 32_769
    clip = 6
    odds = [x*x for x in range(1, isqrt(limit)+1, 2)]
    comparisons = controls = 0
    for j in (3, 4, 5):
        g = 4**(j-1)
        for point in (1, 2, 3):
            values = powers(point, clip+1)
            direct = bytearray(limit+1)
            common = bytearray(limit+1)
            for x in odds:
                for y in range(1, (isqrt(limit-x) >> (j+1))+1):
                    k = j+1+(y & -y).bit_length()-1
                    direct[x+(y*y << (2*j+2))] ^= values[min(k, clip+1)]
            for k in range(j+1, clip+2):
                # The pooled last term uses every positive square.
                stride = 1 if k == clip+1 else 2
                for y in range(1, (isqrt(limit) >> k)+1, stride):
                    offset = y*y << (2*k)
                    for x in odds:
                        if offset+x > limit:
                            break
                        if x % (8*g) == 1:
                            common[x+offset] ^= values[k]
            assert direct[1::8*g] == common[1::8*g]
            comparisons += len(common[1::8*g])
            # At 4g+1 the top term requires x=1 in the odd-square series.
            witness = 4*g+1
            actual = wrong = 0
            for x in odds:
                if x > witness:
                    break
                if x+4*g == witness:
                    actual ^= values[j]
                    if x % (8*g) == witness:
                        wrong ^= values[j]
            assert actual != wrong
            controls += 1
    print("Tail comparisons, wrong-tail controls", comparisons, controls)


def physical():
    top = 55_532_140
    h = 48 << 21
    assert top < h <= 2*top
    total = 1+(top-1)*(top-2)//2
    assert total*10_000 < 1 << 64
    for j in (top, h-1, h):
        count = total+(j-top)*(top-1)
        print("j, r, log2 relative rank, union numerator and risk",
              j, 2*j-1, 2*j-3, count, count/2**64)
    print("Last depth alone", (top+1)/2**64)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    assert all(len({mul(a, b) for b in range(256)}) == 256 for a in range(1, 256))
    check_poles()
    clipped_leaders()
    circulants()
    check_tail()
    physical()
