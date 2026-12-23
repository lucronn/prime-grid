"""Local radix-2^40 fold of a signed linear square with one extra top digit."""

from collections import Counter
from random import Random


R = 166_096_404
M = R//40
B = 2**40
H = B//2
U = 2**360-1
TAPS = 9
SPILL = TAPS+1
HALO = 3
MIN_M = 23


def value(row):
    result = 0
    for x in reversed(row):
        result = (result << 40)+x
    return result


def limbs(x, count):
    assert 0 <= x < B**count
    return [(x >> (40*j)) % B for j in range(count)]


def convolve(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def add(dst, start, src, factor):
    assert 0 <= start and start+len(src) <= len(dst)
    for i, x in enumerate(src):
        dst[start+i] += factor*x


def shorten(raw, m, block, shift):
    # Each output uses only this raw site and two predecessors. The three
    # windows can be extracted directly from the unshifted source limbs.
    row = [0]*(m+2)
    for j in range(m):
        x = raw[block*m+j] << shift
        row[j] += x % B
        row[j+1] += (x >> 40) % B
        row[j+2] += x >> 80
    assert max(map(abs, row)) < 3*B
    return row


def pieces(x):
    assert abs(x) < 2**90
    rest, lo = divmod(x+H, B)
    hi, mid = divmod(rest+H, B)
    assert abs(hi) <= 1024
    return lo-H, mid-H, hi


def diagonal(parts, j):
    return parts[j][0]+parts[j-1][1]+parts[j-2][2]


def emit(window):
    parts = [pieces(x) for x in window]
    previous = (diagonal(parts, 2)+H)//B
    assert abs(previous) <= 1
    return (diagonal(parts, 3)+H) % B-H+previous


def outgoing(tail):
    """Return K' and c with the exact outgoing K = 256 K' + c."""
    assert len(tail) == HALO+SPILL
    parts = [pieces(x) for x in tail]+[(0, 0, 0)]*2
    k = [diagonal(parts, j) for j in range(HALO, len(parts))]
    k[0] += (diagonal(parts, 2)+H)//B
    assert len(k) == 12 and max(map(abs, k)) <= B+1025
    c = (k[0]+128) % 256-128
    k[0] -= c
    # The low eight bits of the next coefficient belong to this one.
    quot = [x//256+(y % 256)*(B//256) for x, y in zip(k, k[1:]+[0])]
    assert max(map(abs, quot)) < 2*B
    assert 256*value(quot) == value(k)
    return quot, c


def corrected_rows(raw, m, u, factor):
    """Return the corrected coefficients, outgoing quotient and signed top."""
    if m < MIN_M or len(raw) != 4*m+1 or factor not in (1, 3, 6):
        raise ValueError("invalid fold geometry or factor")
    if not 0 < u < 2**360 or u % 6 != 3:
        raise ValueError("invalid multiplier")
    assert max(map(abs, raw)) < 2**96 and 0 <= raw[-1] < 2**15
    taps = limbs(u, TAPS)
    squared = limbs(u*u-1, 2*TAPS)
    w = shorten(raw, m, 0, 16)
    v = shorten(raw, m, 3, 8)
    n = 2*m
    y = [0]*(n+SPILL)
    add(y, 0, shorten(raw, m, 1, 12), factor)
    add(y, 0, shorten(raw, m, 3, 4), -factor)
    add(y, 0, convolve(w, taps), -factor)
    add(y, 0, taps, factor*raw[-1])
    add(y, m, shorten(raw, m, 2, 12), factor)
    add(y, m, w, -16*factor)
    add(y, m, convolve(v, taps), -factor)
    add(y, m, squared, 16*factor*raw[-1])

    # The last three sites and the spill are independent of both edits.
    quotient, top = outgoing(y[n-HALO:])
    add(y, 0, quotient, -1)
    add(y, m, convolve(quotient, taps), -16)
    assert outgoing(y[n-HALO:]) == (quotient, top)
    return y, quotient, top


def local_fold(raw, m, u, factor):
    y, quotient, top = corrected_rows(raw, m, u, factor)
    n = 2*m
    padded = [0]*HALO+y[:n]
    digits = [emit(padded[i:i+4]) for i in range(n)]
    assert all(-H-1 <= d <= H for d in digits)
    assert -128 <= top <= 127
    assert value(y) == value(digits)+(256*value(quotient)+top)*B**n
    return digits+[top]


def terminal(row, sign=-1):
    """Test for the scaled representation of sign, either -1 or +1."""
    assert sign in (-1, 1)
    j = len(row)//2-1
    return row[j] == sign*2**28 and all(d == 0 for i, d in enumerate(row) if i != j)


def verify(raw, m, u, f, stats):
    length = 16*B**m
    modulus = length*length+u*length+1
    out = local_fold(raw, m, u, f)
    assert (value(out)*length-f*16**4*value(raw)) % modulus == 0
    stats["nonzero top"] += out[-1] != 0
    stats["negative top"] += out[-1] < 0
    return out


def boundaries(stats):
    # Force K = 37B + z for every residue z mod 256. Omitting the
    # neighboring low bits in the division now loses 37B/256.
    m = MIN_M
    raw = [0]*(4*m+1)
    for z in range(256):
        raw[3*m-1] = (37*B+z)*(B//4096)
        out = verify(raw, m, U, 1, stats)
        assert out[-1] == (z+128) % 256-128
        stats["forced residues"] += 1
    raw[3*m-1] = H//4096
    out = verify(raw, m, U, 1, stats)
    assert out[-2:] == [-H, 1]
    for sign in (-1, 1):
        row = [0]*(2*m+1)
        row[m-1] = sign*2**28
        assert terminal(row, sign) and not terminal(row, -sign)
        for i in range(len(row)):
            row[i] += 1
            assert not terminal(row, sign)
            row[i] -= 1
            stats["terminal faults"] += 1


def replay():
    assert R == 40*M+4 and 2*M+1 == 8_304_821 and 4*M+1 < 2**24
    assert MIN_M >= 12+TAPS-1+HALO
    assert 6*(2*TAPS*3*B**2+19*3*B+17*2**15*B)+16*TAPS*2*B**2+2*B < 2**90
    rng = Random(166096440)
    stats = Counter()
    boundaries(stats)
    for m in (MIN_M, 41, 65):
        for u in (3, 3+6*rng.randrange(2**357), U):
            for f in (1, 3, 6):
                for top in (-129, 0, 128):
                    row = [rng.randrange(-H-1, H+1) for _ in range(2*m)]+[top]
                    row[:4] = [-H-1, H, H, -H-1]
                    raw = convolve(row, row)
                    assert value(raw) == value(row)**2
                    verify(raw, m, u, f, stats)
                    stats["squares"] += 1
                raw = [rng.randrange(1-2**96, 2**96) for _ in range(4*m)]+[129**2]
                raw[m-1], raw[4*m-1] = 1-2**96, 2**96-1
                verify(raw, m, u, f, stats)
                stats["stress"] += 1

            length = 16*B**m
            scale = length//16**4
            modulus = length**2+u*length+1
            for base in (3, 6):
                x = base
                row = [0]*(2*m+1)
                row[m-1] = base*2**28
                for bit in "011101001011":
                    f = base if bit == "1" else 1
                    row = local_fold(convolve(row, row), m, u, f)
                    x = f*x*x % modulus
                    assert (value(row)-x*scale) % modulus == 0
                    for sign in (-1, 1):
                        assert terminal(row, sign) == (x == sign % modulus)
                    stats["chain steps"] += 1
    print("16M signed local fold", dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    replay()
