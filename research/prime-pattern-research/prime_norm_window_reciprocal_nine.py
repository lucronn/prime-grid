"""Check the scalar Metal tables against exact packed cyclic squares."""

from pathlib import Path
from random import Random
import re

from mersenne_radix_five import Pair, root, transform


def tables(bits, radix):
    def branch(file):
        source = Path(__file__).with_name(f"mersenne_radix_{file}.metal").read_text()
        return source.split(f"if RADIX == {radix}", 1)[1].split("\n#", 1)[0]

    def values(source, name):
        data = source.split(f" {name}[RADIX] = {{", 1)[1].split("}", 1)[0]
        return [int(x) for x in re.findall(r"\d+", data)]

    p = (1 << bits) - 1
    middle = branch("middle" if bits == 31 else "middle61")
    powers = values(branch("tail") if bits == 31 else middle, "odd_roots")
    even = values(middle, "symmetric_roots")
    odd = values(middle, "antisymmetric_roots")
    inverse = int(re.search(r"middle_inverse = (\d+)", middle)[1])
    w = pow(5 if radix == 9 else 3, (p-1)//radix, p)
    assert powers == [pow(w, j, p) for j in range(radix)]
    assert len(set(powers)) == radix and inverse*radix % p == 1
    assert even == [(x + powers[-j])*pow(2, -1, p) % p for j, x in enumerate(powers)]
    assert odd == [(x - powers[-j])*pow(2, -1, p) % p for j, x in enumerate(powers)]
    return powers, even, odd, inverse


def packed_square(bits, radix, length, digits):
    p = (1 << bits) - 1
    powers, even, odd, inverse = tables(bits, radix)
    one = Pair(1, 0, p)
    w = root(p, length)

    def mix(x, reverse=False):
        out = [sum(x[1:], x[0])] * radix
        for k in range(1, radix//2 + 1):
            a, b = x[0], Pair(0, 0, p)
            for j in range(1, radix//2 + 1):
                m = k*j % radix
                a += (x[j] + x[-j])*even[m]
                b += (x[j] - x[-j])*odd[m]
            out[k], out[-k] = (a-b, a+b) if reverse else (a+b, a-b)
        return out

    size = 2*radix*length
    assert len(digits) == size
    rows = [[None]*length for _ in range(radix)]
    for j in range(size//2):
        rows[j % radix][j % length] = Pair(digits[2*j], digits[2*j+1], p)
    columns = [mix(x) for x in zip(*(transform(row, w) for row in rows))]
    scale = inverse*pow(4*length, -1, p) % p
    for k in range(length):
        squares = []
        for j, x in enumerate(columns[k]):
            diff = x - columns[-k][j].conjugate()
            phase = w.power(k)*powers[j]
            squares.append((x*x*4 - (one+phase)*diff*diff)*scale)
        for j, x in enumerate(mix(squares, True)):
            rows[j][k] = x
    actual = [transform(row, w.conjugate()) for row in rows]
    output = []
    for j in range(size//2):
        pair = actual[j % radix][j % length]
        output.extend((pair.a, pair.b))
    return output


def replay(bits, radix, length):
    p = (1 << bits)-1
    rng = Random(p + length)
    size = 2*radix*length
    digits = [rng.randrange(p) for _ in range(size)]
    expected = [sum(x*digits[i-j] for j, x in enumerate(digits)) % p for i in range(size)]
    assert packed_square(bits, radix, length, digits) == expected


def check_chains():
    from prime_norm_window_reciprocal_local import B, H, Q, U, local_fold, phase, shifted

    def lift(a, b, parity):
        # The same Mersenne rotation and 32/64-bit split used by the kernel.
        diff = (b-a) % phase.P61
        v = (diff+(((diff << 31) & phase.P61) | (diff >> 30))) % phase.P61
        if (a ^ v ^ parity) & 1:
            v -= phase.P61
        low = ((v & 1) << 31)+a-v
        high = (v >> 1)+(low >> 32)
        return (high << 32)+(low & 0xffffffff)

    for x in (-Q+1, -Q//2, -2**64, -1, 0, 1, 2**64, Q//2, Q-1):
        assert lift(x % phase.P31, x % phase.P61, x & 1) == x
    rng = Random(360002079)
    cases = coefficients = 0
    for m, u in ((121, U), (137, 3+6*(1 << 356))):
        length = B**m
        modulus = length**2+u*length+1
        inv = pow(length, -1, modulus)
        for first in range(6):
            row = [rng.randrange(-H-1, H+1) for _ in range(2*m)]
            row[0], row[-1] = -H-1, H
            x = phase.value(row)
            s = first
            for factor in (1, 3, 6):
                z = shifted(row, s)
                padded = z+[0]*(18*32-len(z))
                a, b = [packed_square(bits, 9, 32, padded) for bits in (31, 61)]
                size = 4*m+1
                assert not any(a[size:]) and not any(b[size:])
                raw = [lift(a[k], b[k], 0 if k & 1 else z[k//2] & 1) for k in range(size)]
                assert raw == phase.convolve(z, z)
                row, _ = local_fold(raw, m, u, factor, s, tile=128)
                x = x*x*factor*inv % modulus
                assert phase.value(row) % modulus == x
                scores = phase.histogram(row+[0])
                s = min(range(6), key=scores.__getitem__)
                assert scores[s]*phase.N < Q*(2*m+1)
                cases += 1
                coefficients += size
    print("full miniature two-field steps and exact coefficients", cases, coefficients)


if __name__ == "__main__":
    import sys

    for bits in (31, 61):
        for radix in (9, 11):
            for length in (2, 4, 8, 16):
                replay(bits, radix, length)
            print("verified scalar tables and four cyclic squares", bits, radix)
    if "--chains" in sys.argv:
        check_chains()
