"""Parity of traces with exact class order, using odd-degree norm lifts."""
from hashlib import sha256
from math import isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_sphere_order import DEGREE, form_bound, trace
from grid_sphere_sections import TARGET, normalized, reduced, residues, transform
from grid_translate_family import E, R


def lift(x, d, k, modulus):
    """Trace of beta^k for trace x and norm 2^d, oriented to 1 mod 4."""
    q = pow(2, d, modulus)
    left, right, norm = 2, x, 1
    for bit in bin(k)[2:]:
        middle = (left*right-x*norm) % modulus
        if bit == "0":
            left, right = (left*left-2*norm) % modulus, middle
            norm = norm**2 % modulus
        else:
            left, right = middle, (right*right-2*q*norm) % modulus
            norm = norm**2*q % modulus
    return left if left % 4 == 1 else -left % modulus


def smaller_sphere(d):
    """All odd prime-times-square inputs, retaining zero-parity cases too."""
    total = 1 << (d+2)
    found = {}
    for z in range(1, isqrt(total)+1, 2):
        if z % 3 == 0:
            continue
        factors = fmpz(total-z*z).factor()
        odd = [(int(p), e) for p, e in factors if e % 2]
        if len(odd) != 1:
            continue
        p, power = odd[0]
        assert p % 24 == 7 and p not in found
        found[p] = (z if z % 4 == 1 else -z, power % 4 == 1)
    return found


def primitive(degree, h, support):
    """Odd Moebius coefficients select the necessary lower-degree spectra."""
    modulus = 1 << h
    out = np.zeros(modulus//4, np.uint8)
    for d, row in support.items():
        k, rem = divmod(degree, d)
        if rem or not fmpz(k).moebius_mu():
            continue
        for x in row:
            z = lift(x, d, k, modulus)
            out[(z-1)//4] ^= 1
    return out


def small():
    spectra = {}
    seen = set()
    lifts = checks = nontrivial = 0
    for n in range(1, 28, 2):
        if any(p % 24 == 7 for p, _ in fmpz(n).factor()):
            continue
        spectra[n] = smaller_sphere(n)
        for d, row in spectra.items():
            if d == n or n % d:
                continue
            for p, (x, hit) in row.items():
                z, lifted = spectra[n][p]
                assert lifted == hit and z % (1 << 20) == lift(x, d, n//d, 1 << 20)
                lifts += 1
        support = {d: [x for x, hit in row.values() if hit] for d, row in spectra.items()}
        # The first norm exponent at which p occurs gives its class order.
        new = [z for p, (z, hit) in spectra[n].items() if p not in seen and hit]
        seen.update(spectra[n])
        nontrivial += len(new)
        for h in range(3, 10):
            values = np.zeros(1 << (h-2), np.uint8)
            for z in new:
                values[(z-1)//4 % len(values)] ^= 1
            assert np.array_equal(values, primitive(n, h, support))
            checks += 1
    print("Lift checks, primitive marks, residue tables", lifts, nontrivial, checks)


def packed_hash(values):
    return sha256(np.packbits(values, bitorder="little")).hexdigest()


def stabilizer(points):
    return [(a, b) for a in range(1, 16, 2) for b in range(16)
            if {(a*x+b) % 16 for x in points} == points]


def raw_slice(depth, row):
    """First moment of t on z=1+8192t, with every order included."""
    block = 2048
    first, shift = divmod(TARGET, block)
    width = block-shift
    moments = normalized(depth, row)
    weight = (moments & ((1 << width)-1)).bit_count()
    assert (first, width) == (81101, 477) and weight % 2 == 1
    assert first.bit_count() == (first+1).bit_count() == 10
    print("Raw order, width, weight, changed bit positions", first, width, weight,
          [i for i in range(first.bit_length()) if first >> i & 1])


def slice_controls():
    """Check the decimation and reflection on actual smaller raw spectra."""
    size = 1024
    cases = 0
    for depth, row in residues(size, range(1, 64)):
        moments = transform(row)
        for low in range(1, 5):
            stride = 1 << low
            block = row[::stride]
            shortened = transform(block)
            assert np.array_equal(shortened, np.bitwise_xor.reduce(
                moments.reshape(-1, stride), axis=1))
            indices = np.flatnonzero(shortened)
            if not len(indices) or indices[0] % 2 == 0 or indices[0]+1 >= len(block)//2:
                continue
            first = int(indices[0])
            reflected = transform(block ^ np.roll(block[::-1], 1))
            assert np.flatnonzero(reflected)[0] == first+1
            half = len(block)//2
            unequal = block[:half] ^ block[half:]
            assert int(unequal.sum()) >= 2**first.bit_count()
            cases += 1
    assert cases > 0
    print("Scaled reflection and opposite-pair tests", cases)


def prize():
    prime_factors = (11, 2389, 12641)
    assert DEGREE == E-2 == 11*2389*12641
    assert all(fmpz(p).is_prime() and p % 24 != 7 for p in prime_factors)
    divisors = [1]
    for p in prime_factors:
        divisors.extend([p*d for d in divisors])
    active = [d for d in divisors if (d-1)//2 < 2048]
    assert active == [1, 11, 2389]
    support = {}
    for d in active[:2]:
        support[d] = [x for x, hit in smaller_sphere(d).values() if hit]
    assert len(support[11]) == 14 and support[1] == [1]
    for d in (1, 11):
        t = trace(DEGREE//d, 1 << d, 8192)
        assert lift(1, d, DEGREE//d, 8192) == (t if t % 4 == 1 else -t % 8192)

    # One transfer supplies the reduced raw moments and the highest active degree.
    short = reduced(TARGET, 512)
    assert short == 547
    data = residues(2048, [short, (2389-1)//2])
    raw_slice(*next(data))
    depth, raw = next(data)
    assert depth == 1194 and int(raw.sum()) == 1024
    moments = transform(raw)
    assert not moments[:depth].any() and moments[depth] == 1
    assert packed_hash(raw) == "7ac09f521239dfc37657c85fc334cff437d58515c618e9f237672f9f8e9f5152"
    support[2389] = [1+4*int(i) for i in np.flatnonzero(raw)]
    row = primitive(DEGREE, 13, support)
    assert int(row.sum()) == 1027 and row[0] == row[1024] == 1
    assert packed_hash(row) == "9780ebf78bdc1a717ddaee263201be25170d02f212964555651d62c2f64bda5d"
    assert form_bound(isqrt((1 << 53)//3)) < DEGREE
    print("Order-D odd groups at modulus 8192", int(row.sum()), packed_hash(row))
    print("Counts by v2(z-1) from 2 to 12, then at least 13",
          [int(row[1 << i::2 << i].sum()) for i in range(11)]+[int(row[0])])

    folded = row[:1024] ^ row[1024:]
    assert np.array_equal(folded, primitive(DEGREE, 12, {d: support[d] for d in (1, 11)}))
    assert np.flatnonzero(folded).tolist() == [
        58, 69, 75, 129, 155, 252, 285, 336, 512, 604, 655, 686, 993]
    assert np.array_equal(raw[:1024], raw[1024:])
    coarse = np.bitwise_xor.reduce(row.reshape(-1, 16), axis=0)
    offsets = set(map(int, np.flatnonzero(coarse)))
    logs = {i for i in range(16) if (pow(5, i, 64)-1)//4 in offsets}
    assert offsets == {5, 10, 13, 14, 15}
    assert logs == {3, 5, 10, 13, 14}
    assert stabilizer(offsets) == stabilizer(logs) == [(1, 0)]
    assert R+2-13 == 166_096_382
    print("Offset and log supports mod 16", sorted(offsets), sorted(logs))
    print("Log2 of the target-slice translation rank", R+2-13)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    small()
    slice_controls()
    prize()
    print("CPU seconds", round(process_time()-started, 3))
