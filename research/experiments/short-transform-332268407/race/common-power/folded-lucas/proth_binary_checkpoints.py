"""Small exact controls and integer bounds for the binary checkpoint argument."""
from math import lcm, prod

from flint import fmpz, fmpz_poly

from proth_binary_aligned import odd_lcm


def bounds():
    m, k = 125_000_000, 41_096_440
    b = m - 2
    entropy = 12_246_000
    for n in (61, 1000):
        assert odd_lcm(n) == lcm(*range(1, n + 1, 2))
    stride_bits = (64090 * odd_lcm(10_000_000)**2).bit_length()
    assert stride_bits == 28_849_657 and stride_bits + entropy == k - 783
    assert 2*k+2 < b
    assert b+k > 784
    assert ((1 << 783) + 1)**2 + (1 << 783) < 2**1567
    states = 2*(b+k)+1
    assert states == 332_192_877 and states < 2**29
    lower = 2*(b+k+1)-58
    assert lower == 332_192_820 and lower > 2**28
    print("Stride bits, free bits, prefixes:", stride_bits, entropy, states)

    degree = 15_000_000
    points = range(2, 163, 4)
    assert len(points) == 41 and 1+points[-1]**2 <= 10_000_000
    assert 162**45 < 2**331 and 3*degree == 45*1_000_000
    assert 331*1_000_000 + 3*65 + 2 < lower
    coefficient = 3*(degree+1)**2 * 2**192
    assert coefficient < 2**242 < 2**243 < prod(points)
    assert degree < 2**24 and 2**24 > 64
    print("Determinant coefficient bits, product bits:", coefficient.bit_length(),
          prod(points).bit_length())

    # Strict inequalities for the four prefix cases, including u=0.
    threshold = m-67
    assert max(2*k+131, b-k-1+64, k+66, k+130, b-500+64) < threshold
    assert k+66 < b
    assert 3*130+3 == 393 and 500-393 > 99
    assert 98+65 == 163 < 500
    assert 2**97+65+2**65 < 2**98
    assert 23_437 * 4 * 64 == 5_999_872 < 6_000_000
    assert 23_437 < 2**15 and 2*200_000_000+1 < 2**29
    assert 15+64+(m-1+29)*2**64 < 2**92
    # Divide the Hadamard estimate by 2^r before bounding its terms.
    assert 2**98 < 2**500
    assert 2**65*(2**98 + 1 + 2**65) < 2**164
    last_skip = 122_500
    assert (4**(last_skip+1)-4**500)//3 < 2**245_001
    pairs = 2*6_000_000 + 24+29+65 + (164-28) + 245_001 - entropy
    leading = 6_000_000 + 24+29+97-28 - entropy
    assert leading < pairs == -745
    windows = (states+last_skip)//(last_skip+1)
    expensive = states - 500*windows
    assert windows == 2712 and expensive == 330_836_877
    volume = expensive * 6_000_000**2 // 8
    yearly = 10**12 * 31_557_600
    assert 100*volume > 4717*yearly
    print("Union exponents, large positions, uniform-write years:", pairs, leading,
          expensive, round(volume/yearly, 5))


def prefix_checks():
    # Smaller analogue with D<2^4 in place of 2^65 and r>=8 in place of 500.
    m, k = 52, 10
    b = m-2
    counts = [0]*4
    maximum = 0
    for x in (1025, 1033, 1111, 1245, 2047):
        exponent = (x << b) * (1 + (x << b))
        for t in range(8, exponent.bit_length()):
            prefix = exponent >> t
            if t >= 2*b:
                case, expected = 0, x*x >> (t-2*b)
            elif t > b+k:
                case, expected = 1, x*x << (2*b-t)
            elif t >= b:
                case, expected = 2, (x*x << (2*b-t)) + (x >> (t-b))
            else:
                case, expected = 3, (x << (b-t)) * (1 + (x << b))
            assert prefix == expected
            for degree in range(1, 16):
                for u in range(-degree, 1):
                    value = degree*prefix-u
                    valuation = (value & -value).bit_length()-1
                    assert 0 <= valuation < m-6
                    maximum = max(maximum, valuation)
                    counts[case] += 1
    assert all(counts) and maximum == 45
    print("Scaled prefix cases and maximum valuation:", counts, maximum)


def gaussian_norm(real, imag, r, multiplier, target, denominator):
    """Independent resultant for a quadratic whose two roots are conjugate."""
    for _ in range(r):
        real, imag = real*real-imag*imag, 2*real*imag
        denominator *= denominator
    return (multiplier*real-target*denominator)**2 + (multiplier*imag)**2


def resultant_checks():
    variable = fmpz_poly([0, 1])
    primes = prefixes = checks = 0
    for m in range(8, 18):
        scale = 1 << (m-1)
        for x in range(1, 65, 2):
            w = 1 + (x << (m-2))
            exponent = w*(w-1)
            for s in range(1, 14, 2):
                divisor = 1 + 4*s*s
                if w % divisor or x*x+divisor >= scale:
                    continue
                p = 1 + 4*exponent//divisor
                if not fmpz(p).is_prime():
                    continue
                primes += 1
                i = (2*w-1)*pow(2*s, -1, p) % p
                assert (i*i+1) % p == 0 and (2*s*i-1-scale*x) % p == 0
                residues = {}
                value = 1
                for t in reversed(range(exponent.bit_length())):
                    prefix = exponent >> t
                    value = value*value*(1 << (prefix & 1)) % p
                    assert value == pow(2, prefix, p)
                    residues[t] = value
                    prefixes += 1
                assert residues[0] == p-1 and (residues[1]**2+1) % p == 0
                # A genuine zero resultant at the final one-bit gap.
                final = variable**2 - (residues[0]-p)
                assert final(residues[1]) % p == 0
                assert (variable**2+1).resultant(final) == 0
                for t, value in residues.items():
                    c = value-x
                    poly = (scale*(variable-c)+1)**2 + 4*s*s
                    assert poly(value) % p == 0
                    for r in range(1, min(t, 4)+1):
                        a = (exponent >> (t-r)) % (1 << r)
                        multiplier = 1 << a
                        target = residues[t-r]
                        transformed = multiplier * variable**(1 << r) - target
                        assert transformed(value) % p == 0
                        result = poly.resultant(transformed)
                        norm = gaussian_norm(scale*c-1, 2*s, r, multiplier, target, scale)
                        assert result == norm and result != 0 and result % p == 0
                        checks += 1
    assert primes == 15
    print("FLINT primes, checked prefixes, matched resultants:", primes, prefixes, checks)


if __name__ == "__main__":
    bounds()
    prefix_checks()
    resultant_checks()
