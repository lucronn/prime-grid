"""Certify height inequalities. Exercise the two divisibility arguments via CRT."""
from fractions import Fraction
import json
from math import comb, factorial, gcd, prod
from pathlib import Path
from random import Random
import sys
from time import perf_counter, process_time

from flint import fmpz, fmpz_mat

from root_lookup import prime_population


M = 332_192_808


def bounds():
    assert 8*M + 1146 < 9*M
    shifts = []
    for bits in (128, 3_600_000):
        height = 23*(31*7 + 2*bits) + factorial(23).bit_length()
        # Each of the 24 terms has at most two factors of size 2^(2m+287).
        norm_extra = 2*(height + 5 + 2*287)
        discriminant = 2*height + 135
        assert norm_extra < M and discriminant < M
        shifts.append(dict(offset_bits=bits, minor_bits=height,
                           norm_bits_over_22m=norm_extra, discriminant_bits=discriminant,
                           per_sign_limit=22))
    assert sum(i//2 for i in range(11)) == 25
    assert comb(11, 2)*(4*M+445) < 9*25*M
    assert 1285 < M
    assert prime_population() - 2*(M+31) > 2**120
    # First nine anchors, ten possible ratios, all remaining challenges independent.
    independent = []
    for t in (35, 36):
        upper = Fraction(10 * 2**(24*t+257*9), factorial(t)*2**(120*(t-9)))
        exponent = upper.denominator.bit_length()-upper.numerator.bit_length()
        if upper * 2**exponent >= 1:
            exponent -= 1
        assert Fraction(1, 2**(exponent+1)) <= upper < Fraction(1, 2**exponent)
        independent.append(dict(matches=t, probability_below_two_to_minus=exponent))
    return dict(common=shifts, independent=independent, anchors=9, ratio_limit=10)


def control_primes(d, count):
    k = 5
    data = []
    while len(data) < count:
        n = (k << 32)-1
        if fmpz(n).is_prime() and pow(d, (n-1)//2, n) == 1:
            root = pow(d, (n+1)//4, n)
            assert (root*root-d) % n == 0
            data.append((k, n, root))
        k += 6
    return data


def combine(residues):
    value, modulus = 0, 1
    for r, n in residues:
        assert gcd(modulus, n) == 1
        value += modulus * ((r-value)*pow(modulus, -1, n) % n)
        modulus *= n
        assert 0 <= value < modulus
    return value, modulus


def interpolation_control(d, structured):
    q = 1 << 32
    D = 1 << 48
    rng = Random(17)
    points = []
    for k, n, r in control_primes(d, 23):
        u, v = (k+1, k+2) if structured else (rng.randint(-511, 511), rng.randint(1, 511))
        points.append((k, n, r, u, v))
    residues = [(D*(r-u*pow(v, -1, n)), n) for k, n, r, u, v in points]
    P, modulus = combine(residues)
    assert P > 2**(2*32+222)
    # Columns are ordered C_0..C_7, B_0..B_7, A_0..A_7.
    mat = fmpz_mat([[w*k**j for w in (v*v, u*v, u*u) for j in range(8)]
                    for k, n, r, u, v in points])
    nullspace, dimension = mat.nullspace()
    assert dimension == 24-mat.rank() and dimension >= 1
    assert (dimension > 1) == structured
    assert not any((mat*nullspace).entries())
    C, B, A = [[int(nullspace[z+j, 0]) for j in range(8)] for z in (0, 8, 16)]
    assert any(A+B+C)
    c, b, a = [sum(f[j]*q**(7-j) for j in range(8)) for f in (C, B, A)]
    real = a*(d*D*D + P*P) - b*D*P + c*D*D
    imag = b*D*D - 2*a*D*P
    for k, n, r, u, v in points:
        assert (P*v + D*u - D*v*r) % n == 0
        assert (real + imag*r) % n == 0
    norm = real*real - d*imag*imag
    assert norm and abs(norm) >= modulus and norm % modulus == 0
    return dict(d=d, nullity=dimension, crt_bits=modulus.bit_length(),
                numerator_bits=P.bit_length(), norm_bits=abs(norm).bit_length())


def vandermonde_control():
    # Eleven distinct ratios that really solve the nine anchor problems.
    # Deliberately allow large numerators, so the determinant can be nonzero.
    anchors = []
    for idx, (k, n, _) in enumerate(control_primes(131, 9)):
        s = (137, 139, 149, 151, 157, 163, 167, 173, 179)[idx]
        r = pow(s, (n+1)//4, n)
        d = s if r*r % n == s else -s
        anchors.append((n, d, r, k+1, k+2))
    ratios = []
    for j in range(11):
        D = 2**(j+1)
        pairs = []
        for i, (n, d, r, u, v) in enumerate(anchors):
            root = -r if (j >> i) & 1 else r
            pairs.append((D*(root-u*pow(v, -1, n)), n))
        P, modulus = combine(pairs)
        ratios.append((P, D))
        for n, d, r, u, v in anchors:
            assert ((P*v+D*u)**2 - d*(D*v)**2) % n == 0
    determinant = prod(y*d-x*e for i, (x, d) in enumerate(ratios) for y, e in ratios[i+1:])
    matrix = fmpz_mat([[P**j * D**(10-j) for j in range(11)] for P, D in ratios])
    assert determinant == matrix.det() and determinant != 0
    assert determinant % modulus**25 == 0
    return dict(anchors=len(anchors), ratios=len(ratios), determinant_bits=abs(determinant).bit_length(),
                divisor_bits=(modulus**25).bit_length())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record on first run only")
    start, cpu = perf_counter(), process_time()
    data = dict(bounds=bounds(), interpolation=[interpolation_control(d, structured)
                for d in (131, -131) for structured in (False, True)],
                vandermonde=vandermonde_control())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(data, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == data
    print(data)
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")
