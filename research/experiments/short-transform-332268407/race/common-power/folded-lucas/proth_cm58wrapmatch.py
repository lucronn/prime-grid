"""Construct Proth controls with matching rational rows and opposite total corrections."""

from hashlib import sha256
from math import gcd, isqrt, lcm
from time import process_time

from flint import arb, ctx, fmpz

from proth_cm58wraprows import ONE, X, components, row_bit
from proth_diffusion_fareyboxzeros import primes

M = 332_192_807
R = 1 << 24
E = 166_096_448
PAIRS = ((33_554_473, 33_554_593), (33_554_503, 33_554_519))


def bounds():
    for a, b in PAIRS:
        assert a != b and a*b % 8 == 1
        for p in (a, b):
            assert 1 << 25 < p < 1 << 26
            assert all(p % j for j in range(2, isqrt(p)+1))
    assert [[p % 12 for p in pair] for pair in PAIRS] == [[1, 1], [7, 11]]
    v, j = 83_048_225, 41_524_112
    assert v % 2 and 2*v > E and 2*j >= E-v
    # The odd lcm has bit length at most twice the endpoint.
    bound = 2*(R+3)
    step = v+j+1+bound
    zbits = bound+26
    assert step < 158_126_830 and (v+1)//2+E-v+zbits+2 < 158_126_860
    assert 15*R+3 < 1 << 28
    excluded = 8*(R//3+2)+2*(E//25)
    assert excluded < 1 << 26
    # With a<2^52 and x<2^E, these bounds cover a(2x*step+step^2+y^2).
    change = 52+2+max(E+1+step, 2*step, 2*158_126_860)
    assert change < M-7_000_000 and M+64 < 2*E
    ctx.prec = 160
    gaps = []
    for d in range(100_000_008, 100_000_019):
        value = arb(10)**d/arb(2)**M
        gap = value-value.floor()
        assert gap > arb("0.05")
        gaps.append(float(gap))
    print("Step bits, change bits, forbidden k, minimum gap", step, change, excluded, min(gaps))


def norm_residues(n, a, modulus):
    """CRT solution with first coordinate a unit at every odd prime."""
    x, y, used = 0, 0, 1
    for p, e in fmpz(modulus).factor():
        p, e = int(p), int(e)
        power = p**e
        target = n*pow(a, -1, power) % power
        assert target % p
        squares = {z*z % power: z for z in range(1, power) if z % p}
        for b in range(power):
            c = (target-b*b) % power
            if c in squares:
                break
        else:
            raise AssertionError("Missing unit norm solution")
        inverse = pow(used, -1, power)
        x += used*((squares[c]-x)*inverse % power)
        y += used*((b-y)*inverse % power)
        used *= power
    assert used == modulus and gcd(x, modulus) == 1
    assert (a*(x*x+y*y)-n) % modulus == 0
    return x, y


def square_lift(a, v):
    x = 1
    for bit in range(3, v+1):
        if (a*x*x-1) >> bit & 1:
            x += 1 << (bit-1)
    assert (a*x*x-1) % (1 << (v+1)) == 0
    return x


def rough(n, small):
    if small.gcd(n) > 1:
        return False
    parts = []
    while n:
        parts.append(n % (1 << 36))
        n >>= 36
    start = 1 << 16
    while start < 1 << 25:
        stop = min(start+(1 << 19), 1 << 25)
        factors = primes(start, stop)
        residue = parts[-1] % factors
        for part in reversed(parts[:-1]):
            residue = ((residue << 36)+part) % factors
        if not residue.all():
            return False
        start = stop
    return True


def comparison(n, exponent, modulus, pair, small):
    a = pair[0]*pair[1]
    x_residue, y_residue = norm_residues(n, a, modulus)
    v = (exponent//2+1) | 1
    j = (exponent-v+1)//2
    shift = (v+1)//2
    x0 = square_lift(a, v)
    power = 1 << (exponent-v)
    inverse = pow(a, -1, power)
    correction = ((1+(1 << exponent)-a*x0*x0) >> (v+1))*inverse
    a0 = ((correction-x0*x0)*pow(x0, -1, power)) % power
    base = x0+(a0 << v)
    stride = 1 << (v+j+1)
    seed = (base-x_residue)*pow(stride, -1, modulus) % modulus
    largest_t = (base-isqrt(n//a)-1)//stride
    t = largest_t-(largest_t-seed) % modulus
    x = base-t*stride
    b = x0+(t << j)
    z = (y_residue*pow(1 << shift, -1, modulus)-b)*pow(power, -1, modulus) % modulus
    assert a*x*x > n and a*(x-stride*modulus)**2 <= n
    for k in range(512):
        y = (b+power*(z+k*modulus)) << shift
        value = a*(x*x+y*y)
        if gcd(x, y) != 1 or not rough(value, small):
            continue
        assert n < value < 1 << (2*exponent)
        assert (value-n) % modulus == 0
        assert (value-1) % (2 << exponent) == 1 << exponent
        assert value % 24 == 17 and pow(3, (value-1)//2, value) != value-1
        return value, k
    raise AssertionError("No reduced control in the specified search")


def check_prefix(numbers, limit):
    base = ONE
    word = []
    for r in range(1, limit+1):
        if r > 1:
            base *= ONE+X**r
        bits = [0]*len(numbers)
        for _, period, row in components(r, base*(ONE+X**r)*(ONE+X**(r+3))):
            residues = [n % (8*period) for n in numbers]
            assert len(set(residues)) == 1
            for i, n in enumerate(numbers):
                bits[i] ^= row_bit(r, (n-1)//4, period, row)
        assert len(set(bits)) == 1
        word.append(bits[0])
    return sum(word), sha256(bytes(word)).hexdigest()


def reduced():
    exponent, limit = 1024, 112
    n = 1+(((1 << (exponent-20))+3+6*709) << exponent)
    assert n % 24 == 17 and n < 1 << (2*exponent)
    assert pow(3, (n-1)//2, n) == n-1
    modulus = lcm(*range(1, limit+4, 2))
    small = fmpz.primorial_ui(1 << 16)
    values = [n]
    print("Prime bits, odd modulus bits", n.bit_length(), modulus.bit_length())
    for pair in PAIRS:
        value, k = comparison(n, exponent, modulus, pair, small)
        shared = n.bit_length()-(n ^ value).bit_length()
        assert shared >= 40
        digest = sha256(value.to_bytes((value.bit_length()+7)//8, "big")).hexdigest()
        print("Factors, k, leading bits, SHA-256", pair, k, shared, digest, flush=True)
        values.append(value)
    print("Equal row count of ones, digest", *check_prefix(values, limit))


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    bounds()
    reduced()
    print("Internal CPU", process_time()-begin)
