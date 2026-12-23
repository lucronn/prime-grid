"""Build signed 64-bit inputs with one common binary reference word."""
from math import gcd, isqrt, lcm
from fractions import Fraction
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import fmpz

from proth_binary_phase import Q, T, RADIX


def unit_filter(word, n_mod_q, q, width):
    return ((q*word >> width) + 1)*n_mod_q % q


def unit_controls():
    """Check literal bits, the multiply-high recovery, and both error branches."""
    counts = [0, 0, 0, 0]
    for exponent in (37440, 5*37440):
        unit_checks(1 << exponent, counts)
    assert all(counts)
    print("Unit probe: primes, rejects, successor and floor false passes", counts)
    divisors = 332_192_882//63
    per_label = Fraction(2*divisors, 15*10**16)
    assert per_label*8_994_752 < Fraction(633, 1_000_000)
    print("Unit probe union bounds", divisors, float(per_label*6_000_000),
          float(per_label*8_994_752))


def unit_checks(power, counts):
    for width in range(3, 9):
        block = 1 << width
        for q in range(block//2 + 1, block, 2):
            if not fmpz(q).is_prime():
                continue
            # Exact quotients. The two labels share E and W=65.
            common = (power + 1) % q
            if not common:
                continue
            for n in (3329, 11521):
                if n <= block or n % q == 0:
                    continue
                quotient, remainder = divmod(power, n)
                actual = (power*block//(q*n)) % block
                high = q*actual >> width
                assert high in (quotient % q, quotient % q-1)
                passed = unit_filter(actual, n % q, q, width) == common
                if n == 3329:
                    assert passed
                    counts[0] += 1
                elif not passed:
                    counts[1] += 1
                elif high == quotient % q:
                    assert (n-1-remainder) % q == 0
                    counts[2] += 1
                else:
                    assert (remainder+1) % q == 0
                    counts[3] += 1


def odd_lcm(limit):
    value = fmpz.primorial_ui(limit) // 2
    for p in range(3, isqrt(limit) + 1, 2):
        if not fmpz(p).is_prime():
            continue
        power = p*p
        while power <= limit:
            value *= p
            power *= p
    return value


def direct_controls():
    """Expand the entire power once and check literal long division on both signs."""
    m, x = 8, 1
    w = 1 + (x << (m - 2))
    slopes = [(1, 1), (3, 1)]
    exponent = lcm(*(u for u, _ in slopes))**2*x*w << (m - 2)
    power = 1 << exponent
    hits = rejects = errors = 0
    for q in (11, 13, 17, 19, 23):
        for u, s in slopes:
            norm = u*u + 4*s*s
            n = 1 + (u*u*x*(w//norm) << m)
            prime = bool(fmpz(n).is_prime())
            assert n % q and (power+1) % q and n > 8*q
            assert gcd(n, power+1) == (n if prime else 1)
            weights = [0]*q
            for k in range(1, q):
                r = k*n % q
                for threshold in range(q):
                    t = r if r <= threshold else r-q
                    weights[abs(t)] += 1
                    literal = (8*t*power//(q*n)) % 8
                    positive = (8*abs(t)*(power % (q*n))//(q*n)) % 8
                    assert literal == (positive if t > 0 else positive ^ 7)
                    predicted = 8*(k*(power+1) % q)//q
                    if prime:
                        assert literal == predicted
                        hits += 1
                    elif literal != predicted:
                        rejects += 1
                    else:
                        errors += 1
            assert weights == [0] + [2*(q-j) for j in range(1, q)]
    print("Small prime matches, composite rejections and false matches", hits, rejects, errors)


def parameters():
    """Compute the least CRT representative and the two small shared residues."""
    start = process_time()
    m, k = 125_000_000, 41_096_440
    limit, divisor = 10_000_000, 32_045
    modulus = divisor*odd_lcm(limit)**2
    minimum = fmpz(1) << k
    solution = -pow(fmpz(2), 2-m, modulus)
    x = minimum + (solution-minimum) % modulus
    if x % 2 == 0:
        x += modulus
    assert minimum <= x < 2*minimum and x-2*modulus < minimum
    assert (pow(fmpz(2), m-2, modulus)*x+1) % modulus == 0
    r = odd_lcm(isqrt(divisor*limit))
    # G = 2^m xW. Working modulo q(q-1) also supplies E mod (q-1).
    ring = Q*(Q-1)
    y = pow(2, m-2, ring)*int(x % ring) % ring
    phase = y*(y+1) % ring
    g = 4*phase % Q
    e = phase*int(r % (Q-1))**2 % (Q-1)
    f = (pow(2, e, Q)+1) % Q
    assert f and fmpz(Q).is_prime()
    # Independent checks using the actual sparse shifted integer y, with no large square.
    raw = x << (m-2)
    assert g == int(4*(raw % Q)*((raw+1) % Q) % Q)
    assert e == int(((raw % (Q-1))*((raw+1) % (Q-1))*r*r) % (Q-1))
    print("Modulus, x, R bit counts", modulus.bit_length(), x.bit_length(), r.bit_length())
    print("G mod q, E mod (q-1), F mod q", g, e, f)
    print("Shared preparation CPU seconds", round(process_time()-start, 3))
    return g, f


def full_inputs():
    g, f = parameters()
    # Fixed replay values. The probability statement uses fresh draws.
    threshold = 3_141_592_653_589_793_238
    assert 0 < T < Q and threshold < Q
    reference = RADIX*(T*f % Q)//Q
    print("Common word", reference)
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"slopes"
        source = Path(__file__).with_name("proth_binary_phase.cpp")
        run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", str(source), "-o", str(exe)], check=True)
        replay = run([str(exe), str(Q), str(g), str(T), str(threshold)],
                     capture_output=True, check=True, text=True)
        print(replay.stdout, end="")
    u, s = 313421, 169049
    norm = u*u + 4*s*s
    n = (1 + g*u*u*pow(norm, -1, Q)) % Q
    r = T*n % Q
    signed = r if r <= threshold else r-Q
    assert f"Signed probe {signed}\n" in replay.stdout
    assert "6751498 0 2941745623480471807" in replay.stdout
    assert reference == 3574173621 and f == 5107598217255761148
    print("Independent probe 6,000,000", signed)


if __name__ == "__main__":
    for limit in (5, 17, 100, 999):
        assert odd_lcm(limit) == lcm(*range(1, limit+1, 2))
    direct_controls()
    unit_controls()
    full_inputs()
