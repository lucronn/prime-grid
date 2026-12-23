"""Check finite quartic progressions, the fixed field draw and a complete small minor."""

import resource
from fractions import Fraction
from math import prod

from flint import arb, ctx, fmpz, nmod_mat

from grid_inspector_prune import CUTS, prime_list
from grid_inspector_union import ARCHIVE, VARIABLE, K, P, fixed

ELL = 159476849414599910153428591665244490611
STEP = 17 << K
CUT = CUTS[-1]


def lifted(q, base, step):
    """Choose a residue b with 1 + (base * (1 + step*b))^4 = q mod q^2."""
    assert q % 8 == 1 and q % 3 == 2 and fmpz(q).is_prime()
    modulus = q**2
    u = 2
    while pow(u, (q - 1) // 2, q) == 1:
        u += 1
    root = pow(u, (q - 1) // 8, q)
    b = (root * pow(base, -1, q) - 1) * pow(step, -1, q) % q
    w = base * (1 + step * b) % modulus
    residue = (1 + pow(w, 4, modulus)) % modulus
    assert residue % q == 0
    derivative = 4 * pow(w, 3, q) * base * step % q
    b += q * ((1 - residue // q) * pow(derivative, -1, q) % q)
    assert (1 + pow(base * (1 + step * b), 4, modulus)) % modulus == q
    return b


def force_zeros():
    assert 2**126 < ELL < 2**127 and fmpz(ELL).is_prime()
    primes = []
    for j in range(1, 11235):
        q = 1 + 8 * ELL * j
        if q % 3 != 2 or not fmpz(q).is_prime():
            continue
        b = lifted(q, 8 * fixed(q**2), STEP)
        w = 8 * (1 + STEP * b)
        for s in ARCHIVE:
            w = w * (pow(2, s, q**2) - 1) % (q**2)
        assert (w * w % (q**2)) ** 2 % (q**2) == q - 1
        assert (1 - q) % ELL == 0
        primes.append(q)
    joint = prod(primes) ** 2
    assert len(primes) == 93 and max(primes).bit_length() == 144
    print("Verified lifts, joint bits", len(primes), joint.bit_length())
    return joint


def sizes():
    assert all((r - 1) % STEP == 0 for r in VARIABLE)
    assert prod(VARIABLE) < STEP << 58_802
    assert fixed(3) != 0 and (1 + pow(8 * fixed(17), 4, 17)) % 17 == 5
    for half in (29_401, 445_000):
        t_bits = STEP.bit_length() + 2 * half
        d_bits = 12 + 4 * (sum(ARCHIVE) - P + t_bits)
        assert 15 * (7 + d_bits) < P - 1
        assert d_bits + 4 * P <= 335_761_720
        print("Half length, D bits, N bits at most", half, d_bits, d_bits + 4 * P)

    log2 = arb(2).log()
    pool = (arb(2) ** 127 / 127 - arb("1.25506") * arb(2) ** 126 / 126) / log2
    assert pool > 2**118
    primes_per_value = (335_761_720 + 30) // 126
    assert primes_per_value < 2**22
    assert primes_per_value * 2**27 * 2**69 < 2**118
    assert 445_000 * 128 * primes_per_value * 2**70 < 2**118


def density(joint):
    eligible = [p for p in prime_list(CUT) if p % 8 == 1 and p != 17]
    assert all(fixed(p) != 0 for p in eligible)
    small = [p for p in eligible if p <= 4096]
    rho = Fraction(2, 3) * prod(Fraction(p - 4, p) for p in small)
    # Union bound for the extra excluded residues, rounding each term upward.
    scale = 10**16
    tail = sum((4 * scale + p - 1) // p for p in eligible if p > 4096)
    assert rho > Fraction(313, 1000) and tail * 1000 < 560 * scale
    lower = rho * (1 - Fraction(tail, scale))
    assert lower > Fraction(138, 1000)
    print("Initial density, extended lower bound", float(rho), float(lower))
    for half, primes, fraction, bits in (
        (29_401, small, rho, 91),
        (445_000, eligible, lower, 90),
    ):
        wheel = [3, *primes]
        u = prod(wheel[::2])
        v = prod(wheel[1::2])
        x = 1 << half
        assert (u * v << 1000) < x**2
        assert (max(u, v) * joint << 1000) < x
        # Lower bound occupied addresses by expected good points / maximum box size.
        numerator = (1 << 93) * 15 * fraction.numerator * (x**2 - u * v)
        denominator = 16 * fraction.denominator * (x + u * joint) * (x + v * joint)
        assert numerator > (denominator << bits)
        print(
            "Half length, wheel bits, rank exceeds 2^",
            half,
            u.bit_length(),
            v.bit_length(),
            bits,
        )


def crt_pair(residues, moduli):
    a, b = residues
    m, n = moduli
    return a + m * ((b - a) * pow(m, -1, n) % n)


def minor():
    """Construct all sixteen entries over F_5. Use prime diagonals for easy auditing."""
    qs = (41, 281)
    moduli = [q**2 for q in qs]
    joint = prod(moduli)
    side = 1 << 40
    bad = [lifted(q, 2, 3) for q in qs]
    rows, columns = [], []
    for z in range(4):
        # A gap of one also hits another fourth root at 41 on a diagonal.
        digits = [2 * ((z >> j) & 1) for j in range(2)]
        h = crt_pair(digits, moduli) * pow(side, -1, joint) % joint
        residues = [
            (b - 2 + digit) % m for b, digit, m in zip(bad, digits, moduli, strict=True)
        ]
        start = crt_pair(residues, moduli)
        for low in range(start, side, joint):
            n = 1 + (2 * (1 + 3 * (side * h + low))) ** 4
            if n % 5 != 1 and fmpz(n).is_prime():
                rows.append(h)
                columns.append(low)
                break
    assert len(set(rows)) == len(set(columns)) == 4
    table = []
    for i, h in enumerate(rows):
        row = []
        for j, low in enumerate(columns):
            n = 1 + (2 * (1 + 3 * (side * h + low))) ** 4
            assert n % 3 == 2
            if i == j:
                assert fmpz(n).is_prime()
                row.append((1 - n) % 5)
            else:
                assert not fmpz(n).is_prime()
                for k, q in enumerate(qs):
                    if (i ^ j) >> k & 1:
                        assert n % (q * q) == q and (1 - q) % 5 == 0
                row.append(0)
        table.append(row)
    assert nmod_mat(table, 5).rank() == 4
    print("Small minor, rows and columns", table, rows, columns)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (6, 7))
    ctx.threads = 1
    ctx.prec = 128
    sizes()
    density(force_zeros())
    minor()
