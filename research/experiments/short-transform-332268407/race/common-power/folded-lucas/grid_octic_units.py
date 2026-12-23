"""Bound combined cyclotomic orders from units of the octic field."""

from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, arb_mat, ctx, fmpz, fmpz_poly

B = 332_200_000
C = 332_400_000
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71)

# ((a,b,c,d), power, n, j) describes u = (omega (a+b s+c E+d F))^power
# and the selected conjugate zeta_n^j. The three log vectors are independent.
EXAMPLES = (
    ((1, 2, 1, 1), 8, 16, 1),
    ((5, -1, -2, 0), 4, 12, 5),
    ((11, 8, 3, 7), 8, 24, 5),
)


def bounds():
    assert all(fmpz(p).is_prime() for p in SMALL)
    assert SMALL == tuple(p for p in range(2, 72) if fmpz(p).is_prime())
    assert 27**4 > 2**11*4**4
    assert (arb.pi()/24).sin() > arb(1)/8
    # For n >= 2^48 the relative error is < 1/16 and phi(n) < 4B.
    assert 32*51*16 < 2**16
    assert prod(p-1 for p in SMALL[:11]) > 4*B
    assert prod(SMALL[:10]) < 7*prod(p-1 for p in SMALL[:10])
    assert 7*4*B < 2**48

    # Refine the error twice after the first size bound.
    assert prod(SMALL[:13]) > 2**48
    first = B+8*2**12*51
    assert 32*first < 11*prod(p-1 for p in SMALL[:10])
    assert 7*32*first < 11*2**33
    assert B+8*2**9*36 < C
    assert 7*32*C < 11*2**33

    # The log lattice has disjoint balls of radius 11/16.
    radius = arb(11)/16
    assert 2*radius > arb(4)/3
    assert arb.pi()*radius**2 > arb(4)/3
    assert arb.pi()*radius**3 > 1
    larger = SMALL[2:]
    assert prod(p-1 for p in larger)*11**3 > (4*C)**3
    assert prod(larger[:17])*5 < 13*prod(p-1 for p in larger[:17])
    for period, bits in ((12, 88), (24, 89)):
        # Square the final bound to avoid any floating-point rounding.
        assert (period*3*13*C**3)**2 < (4*5)**2*8*2**(2*bits)
        print("Absorbed period, strict log2 L ceiling", period, bits)


def norm_unit(coeff, power):
    """Represent the unit in Q[z]/Phi_48 and check its norm and fixed field."""
    a, b, c, d = coeff
    z = fmpz_poly([0, 1])
    modulus = fmpz_poly.cyclotomic(48)
    s = (z**18-z**6) % modulus
    omega = z**16 % modulus
    e = (1+2*omega)*(z**9+z**15) % modulus
    f = (1+s)*e % modulus
    assert (s*s-2) % modulus == (e*e-3*(2-s)) % modulus == (e*f-3*s) % modulus == 0
    unit = (omega*(a+b*s+c*e+d*f))**power % modulus
    assert unit(z**7) % modulus == unit and modulus.resultant(unit) == 1
    return unit


def logs(coeff, power):
    """All four absolute-value logarithms, one per complex conjugate pair."""
    a, b, c, d = coeff
    s = arb(2).sqrt()
    e = (3*(2-s)).sqrt()
    f = (1+s)*e
    row = []
    for x, y, z in ((s, e, f), (-s, f, -e), (s, -e, -f), (-s, -f, e)):
        row.append(power*abs(a+b*x+c*y+d*z).log()/arb(2).log())
    assert sum(row).contains(0)
    return row


def exact_root(value):
    root = isqrt(value)
    assert root*root == value
    return root


def complete(unit, n):
    """The full norm over Q(zeta_48) is the square of the norm over K."""
    mod = fmpz_poly.cyclotomic(48)
    acc = fmpz_poly([0])
    for coeff in reversed(list(fmpz_poly.cyclotomic(n))):
        acc = (acc*unit+coeff) % mod
    return exact_root(int(mod.resultant(acc)))


def orbit_norms(unit, n):
    """Evaluate one norm per orbit in the compositum, via a cyclotomic overfield."""
    g = gcd(n, 48)
    conductor = lcm(n, 48)
    x = fmpz_poly([0, 1])
    modulus = fmpz_poly.cyclotomic(conductor)
    lifted = unit(x**(conductor//48)) % modulus
    answer = {}
    for j in range(1, n):
        if gcd(j, n) != 1:
            continue
        key = min(j % g, 7*j % g)
        if key in answer:
            continue
        polynomial = (lifted-x**(j*(conductor//n))) % modulus
        raw = int(modulus.resultant(polynomial))
        answer[key] = exact_root(raw) if 6 % g == 0 else raw
    return answer


def controls():
    rows = [logs(coeff, power) for coeff, power, _, _ in EXAMPLES]
    det = arb_mat([row[:3] for row in rows]).det()
    assert 17181 < abs(det) < 17182
    print("Independent logarithm minor", det)
    selected = []
    samples = 0
    indices = (5, 7, 11, 12, 15, 16, 18, 20, 24, 30, 32, 36, 40, 48, 60, 64, 72, 80, 96, 128, 192)
    for row, (coeff, power, index, choice) in zip(rows, EXAMPLES, strict=True):
        unit = norm_unit(coeff, power)
        height = sum(abs(y) for y in row)
        assert height > arb(11)/4
        for n in indices:
            full = complete(unit, n)
            values = orbit_norms(unit, n)
            assert full == prod(values.values()) and full > 0
            degree = fmpz_poly.cyclotomic(n).degree()
            error = 8*2**sum(n % p == 0 for p in SMALL)*arb(8*n).log()/arb(2).log()
            for h, result in [(1, full)]+[(len(values), a) for a in values.values()]:
                assert arb(result).log()/arb(2).log() > height*degree/h-error
                samples += 1
            if n == index:
                common = gcd(n, 48)
                selected.append(values[min(choice % common, 7*choice % common)])
    print("Full and orbit norm checks", samples)
    candidate = gcd(*selected)
    assert candidate == gcd(*selected[:2]) == 769
    assert all(y % candidate**2 for y in selected)
    print("Selected norm bits, gcd", [y.bit_length() for y in selected], candidate)

    # The supplied 48th root specializes each unit and its chosen orbit.
    root = 256
    assert fmpz_poly.cyclotomic(48)(root) % candidate == 0
    orders = []
    for coeff, power, n, j in EXAMPLES:
        residue = int(norm_unit(coeff, power)(root)) % candidate
        assert residue == pow(root, 48*j//n, candidate)
        assert pow(residue, n, candidate) == 1 and n*n < candidate
        for p in SMALL:
            if n % p == 0:
                assert gcd(pow(residue, n//p, candidate)-1, candidate) == 1
        orders.append(n)
        print("Residue, verified order", residue, n)
    assert lcm(*orders)**2 > candidate and fmpz(candidate).is_prime()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.threads = 1
    ctx.prec = 128
    bounds()
    controls()
    print("CPU seconds", round(process_time()-start, 3))
