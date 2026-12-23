"""Sparse traces in one odd class, selected by a power-of-two stride."""
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_record_minus import trace
from grid_strip_holdout import small_primes
from grid_translate_family import LIMIT, progressions, screen


U = 41_524_106
B = 26
H_EXP = 3*U-B+1
EXP = 8*U+3
RADIUS = isqrt(8 << (2*B))
CLASSES = (1, 3, 7, 9)


def roots(u, b, modulus, root):
    """Pair of signed k residues hit at a split prime power, when M is a unit."""
    offset = pow(2, 3*u+1, modulus)-1
    stride = pow(2, 3*u-b, modulus)*(pow(2, u, modulus)+1) % modulus
    gap = pow(2, 4*u+1, modulus)*root % modulus
    inverse = pow(stride, -1, modulus)
    return ((offset-gap)*inverse % modulus, (offset+gap)*inverse % modulus)


def layers(primes):
    for p in primes:
        if p % 8 not in (1, 7) or pow(2, U, p) == p-1:
            continue
        root = int(fmpz(2).sqrtmod(p))
        modulus = p
        while True:
            assert root*root % modulus == 2
            hits = roots(U, B, modulus, root)
            if min(min(k, modulus-k) for k in hits) > RADIUS:
                break
            yield p, modulus, hits
            modulus *= p
            root = (root-(root*root-2)*pow(2*root, -1, modulus)) % modulus


def position_status(k, primes):
    """Check the original trace expression directly modulo each prime power."""
    status = 0
    for p in primes:
        m = p
        e = 0
        while True:
            v = k*(pow(2, U, m)+1)-(2 << B)
            z = 1+pow(2, H_EXP-1, m)*v
            if (pow(2, EXP, m)-z*z) % m:
                break
            m *= p
            e += 1
        if e % 2:
            return 2
        if e:
            status = 1
    return status


def full_grid():
    primes = list(small_primes(LIMIT))
    events = list(layers(primes))
    mass_bits = sum(p.bit_length() for p, _, _ in events)
    print("Active prime powers, small-part bit bound", len(events), mass_bits)
    assert len(events) == 5472 and mass_bits == 79_100
    assert EXP-29-mass_bits > 332_110_000
    assert not any(p % 8 in (1, 7) and pow(2, U, p) == p-1 for p in primes)
    result = {}
    checks = 0
    central = 0
    for residue in CLASSES:
        base = -RADIUS+(RADIUS+residue) % 12
        count = (RADIUS-base)//12+1
        assert count == 31_635_422
        central += len(range(-(2 << B)+((2 << B)+residue) % 12, 2 << B, 12))
        rows = list(progressions(events, base))
        totals = [0]*3
        chunk = 1 << 22
        for start in range(0, count, chunk):
            flags = screen(start, min(chunk, count-start), rows)
            for i in range(3):
                totals[i] += flags.count(i)
            if start in (0, (count-1)//chunk*chunk):
                for pos in (0, len(flags)-1):
                    k = base+12*(start+pos)
                    assert flags[pos] == position_status(k, primes)
                    checks += 1
        result[residue] = tuple(totals)
        print("Class, trial survivors, square extras, nonsquare parts", residue, *totals)
    assert central == 89_478_485
    assert result == {1: (5920455, 414652, 25300315),
                      3: (5923241, 414005, 25298176),
                      7: (5921134, 414053, 25300235),
                      9: (5920757, 414137, 25300528)}
    print("Totals", *(sum(row[i] for row in result.values()) for i in range(3)))
    print("Independent status checks", checks)
    return result

def record_bounds():
    assert U % 2 == B % 2 == 0
    assert EXP == 332_192_851 and H_EXP == 124_572_293
    assert RADIUS == 189_812_531
    assert (8 << (2*B))-RADIUS**2 == 94_338_007
    assert (RADIUS+1)**2-(8 << (2*B)) > 1
    assert RADIUS+1+(2 << B) < 1 << 29
    # At the endpoints and the adjacent outside labels |epsilon| < 2^-100.
    assert U > 130 and 4*U-B > 101
    assert U+29 <= H_EXP-3 and EXP+4 <= 3*H_EXP
    low = arb(EXP-29)*arb(2).log()/arb(10).log()
    high = arb(EXP)*arb(2).log()/arb(10).log()
    assert low > 100_000_003 and high < 100_000_013
    for k in range(12):
        v = k*(pow(2, U, 12)+1)-(2 << B)
        z = 1+pow(2, H_EXP-1, 12)*v
        assert (k in CLASSES) == (v % 2 == 1 and z % 3 != 0)
    print("Log10 bounds", float(low), float(high))


def triple_poly(x, y, z, negate=False):
    """Monic quartic of the four signed trace combinations in a triple."""
    t = fmpz_poly([0, -1 if negate else 1])
    a = x*y
    b = x*x+y*y-4
    f = t*t+z*z-4-b
    g = a-z*t
    return f*f+a*f*g+b*g*g


def certificate(n, u, b, k):
    """One trace-doubling chain with six checkpoints; reference implementation."""
    h = 3*u-b
    w = k-(2 << b)
    terms = ((h, w), (h+u, k), (2*h-1, w*w), (2*h+u, w*k),
             (2*h+2*u-1, k*k), (8*u+2, 1))
    assert (1 << (8*u+2))-sum(c << j for j, c in terms[:-1]) == (n+1)//2
    value = 10
    current = 0
    values = []
    for step, coefficient in terms:
        for _ in range(current, step):
            value = (value*value-2) % n
        values.append(trace(value, abs(coefficient), n))
        current = step
    left = triple_poly(*values[:3])
    right = triple_poly(*values[3:], negate=True)
    return left.resultant(right) % n == 0


def scaled():
    checks = primes = 0
    for u, b in ((12, 2), (16, 4), (20, 4), (24, 6), (28, 6), (32, 8), (36, 8), (44, 10)):
        m = (1 << u)+1
        q = 1 << (8*u+1)
        h = 3*u-b
        power = 1 << (h+1)
        radius = isqrt(8 << (2*b))
        seen = set()
        for k in range(-radius-1, radius+2):
            v = k*m-(2 << b)
            z = 1+(v << h)
            n = 4*q-z*z
            assert (n > 0) == (abs(k) <= radius)
            if n <= 0 or k % 2 == 0 or k % 3 == 2:
                continue
            assert z % 4 == 1 and z % 3 and z % m == 3 and q % m == 2
            assert n % 24 == 7 and n not in seen
            seen.add(n)
            multiplier = (n+1)//power
            assert multiplier % power == (-power//4-v) % power
            assert abs(v) < power//8 and multiplier//(power-1) < power//8
            prime = bool(fmpz(n).is_prime())
            assert certificate(n, u, b, k) == prime
            assert (trace(10, (n+1)//4, n) == 0) == prime
            primes += int(prime)
            checks += 1
    assert (checks, primes) == (3209, 74)
    print("Scaled chain, direct trace, FLINT comparisons and primes", checks, primes)


def model(totals):
    """Independent random rough-cofactor model from grid_translate_family."""
    density = arb(1)
    for p in small_primes(LIMIT):
        if p >= 5:
            density *= 1-arb(1)/p
    low_log = 332_110_000*arb(2).log()
    high_log = (EXP+1)*arb(2).log()
    error = arb(1)/(1 << 100)
    low = arb(85)/10**9
    high = arb(86)/10**9

    def upper(log_size):
        return (arb(1)/8+3/(160*log_size))/(log_size*(density/24-error))

    assert (arb(1)/8-3/(160*low_log))/(high_log*(density/24+error)) > low
    assert upper(low_log) < high and upper(low_log/2) < 3*high
    survivors = [sum(row[0] for a, row in totals.items() if a % 4 == i) for i in (1, 3)]
    extra = sum(row[1] for row in totals.values())
    avoid = arb(1)
    for count in survivors:
        avoid *= (1+(1-2*low)**count)/2
    untouched = sum(survivors)
    odd = 1-avoid
    risk = (untouched+extra)*3*high/LIMIT+error
    selected = odd*(1-high)**extra-risk
    tests = (arb(1)/2).log()/(1-high).log()
    assert selected > arb("0.58852") and 8_059_850 < tests < 8_059_851
    print("Survivors by class, square extras", survivors, extra)
    print("Model expected prime range", float(untouched*low), float(untouched*high))
    print("Model lower odds of a prime, odd group and a selected prime",
          float(1-(1-low)**untouched), float(odd), float(selected))
    print("Model 50% threshold at upper rate", float(tests))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    ctx.threads = 1
    ctx.prec = 160
    started = process_time()
    record_bounds()
    scaled()
    model(full_grid())
    print("CPU seconds", round(process_time()-started, 3))
