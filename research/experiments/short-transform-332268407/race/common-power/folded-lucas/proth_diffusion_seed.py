"""Compare signed sums with predictions from a supplied square root of minus one."""

from collections import Counter
from hashlib import sha256
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_signed import full
from proth_eta import COUNT, DIGEST, EXPONENT, MASK, special_multipliers
from proth_eta_band import BAND, LE, RECORD_DIGEST
from proth_eta_band31 import DIGEST as SHA31, FILE as FILE31
from proth_eta_band34 import records
from proth_eta_lambert import symbol


def quartic_log(z, root):
    """Exponent of i in the quartic Jacobi symbol (z / (1+i*root))_4."""
    assert root > 0 and root % 4 == 0
    a, b = 1, root
    u, v = z, 0
    phase = 0
    while (norm := a*a + b*b) > 1:
        # Nearest Gaussian quotient. The remainder has norm at most norm/2.
        x = (2*(a*u + b*v) + norm) // (2*norm)
        y = (2*(a*v - b*u) + norm) // (2*norm)
        u, v = u - a*x + b*y, v - b*x - a*y
        if not (u or v):
            raise ValueError("quartic symbol vanishes on a nonunit")
        while (u + v) % 2 == 0:
            u, v = (u + v)//2, (v - u)//2
            phase += (a - 1 - b - b*b)//4
        # Make the numerator primary, undoing the unit rotations.
        while u % 2 == 0 or (u + v) % 4 != 1:
            u, v = -v, u
            phase -= (norm - 1)//4
        phase += 2 * ((norm - 1)//4) * ((u*u + v*v - 1)//4)
        a, b, u, v = u, v, a, b
    return phase % 4


def local_logs(q, root):
    """Independent check by Euler powers in the residue field at a known factor."""
    assert q % 4 == 1 and (root*root + 1) % q == 0
    roots = {pow(root, j, q): j for j in range(4)}
    return [None] + [roots[pow(z, (q - 1)//4, q)] for z in range(1, q)]


def prediction(root, phase):
    return (-2, -2*root, 2, 2*root)[phase % 4]


def direct_checks():
    checks = matches = 0
    for root in (4, 8, 16, 20, 32):
        n = 1 + root*root
        factors = [(int(q), e) for q, e in fmpz(n).factor()]
        local = [(q, e, local_logs(q, root)) for q, e in factors]
        prime = bool(fmpz(n).is_prime())
        assert (full(n, 1) % 4 == 2) == prime
        assert prediction(root, quartic_log(3, root)) == 2*root*symbol(root, 3)
        assert full(n, 1) != -2 or prime
        phases = {}
        for z in range(1, n):
            if gcd(n, z) != 1:
                continue
            phase = quartic_log(z, root)
            assert phase == sum(e*logs[z % q] for q, e, logs in local) % 4
            assert (-1)**phase == symbol(z, n)
            phases[z] = phase
            actual = full(n, z)
            predicted = prediction(root, phase)
            assert actual == predicted or not prime
            assert predicted % 4 == 1 + symbol(z, n)
            checks += 1
            matches += prime
        for t in phases:
            for base in (1, 3):
                moved = prediction(root, phases[base*t*t % n])
                assert moved == symbol(t, n)*prediction(root, phases[base])
        print("Root, n, units, actual and predicted trace at 1",
              root, n, len(phases), full(n, 1), -2)
    print("Direct trace checks, including prime cases", checks, matches)


def moments(root, primes):
    """Reconstruct all signed sums by CRT and check exact second moments."""
    n = 1 + root*root
    r = len(primes)
    assert n == prod(primes) and r == len(set(primes))
    fields = []
    for q in primes:
        assert fmpz(q).is_prime()
        traces = [full(q, z) for z in range(q)]
        fields.append((q, traces, local_logs(q, root)))
    count = sum_s = sum_t = ss = st = tt = 0
    jacobi_real = jacobi_imag = supported_imag = 0
    for z in range(1, n):
        if gcd(z, n) != 1:
            continue
        s = 1
        exponent = 0
        for q, traces, logs in fields:
            s *= traces[z % q]
            exponent += logs[z % q]
        t = prediction(root, exponent)
        vote = symbol(z-1, n)
        jacobi_real += vote * (1, 0, -1, 0)[exponent % 4]
        jacobi_imag += vote * (0, 1, 0, -1)[exponent % 4]
        supported_imag += bool(vote) and exponent % 2
        count += 1
        sum_s += s
        sum_t += t
        ss += s*s
        st += s*t
        tt += t*t
    assert count == prod(q-1 for q in primes) and sum_s == sum_t == 0
    assert ss == count*n*2**r and tt == count*n*2 and st == (-1)**(r+1)*tt
    mu = (-1)**r
    assert (jacobi_real, jacobi_imag) == (mu, mu*root)
    assert 2*supported_imag == prod(q-2 for q in primes) - mu
    print("n, factors, units, correlation", n, r, count, round(st/(ss*tt)**0.5, 7))


def checked_pairs(path, digest):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest
    return LE.iter_unpack(raw)


def seed(u, shift):
    """Locate an abscissa by small Jacobi signs without forming n or the root."""
    def character(value):
        odd = value // (value & -value)
        return symbol(1 + u*u*pow(2, 2*shift, odd), odd)

    for a in range(2, 129):
        if character(a) == -1 and character(a-1)*character(a+1) == -1:
            return a, (-1)**shift * character(a-1)
    raise ValueError("increase the small abscissa bound")


def multiple(u, a, n):
    """Abscissa of [u]P for P=(a,1) on (a³−a)y²=x³−x."""
    left, right = (1, 0), (a, 1)
    for bit in bin(u)[2:]:
        x, z = left
        y, w = right
        total = (x*y + z*w)**2 % n, a*(x*w - y*z)**2 % n
        x, z = left if bit == "0" else right
        double = (x*x + z*z)**2 % n, 4*x*z*(x*x - z*z) % n
        if bit == "0":
            left, right = double, total
        else:
            left, right = total, double
    return left


def cm_controls():
    cases = primes = 0
    for shift in range(9, 26):
        for u in range(1, 256, 2):
            if u % 3 == 0:
                continue
            root = u << shift
            n = 1 + root*root
            assert ((1 << shift)-1)**4 > n
            a, expected = seed(u, shift)
            assert symbol(a, n) == -1 and symbol(a**3-a, n) == 1
            assert expected == (-1)**shift * symbol(a-1, n)
            x, z = multiple(u, a, n)
            for _ in range(2*shift-2):
                x, z = (x-z)*(x+z) % n, 2*root*x*z % n
            passed = gcd(z, n) == 1 and (x-expected*z) % n == 0
            prime = bool(fmpz(n).is_prime())
            assert prime == passed, (u, shift, a, x, z, n, expected)
            assert prime == (pow(3, (n-1)//2, n) == n-1)
            cases += 1
            primes += prime
    print("CM ladder cases, primes", cases, primes)


def prize_size():
    shift = (EXPONENT + 1)//2
    assert shift % 2 == 0 and 2*shift == EXPONENT + 1
    # Store B = u * 2^shift using just u. The trace at 3 is ±u * 2^(shift+1).
    bound = isqrt(1 + 3*(COUNT - 1)//2)
    labels = {2*(u*u-1)//3: u for u in range(1, bound+1) if u % 3}
    mask = MASK.read_bytes()
    assert sha256(mask).hexdigest() == DIGEST
    survivors = {}
    for t, u in labels.items():
        assert 0 <= t < COUNT and 2+3*t == 2*u*u
        coefficient = u*symbol(u, 3)
        assert coefficient*coefficient == u*u and coefficient % 3 == 1
        if mask[t//8] & (1 << (t%8)):
            survivors[t] = u
    assert set(survivors) == special_multipliers() - {502_380, 1_568_424}
    print("Square labels, surviving 28 bits", len(labels), len(survivors))
    resolved = set()
    for bits, pairs in ((30, checked_pairs(BAND, RECORD_DIGEST)),
                        (31, checked_pairs(FILE31, SHA31)), (34, records())):
        seen = set()
        for t, q in pairs:
            if t not in survivors:
                continue
            assert fmpz(q).is_prime() and q % 4 == 1
            root = survivors[t]*pow(2, shift, q) % q
            assert (root*root + 1) % q == 0
            rem = (1 + (2+3*t)*pow(2, EXPONENT, q*q)) % (q*q)
            assert rem and rem % q == 0
            seen.add(t)
        assert not seen & resolved
        resolved.update(seen)
        print("Band ending at bit, square cases with factors", bits, len(seen))
    # B = 2v² gives 1 + B² = (2v² - 2v + 1)(2v² + 2v + 1).
    t = 47_601_666
    assert t not in resolved and survivors[t] == 2*65**2
    resolved.add(t)
    print("Proven composite after 28 bits, unresolved", len(resolved), len(survivors)-len(resolved))
    controls = Counter(seed(survivors[t], shift)[0] for t in resolved)
    print("CM abscissas for known composites", sorted(controls.items()))
    starts = Counter(seed(u, shift)[0] for t, u in survivors.items() if t not in resolved)
    print("CM abscissas for unresolved cases", sorted(starts.items()))
    print("Core CM products at prize size", 4*(shift-1))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    direct_checks()
    cm_controls()
    for root, primes in ((4, (17,)), (8, (5, 13)), (112, (5, 13, 193)),
                         (512, (5, 13, 37, 109))):
        moments(root, primes)
    prize_size()
    print("CPU seconds", round(process_time()-start, 3))
