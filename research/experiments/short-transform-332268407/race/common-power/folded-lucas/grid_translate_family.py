"""Exact power-of-two theta probes for a Lucas-certifiable family."""
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly

from grid_run_theta import odd_pairs
from grid_strip_holdout import small_primes
from proth_eta import pentagonal


R = 166_096_393
B = 27
E = 2*R + 2*B + 1
J = isqrt(2 << (2*B))
LIMIT = 65_535
COUNTS = {
    3: (5_920_031, 414_435, 25_300_956),
    5: (5_922_912, 413_837, 25_298_673),
    9: (5_920_010, 414_020, 25_301_392),
    11: (5_921_752, 414_372, 25_299_298),
}


def lucas(n):
    """V_(n+1)/4 for V_0=2, V_1=-2/3, V_(k+2)=V_1 V_(k+1)-V_k."""
    first = -2 * pow(3, -1, n) % n
    exponent = (n + 1) // 4
    # Split the binary ladder from the tail of pure trace doublings.
    zeros = (exponent & -exponent).bit_length() - 1
    x, y = 2, first
    for bit in bin(exponent >> zeros)[2:]:
        middle = (x*y - first) % n
        if bit == "0":
            x, y = (x*x-2) % n, middle
        else:
            x, y = middle, (y*y-2) % n
    for _ in range(zeros):
        x = (x*x-2) % n
    return x == 0


def locate(read, b, initial_modulus=4):
    """A query asks for the bit on one signed residue class."""
    if initial_modulus < 4 or initial_modulus & (initial_modulus-1):
        raise ValueError("Use a power of two starting at four")
    initial_modulus = min(initial_modulus, 1 << (b+2))
    for initial in range(1, initial_modulus, 2):
        if not read(initial, initial_modulus):
            continue
        residue, modulus = initial, initial_modulus
        while modulus < 1 << (b + 2):
            if not read(residue, 2*modulus):
                residue += modulus
            modulus *= 2
        return residue if residue < modulus // 2 else residue - modulus
    return None


def lifts(r, b):
    """Both roots of n(j)=0 at each prime power that meets the full signed interval."""
    bound = isqrt(2 << (2*b))
    for p in small_primes(LIMIT):
        if p % 8 not in (1, 7):
            continue
        root = int(fmpz(2).sqrtmod(p))
        modulus = p
        while True:
            assert root*root % modulus == 2
            term = pow(2, -r, modulus)
            roots = tuple(((root << b)*s - term) % modulus for s in (1, -1))
            if min(min(j, modulus-j) for j in roots) > bound:
                break
            yield p, modulus, roots
            modulus *= p
            root = (root - (root*root-2)*pow(2*root, -1, modulus)) % modulus


def progressions(layers, base):
    """Convert j to base + 12 i and pair each odd power with the next even one."""
    i = 0
    while i < len(layers):
        p, m, roots = layers[i]
        i += 1
        even = i < len(layers) and p == layers[i][0]
        for side, root in enumerate(roots):
            first = (root - base) * pow(12, -1, m) % m
            second = None
            if even:
                n = m*p
                second = (layers[i][2][side] - base) * pow(12, -1, n) % n
                assert second % m == first
            yield m, first, p, second
        i += int(even)


def screen(start, count, events):
    # 0 denotes no factor, 1 a nontrivial square part, 2 a nonsquare part.
    flags = bytearray(count)
    square = bytes([1, 1, 2]) + bytes(253)
    for step, first, p, second in events:
        at = (first - start) % step
        if at >= count:
            continue
        saved = flags[at::step]
        flags[at::step] = bytes([2]) * len(saved)
        if second is not None:
            pos = (second - start) % (step*p)
            flags[pos::step*p] = saved[(pos-at)//step::p].translate(square)
    return flags


def direct_flag(j, primes):
    """Independent small-prime valuations using the original integer formula."""
    status = 0
    for p in primes:
        modulus = p
        exponent = 0
        while (pow(2, E, modulus) - (1 + j*pow(2, R, modulus))**2) % modulus == 0:
            exponent += 1
            modulus *= p
        if exponent % 2:
            return 2
        if exponent:
            status = 1
    return status


def full():
    assert E == 332_192_841 and R % 2 and J == 189_812_531
    assert (1 << 55) - J*J == 94_338_007 > (1 << 26) + 1
    assert arb(2*R+26) * arb(2).log() > 100_000_000 * arb(10).log()
    primes = list(small_primes(LIMIT))
    layers = list(lifts(R, B))
    assert len(layers) == 5509 and sum(p.bit_length() for p, _, _ in layers) == 79_674
    checks = 0
    for a, expected in COUNTS.items():
        base = -J + (J+a) % 12
        count = 1 + (J-base)//12
        events = list(progressions(layers, base))
        total = [0]*3
        chunk = 1 << 22
        for start in range(0, count, chunk):
            flags = screen(start, min(chunk, count-start), events)
            for i in range(3):
                total[i] += flags.count(i)
            for pos in (0, len(flags)-1):
                j = base + 12*(start+pos)
                assert flags[pos] == direct_flag(j, primes)
                checks += 1
        assert tuple(total) == expected
        print("Residue, trial survivors, extra squares, nonsquare parts", a, *total)
    print("Independent modular checks", checks)


def model():
    density = arb(1)
    for p in small_primes(LIMIT):
        if p >= 5:
            density *= 1 - arb(1)/p
    low_log = 332_110_000 * arb(2).log()
    high_log = (E+1) * arb(2).log()
    tolerance = arb(1) / (1 << 100)
    low = arb(85) / 10**9
    high = arb(86) / 10**9

    def upper(log_size):
        return (arb(1)/8 + 3/(160*log_size)) / (log_size * (density/24 - tolerance))

    assert (arb(1)/8 - 3/(160*low_log)) / (high_log * (density/24 + tolerance)) > low
    assert upper(low_log) < high and upper(low_log/2) < 3*high
    counts = [sum(t[0] for a, t in COUNTS.items() if a % 4 == i) for i in (1, 3)]
    extra = sum(t[1] for t in COUNTS.values())
    miss = arb(1)
    for count in counts:
        miss *= (1 + (1-2*low)**count)/2
    avoid_extra = (1 - high)**extra
    risk = (sum(counts)+extra)*3*high/LIMIT + tolerance
    floor = (1 - miss)*avoid_extra - risk
    assert floor > arb("0.588")
    print("Odd root, avoid extras, residual risk, lower bound",
          float(1-miss), float(avoid_extra), float(risk), float(floor))


def small():
    checks = primes = hits = gates = pairs = selected = recovered = calls = 0
    for b in range(1, 9):
        for r in (2*b+2, 2*b+3, 2*b+7):
            e = 2*r + 2*b + 1
            bound = isqrt(2 << (2*b))
            actual = {}
            for j in range(-bound, bound+1):
                a = 1 + (j << r)
                if j % 2 == 0 or a % 3 == 0:
                    continue
                n = (1 << e) - a*a
                assert n > 1 and n % 24 == 7
                prime = fmpz(n).is_prime()
                assert prime == lucas(n)
                hit = odd_pairs(n)
                assert not prime or hit
                if e <= 35:
                    count = 0
                    for y in range(1, isqrt(n//3)+1, 2):
                        square = n - 3*y*y
                        count += isqrt(square)**2 == square
                    assert count % 2 == hit
                    pairs += 1
                actual[j] = hit
                checks += 1
                primes += int(prime)
                hits += int(hit)
            if e <= 23:
                length = (1 << e)//24 + 1
                u7 = nmod_poly(pentagonal(1, length), 2).pow_trunc(7, length)
                for j in range(-bound, bound+1):
                    if j % 2:
                        n = (1 << e) - (1 + (j << r))**2
                        bit = n % 24 == 7 and int(u7[n//24])
                        assert bit == actual.get(j, False)
                        gates += 1

            def read(residue, modulus):
                nonlocal calls
                calls += 1
                return sum(v for j, v in actual.items() if j % modulus == residue) % 2

            label = locate(read, b)
            if label is not None:
                assert actual[label]
                selected += 1
                recovered += int(lucas((1 << e) - (1 + (label << r))**2))
            else:
                assert all(sum(v for j, v in actual.items() if j % 4 == i) % 2 == 0 for i in (1, 3))
    print("Lucas, primes, hits, direct pairs, theta comparisons", checks, primes, hits, pairs, gates)
    print("Queries, labels selected, prime labels", calls, selected, recovered)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 144
    started = process_time()
    small()
    full()
    model()
    print("CPU seconds", round(process_time() - started, 3))
