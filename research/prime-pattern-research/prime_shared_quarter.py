"""Independent local-ring and projected-address controls for the quarter product."""

from collections import Counter
from functools import cache
from math import comb, gcd
from subprocess import check_output
from sys import argv

from prime_row_forward import indices
from prime_shared_inverse import primitive_projector, reciprocal_index
from primitive import divisors, multiply, rotate


M = 512
CUT = M//4
MASK = (1 << M)-1


@cache
def unit(power):
    """(1+x)^power through degree 1023, allowing signed exponents."""
    poly = 1
    for j in indices(power % (2*M)):
        poly ^= poly << (1 << j)
    return poly


def ratio(top, bottom):
    shift = (bottom & -bottom).bit_length()-1
    assert shift <= 32 and top % (1 << shift) == 0
    top = (top >> shift) & MASK
    bottom >>= shift
    result = 0
    while top:
        index = (top & -top).bit_length()-1
        result |= 1 << index
        top ^= (bottom << index) & MASK
    return result


def bases(length, odd, order, j_sum):
    """Compute both the geometric product and the additive Laurent formula."""
    scale, repeat = order//length, odd//order
    direct = unit(CUT*j_sum) & MASK
    additive = 1
    exponent = j_sum
    counts = Counter()
    V = unit(scale*CUT)
    for rho in range(1, CUT):
        if not reciprocal_index(rho):
            continue
        h = 0
        for i in range(length):
            h ^= unit(scale*rho*i)
        for _ in range(repeat):
            direct = multiply(direct, h & MASK) & MASK
        if rho >= CUT//2:
            continue
        k, reduced = divmod(length*rho, CUT)
        exponent += odd//length*k
        e = rho & -rho
        T, U = unit(scale*reduced), unit(scale*(CUT-reduced))
        f = 1 ^ unit(-scale*CUT*(k+1))
        top = multiply(f, 1 ^ V) ^ multiply(multiply(f, f), U)
        delta = ratio(top, multiply(1 ^ T, 1 ^ U))
        pole = 0
        if k % 2 == 0:
            pole = 1 << (2*CUT-e)
            counts[e] += 1
        remainder = ratio(delta ^ pole, 1 ^ pole)
        assert remainder % (1 << (2*CUT)) == 0
        additive ^= remainder
    for e, count in counts.items():
        assert count % 2 == 0
        additive ^= (comb(repeat*count, 2) % 2) << (M-2*e)
    additive = multiply(additive, unit(CUT*exponent) & MASK) & MASK
    assert additive == direct and direct % (1 << (2*CUT)) == 1
    return direct


def base_cycle(base, order, projector):
    """Send x to 1+u with u=z^w of order M in the primitive component."""
    w = order*pow(order, -1, M)
    changed = 0
    for j in indices(base):
        changed ^= unit(j)
    result = 0
    for j in indices(changed):
        result ^= rotate(projector, w*j, order*M)
    return result


def local_check(length, odd, order, stats):
    period = order*M
    projector = primitive_projector(order, M)
    plain = projector
    for n in range(1, odd*CUT):
        if n % length and reciprocal_index(n):
            plain ^= rotate(plain, n, period)
    allowed = [(rho+j*CUT, j) for rho in range(1, CUT//2) if reciprocal_index(rho)
               for j in range(odd) if (rho+j*CUT) % length]
    base = bases(length, odd, order, sum(j for _, j in allowed))
    calculated = base_cycle(base, order, projector)
    cubic_sum = 0
    chi = int(odd % 4 == 3)
    seeds = {}
    distinct = set()
    planes = {e: ((1 << period)-1)//((1 << (2*e))-1)*((1 << e)-1) << e
              for e in (1, 16)}
    for n, j in allowed:
        alpha = (j+chi) % 2
        beta = (comb(j, 2)+chi) % 2
        if not alpha and not beta:
            continue
        residue = n % order
        if residue not in seeds:
            # For t=z^(nM) of odd order dividing q, sum its positive odd
            # powers below q. Multiplication by 1+t gives the projector.
            seed = 0
            for h in range(1, order, 2):
                seed ^= rotate(projector, M*residue*h, period)
            assert seed ^ rotate(seed, M*residue, period) == projector
            seeds[residue] = seed
        inv = seeds[residue]
        for k in range(M.bit_length()-1):
            inv ^= rotate(inv, n << k, period)
        assert inv ^ rotate(inv, n, period) == projector
        quadratic = inv ^ rotate(inv, period//2, period)
        eta = quadratic if alpha else 0
        if beta:
            # Odd powers of z^n inside 1/(1+z^n) give z^n/(1+z^n)^2.
            odd_powers = quadratic & planes[n & -n]
            cubic = odd_powers ^ rotate(odd_powers, period//4, period)
            eta ^= cubic
            cubic_sum ^= cubic
        calculated ^= eta
        if odd == order:
            # Distinct integer remainders suffice, without storing full bitsets.
            key = eta % 18446744073709551557
            assert eta and key not in distinct
            distinct.add(key)
    assert calculated == plain
    assert rotate(plain ^ projector, period//2, period) == plain ^ projector
    stats["orders"] += 1
    stats["distinct primitive corrections"] += len(distinct)
    stats["cubic omissions detected"] += bool(cubic_sum)
    stats["nontrivial quarters"] += plain != projector


def phase_values(words, length, phase):
    # GF(32) with primitive polynomial X^5+X^2+1. Use a short power table.
    powers = [1]
    for _ in range(length):
        value = powers[-1] << 1
        powers.append(value ^ 37 if value & 32 else value)
    assert powers[-1] == 1 and len(set(powers)) == length
    results = {}
    for r, word in words.items():
        value = 0
        for i in indices(word):
            value ^= powers[(i*phase) % length]
        results[r] = value
    return results, powers


def nonunit_groups():
    length = 31
    D = 3*length*CUT
    rows = [r for r in range(5, D, 16) if r % 3 == 0 and r % length][:16]
    stats = Counter()
    for phase in (1, 3):
        _, powers = phase_values({}, length, phase)
        logs = {v: i for i, v in enumerate(powers[:length])}
        fourth = phase*pow(4, -1, length)

        def weight(n, v, a):
            x, y = fourth*n, fourth*v
            p, q = logs[1 ^ powers[x % length]], logs[1 ^ powers[y % length]]
            value = powers[(x-p) % length] ^ powers[(y-q) % length] ^ (a % 2)
            return powers[(fourth*a-p-q+logs[value]) % length] if value else 0

        for base in rows:
            for r in range(base, 4*D, D):
                count = 0
                for n in range(1, D, 16):
                    g = gcd(n, D)
                    if r % g:
                        continue
                    t, d = n//g, D//g
                    v = (r//g)*pow(t, -1, d) % d
                    a = (n*v-r)//D
                    direct = 0
                    for i in range(g):
                        direct ^= weight(n, v+i*d, a+i*t)
                    assert direct == weight(t, v, a)
                    stats["first-partner errors"] += direct != weight(n, v, a)
                    stats["terms"] += g
                    count += 1
                # D=3*31*128, g divides 3, all odd classes mod 16 are equal.
                assert count == (2*30*64+30*64)//8
                stats["groups"] += count
                stats["rows"] += 1
    print("grouped nonunits", dict(stats))


def projected_check(words, multiple, phase):
    length = 31
    D = length*multiple*CUT
    assert set(words) == {r for r in range(5, 4*D, 16) if r % length}
    observed, powers = phase_values(words, length, phase)
    exponent = {v: i for i, v in enumerate(powers[:length])}
    fourth = phase*pow(4, -1, length)
    logs = {n: exponent[1 ^ powers[(fourth*n) % length]] for n in range(1, length)}
    lam = {n: powers[(fourth*n-logs[n]) % length] for n in logs}

    def scale(value, power):
        return powers[(power+exponent[value]) % length] if value else 0

    stats = Counter()
    for cls in (1, 3):
        # Collect the four r+hD values from the same pair by changing a to a-h.
        total, plain, omitted = [0]*D, [0]*D, [0]*D
        other = 5*pow(cls, -1, 16) % 16
        for n in range(cls, D, 16):
            x = n % length
            if not x:
                continue
            nonunit = gcd(n, D) != 1
            for v in range(other, D, 16):
                y = v % length
                if not y:
                    continue
                a, r = divmod(n*v, D)
                power = (fourth*a-logs[x]-logs[y]) % length
                plain[r] ^= powers[power]
                omitted[r] ^= scale(lam[x] ^ lam[y], power)
                total[r] ^= scale(lam[x] ^ lam[y] ^ (a % 2), power)
                if cls == 1:
                    stats["pairs before four lifts"] += 1
                    stats["nonunit first indices"] += nonunit
        for r, expected in observed.items():
            h, i = divmod(r, D)
            value = total[i] ^ (plain[i] if h % 2 else 0)
            result = scale(value, -fourth*h)
            if cls == 3:
                stats["wrong class errors"] += result != expected
                continue
            assert result == expected, (r, result, expected)
            stats["reads"] += 1
            stats["nonzero"] += bool(expected)
            stats["parity omission errors"] += scale(omitted[i], -fourth*h) != expected
    print("projected quarter", multiple, phase, dict(stats))


def local_checks():
    stats = Counter()
    for length in (31, 63):
        for multiple in (1, 3):
            odd = length*multiple
            for order in divisors(odd):
                if order//gcd(order, multiple) == length:
                    local_check(length, odd, order, stats)
    print("local quarters", dict(stats))
    for p in (7, 337):
        r = -5*pow(16, -1, p) % p
        assert pow(-r, (p-1)//2, p) == p-1
        if p == 337:
            assert pow(r, (p-1)//2, p) == p-1


if __name__ == "__main__":
    if len(argv) == 1:
        local_checks()
    elif argv[1] == "--groups":
        nonunit_groups()
    else:
        data = check_output([argv[1], argv[2]], text=True)
        words = {int(r): int(w, 16) for r, w in (line.split() for line in data.splitlines())}
        for phase in (1, 3):
            projected_check(words, int(argv[2]), phase)
