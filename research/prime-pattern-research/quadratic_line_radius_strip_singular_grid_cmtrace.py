"""Reciprocal CM power sums from Jacobi coefficients at levels one and two."""

from collections import Counter, defaultdict
from functools import cache
from math import comb, isqrt

from flint import nmod_poly

from quadratic_line_radius_strip_singular_grid_alltheta import field_rows
from quadratic_line_radius_strip_singular_grid_blocktheta import POLYNOMIALS


SIZE = 5
MOD = 1 << (12*SIZE+1)


def euler(limit, step=1):
    series = [1]+[0]*limit
    for j in range(1, isqrt(limit)+1):
        for sign in (-1, 1):
            index = step*j*(3*j+sign)//2
            if index <= limit:
                series[index] = (-1)**j
    return nmod_poly(series, MOD)


def inverse(poly, length):
    result = nmod_poly([1], MOD)
    precision = 1
    while precision < length:
        precision = min(2*precision, length)
        error = (poly.truncate(precision)*result).truncate(precision)
        result = (result*(2-error)).truncate(precision)
    return result


def seed_series(maximum):
    """Generate only the three needed Jacobi sections, modulo 2^61."""
    limit = (25*maximum+1)//4
    even_limit = 4*maximum
    fricke_limit = (25*maximum+1)//8
    e4 = [1]+[0]*limit
    for d in range(1, limit+1):
        term = 240*d**3
        for j in range(d, limit+1, d):
            e4[j] += term
    euler_one = euler(limit)
    common = (nmod_poly(e4, MOD)*inverse(euler_one**6, limit+1)).truncate(limit+1)
    odd = [1]+[0]*limit
    even = [0]*(even_limit+1)
    for j in range(1, isqrt(limit)+1):
        odd[j*j] = 2
    for j in range(isqrt(even_limit)+1):
        if j*(j+1) <= even_limit:
            even[j*(j+1)] = 2
    t_odd = (common*nmod_poly(odd, MOD)).truncate(limit+1)
    t_even = (common.truncate(even_limit+1)*nmod_poly(even, MOD)).truncate(even_limit+1)

    eisenstein = [1]+[0]*fricke_limit
    for d in range(1, fricke_limit+1, 2):
        for j in range(d, fricke_limit+1, d):
            eisenstein[j] += 24*d
    numerator = nmod_poly(eisenstein, MOD)*euler_one.truncate(fricke_limit+1)
    denominator = euler(fricke_limit, 2)**2
    k_odd = (numerator*inverse(denominator, fricke_limit+1)).truncate(fricke_limit+1)
    return t_odd, t_even, k_odd


def conversion():
    """The nonconstant coefficients of P_(2m)(X)-P_m(X), then their inverse."""
    rows = [[0]*SIZE for _ in range(SIZE)]
    for r in range(1, SIZE+1):
        # h^(-r) = q^r prod (1+q^d)^(24r), needed through q^(2*SIZE).
        series = [0]*(2*SIZE+1)
        series[r] = 1
        for d in range(1, 2*SIZE+1-r):
            for j in range(2*SIZE, d-1, -1):
                series[j] += sum(comb(24*r, k)*series[j-d*k] for k in range(1, j//d+1))
        for m in range(1, SIZE+1):
            entry = m*(2*series[2*m]-series[m])
            assert entry % r == 0
            rows[m-1][r-1] = entry//r
    augmented = [row+[int(i == j) for j in range(SIZE)] for i, row in enumerate(rows)]
    for j in range(SIZE):
        pivot = next(i for i in range(j, SIZE) if augmented[i][j] % 2)
        augmented[j], augmented[pivot] = augmented[pivot], augmented[j]
        scale = pow(augmented[j][j], -1, MOD)
        augmented[j] = [value*scale % MOD for value in augmented[j]]
        for i in range(SIZE):
            if i != j:
                factor = augmented[i][j]
                augmented[i] = [(a-factor*b) % MOD for a, b in zip(augmented[i], augmented[j])]
    return [row[SIZE:] for row in augmented]


def evaluator(maximum):
    t_odd, t_even, k_odd = seed_series(maximum)
    transform = conversion()

    def t(d):
        return -int(t_odd[(d+1)//4]) if d % 2 else int(t_even[d//4])

    def k(d):
        return -int(k_odd[(d+1)//8])

    def hecke(seed, p, d):
        symbol = pow(-d, (p-1)//2, p)
        if symbol == p-1:
            symbol = -1
        lower = p*seed(d//(p*p)) if d % (p*p) == 0 else 0
        return seed(d*p*p)+symbol*seed(d)+lower

    @cache
    def moments(d):
        assert 0 < d <= maximum and d % 8 == 7
        t1, k1 = t(d), k(d)
        t2, k2 = t1+t(4*d), 2*t1-k1
        t4, k4 = t2+t(16*d), 2*t2-k2
        delta = [t1-k1, t2-k2, hecke(t, 3, d)-hecke(k, 3, d),
                 t4-k4, hecke(t, 5, d)-hecke(k, 5, d)]
        bits = []
        for r, row in enumerate(transform, 1):
            value = sum(a*b for a, b in zip(row, delta)) % MOD
            assert value % (1 << (12*r)) == 0
            bits.append((value >> (12*r)) & 1)
        diagonal = [(value >> (12*r)) & 1 for r, value in enumerate(delta, 1)]
        return bits, diagonal

    return moments


def field_moments(n, maximum):
    """The direct affine control indexes b with a=b^3."""
    q = 1 << n

    def mul(a, b):
        value = 0
        while b:
            if b & 1:
                value ^= a
            b >>= 1
            a <<= 1
            if a & q:
                a ^= POLYNOMIALS[n]
        return value

    rows = defaultdict(lambda: [0]*(maximum+1))
    for b, x in enumerate(field_rows(n, Counter()), 1):
        row = rows[4*q-x*x]
        row[0] += 1
        a = mul(b, mul(b, b))
        power = 1
        for i in range(1, maximum+1):
            power = mul(power, a)
            row[i] ^= power
    return rows


def primitive(d, evaluate):
    bits = evaluate(d)[0].copy()
    for g in range(3, isqrt(d)+1, 2):
        if d % (g*g) == 0:
            for i, bit in enumerate(primitive(d//(g*g), evaluate)):
                bits[i] ^= bit
    return bits


def delta_words(evaluate, maximum):
    """Determine the fixed polynomials from their triangular initial coefficients."""
    mask = (1 << (maximum+1))-1

    def multiply_delta(word, step):
        result = 0
        for k in range(1, isqrt(maximum//step)+1, 2):
            result ^= word << (step*k*k)
        return result & mask

    power = 1
    for step in (1, 2, 4):
        power = multiply_delta(power, step)
    columns = {}
    for j in range(1, SIZE**2+1):
        columns[8*j-1] = power
        power = multiply_delta(power, 8)

    words = {}
    for i in (1, 3, 5):
        word = 0
        terms = []
        for m in range(7, 8*i*i, 8):
            if (word >> m) & 1 != evaluate(m)[0][i-1]:
                word ^= columns[m]
                terms.append(m)
        assert i != 1 or terms == [7]
        checks = 0
        for d in range(8*i*i+7, 2048, 8):
            assert (word >> d) & 1 == evaluate(d)[0][i-1], (i, d)
            checks += 1
        print("Moment, Delta powers, later checks", i, terms, checks)
        words[i] = word
    return words


def dual_words(maximum, limit):
    """Use the divisor formula for T_m and invert Delta/q by binary Frobenius."""
    order = 1 << maximum.bit_length()
    bound = max(limit, maximum**2)
    mask = (1 << (bound+1))-1
    columns = [1]
    for _ in range(4*maximum+3):
        word = 0
        for k in range(1, isqrt(bound)+1, 2):
            word ^= columns[-1] << (k*k)
        columns.append(word & mask)

    @cache
    def hecke(m, a):
        # The coefficient at u reads Delta^a only up to u*m.
        source = columns[a] & ((1 << (maximum*m+1))-1)
        out = 0
        for d in range(1, m+1, 2):
            if m % d == 0:
                for u in range(d, maximum+1, d):
                    out ^= ((source >> (u*m//(d*d))) & 1) << u
        return out

    words = {}
    for i in range(1, maximum+1, 2):
        result = 0
        control = 0
        for a in range((i+1)//2, i+1):
            b = 2*a-i
            for m in range(1, b+1, 2):
                if columns[order-b] >> (order-m) & 1:
                    result ^= hecke(m, a)
            control ^= hecke(b, a)

        result &= (1 << (i+1))-1
        control &= (1 << (i+1))-1
        powers = []
        word = 0
        for s in range(1, i+1):
            if result >> s & 1:
                result ^= columns[s] & ((1 << (i+1))-1)
                powers.append(8*s-1)
                word ^= columns[8*s-1]
        assert not result and powers[-1] == 4*i+3, (i, result, powers)
        if i in (1, 3, 5):
            assert powers == {1: [7], 3: [7, 15], 5: [7, 23]}[i]
        reconstructed = 0
        for k in powers:
            reconstructed ^= columns[(k+1)//8] & ((1 << (i+1))-1)
        words[i] = (word, columns[4*i+3], control != reconstructed)
        if i in (7, 9, 31, 63):
            print("Dual formula", i, powers)
    return words


def check(heights, evaluate, words, dual):
    counts = Counter()
    for n in heights:
        for d, (size, *actual) in field_moments(n, max(dual)).items():
            predicted, diagonal = evaluate(d)
            assert predicted == actual[:SIZE], (n, d, predicted, actual[:SIZE])
            assert predicted[0] == size % 2 * int(d % 16 == 7)
            for i, word in words.items():
                assert actual[i-1] == (word >> d) & 1
            for i, (word, leading, _) in dual.items():
                assert actual[i-1] == (word >> d) & 1, (i, n, d)
                split = "early" if i <= 31 else "late"
                counts[split+" dual checks"] += 1
                counts[split+" leading errors"] += int(actual[i-1] != (leading >> d) & 1)
            counts["classes"] += 1
            counts["parameters"] += size
            counts["even classes"] += int(size % 2 == 0)
            counts["square cofactors"] += any(d % (g*g) == 0 for g in range(3, isqrt(d)+1, 2))
            simplified = primitive(d, evaluate)
            for index in (2, 4):
                counts[f"S{index+1} ones"] += actual[index]
                counts[f"S{index+1} even ones"] += (size % 2 == 0)*actual[index]
                counts["first only errors"] += int(actual[index] != predicted[0])
                counts["primitive errors"] += int(actual[index] != simplified[index])
                counts["diagonal errors"] += int(actual[index] != diagonal[index])
    print(heights, dict(counts))
    return counts


if __name__ == "__main__":
    evaluate = evaluator(4*(1 << 11)-1)
    words = delta_words(evaluate, 4*(1 << 11)-1)
    dual = dual_words(63, 4*(1 << 11)-1)
    print("Bare T_b errors", [sum(dual[i][2] for i in indices)
                              for indices in (range(1, 32, 2), range(33, 64, 2))])
    totals = check((3, 5, 7), evaluate, words, dual)+check((9, 11), evaluate, words, dual)
    for key in ("first only errors", "primitive errors", "diagonal errors",
                "early leading errors", "late leading errors"):
        assert totals[key] > 0
