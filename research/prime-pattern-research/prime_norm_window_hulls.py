"""Exact short polynomials, convex address tests and centered section checks."""

from collections import Counter
from itertools import product
from math import comb, factorial, isqrt, log2, pi, sin
from random import Random

from flint import fmpz_mat, fmpz_mpoly_ctx, fmpz_poly
import numpy as np

from prime_norm_window_strips import R, f, b
from prime_norm_window_zero import pascal, submasks, xor_sum

FRAME = fmpz_mpoly_ctx.get(("s", "u"))
S, U = FRAME.gens()


def shape(degree, mode):
    if mode == "single":
        return 2*degree+1, degree**2, degree, 0
    if mode == "shared":
        a = degree * (degree+1) * (2*degree+1) // 6
        return (degree+1)**2, a, degree*(degree+1)//2, a
    # Consecutive even (odd) spatial degrees from 0 (1) up to degree.
    steps, odd = divmod(degree, 2)
    count = steps+1
    total = steps * count // 2
    squares = steps * count * (2*steps+1) // 6
    b1 = degree*count - 2*total
    a = degree**2*count - 4*degree*total + 4*squares
    j = (2*degree+1)*total - 4*squares
    assert b1 == count*(steps+odd)
    return 2*b1+count, a, b1, j


def segment_bits(r, degree, mode, rank_bits=16):
    size, a, b1, j = shape(degree, mode)
    # The weighted L1 bound uses sqrt(size) and the classical LLL length factor.
    debit4 = 82*(a+b1) + 4*j*rank_bits + size*(size-1 + 2*(size-1).bit_length())
    return (4*a*r - debit4 - 1) // (4*(2*a+b1))


def dimensions():
    for d in range(1, 32):
        for mode, step in (("single", d+1), ("shared", 1), ("fixed", 2)):
            rows = [(j, d-step*j) for j in range(d//step+1)]
            assert shape(d, mode) == (sum(2*k+1 for j, k in rows), sum(k*k for j, k in rows),
                                      sum(k for j, k in rows), sum(j*(2*k+1) for j, k in rows))
    for mode in ("single", "shared", "fixed"):
        grid = [(segment_bits(R, d, mode), d) for d in range(1, 65537)]
        if mode == "fixed":
            grid = [(bits, d) for bits, d in grid if 2*bits >= 159847034]
        length, d = max(grid, key=lambda pair: pair[0])
        print("cut", mode, grid[:3], "best", length, d, shape(d, mode)[0], R-length)
    assert 2**(R-15-3*55365463) == 1


def basis_rows(degree, mode, base, jump, p0, q0, length, n):
    norm = p0*p0 + 2*q0*q0
    assert (base+norm) % 2 == jump % 2 == 0
    constant = (base+norm)//2
    linear = U + constant + (jump//2)*S
    residual = (base + jump*S)*norm - linear**2
    size, a, b1, rank_power = shape(degree, mode)
    step = degree+1 if mode == "single" else 1
    keys = [(j, k, h) for j in range(degree//step + 1)
            for k in range(degree-step*j+1) for h in range(min(k, 1)+1)]
    bound_u = 2**20 * length**2
    bound_v = 2**20 * length * (1 << (base.bit_length()//2))
    weights = [n**j * bound_u**(k-h) * bound_v**h for j, k, h in keys]
    assert len(keys) == size
    rows = []
    for j, k, h in keys:
        # The represented source monomial is s^j p^(k-h) q^h.
        left, right = S**j, FRAME.constant(0)
        if h:
            left, right = q0*linear*left, p0*left
        for _ in range(k-h):
            left, right = (p0*linear*left - q0*residual*right,
                           p0*linear*right - 2*q0*left)
        row = {}
        for flag, poly in enumerate((left, right)):
            for (s_exp, u_exp), value in poly.to_dict().items():
                row[s_exp, u_exp+flag, flag] = int(value)*norm**(degree-k)
        assert set(row).issubset(keys)
        rows.append([row.get(key, 0)*w for key, w in zip(keys, weights)])
    matrix = fmpz_mat(rows)
    determinant = (norm**(degree*size - (a+b1)//2) * bound_u**a
                   * bound_v**b1 * n**rank_power)
    assert abs(matrix.det()) == determinant
    return keys, weights, matrix, norm**degree


def clean_at_rank(source, keys, rank):
    # Factor out every common (s-rank) before specializing.
    coefficients = {}
    for value, (j, k, h) in zip(source, keys):
        coefficients.setdefault((k, h), []).append(int(value))
        assert j+1 == len(coefficients[k, h])
    polynomials = {key: fmpz_poly(values) for key, values in coefficients.items()}
    factor = fmpz_poly([-rank, 1])
    removed = 0
    while not any(poly(rank) for poly in polynomials.values()):
        assert any(polynomials.values())
        polynomials = {key: poly // factor for key, poly in polynomials.items()}
        removed += 1
    p = fmpz_poly([0, 1])
    a, b1 = fmpz_poly([]), fmpz_poly([])
    for (k, h), poly in polynomials.items():
        if h:
            b1 += poly(rank)*p**(k-1)
        else:
            a += poly(rank)*p**k
    return a, b1, removed


def recover(source, keys, rank, label):
    a, b1, removed = clean_at_rank(source, keys, rank)
    eliminant = 2*a*a - fmpz_poly([label, 0, -1])*b1*b1
    assert eliminant
    result = set()
    for value, _ in eliminant.roots():
        p = int(value)
        rem = label-p*p
        if rem < 0 or rem % 2:
            continue
        q = isqrt(rem//2)
        if 2*q*q == rem:
            for signed in (q, -q):
                if a(p)+signed*b1(p) == 0:
                    result.add((p, signed))
    return result, removed


def plant(r, degree, mode, second, positive, rank, stats, double=False, regular=False, shift=0):
    t = 1 << r
    n = 8 if mode == "shared" else 1
    stride = 1 << (9*r//10)
    jump = 72*stride if mode == "shared" else 0
    length = 1 << segment_bits(r, degree, mode, 3)
    rng = Random(265000 + 100 * degree + 10 * second + positive)
    x = t//24 if second else t//12
    v = t//26 if second else t//64
    if not regular:
        x += rng.randrange(t//4096)
        v += rng.randrange(t//4096)
    if not positive:
        x, v = -x, -v
    p, q = 12*x+3, 18*v-2
    if double:
        v = (t//56) | 1
        q = 18*v-2
        p = 3*(q+stride-11)
        x = (p-3)//12
        assert p % 12 == 3
    base = p*p+2*q*q-rank*jump+72*shift
    assert t*t <= base-jump*n//2 and base+jump*n//2 < 2*t*t
    assert (abs(4*x+1) < t//4) == second
    # Build the common frame using just the segment and the upper rank.
    top = (base + jump*(n-1-n//2) - 17)//72
    if second:
        left = x//length * length
        root = isqrt(1+9*(top-f(left)))
        center = (1+(root if positive else -root))//9
        p0, q0 = 12*left+3, 18*center-2
    else:
        left = v//length * length
        root = isqrt(1+8*(top-b(left)))
        center = ((root if positive else -root)-1)//4
        p0, q0 = 12*center+3, 18*left-2
    keys, weights, matrix, scale = basis_rows(degree, mode, base, jump, p0, q0, length, n)
    reduced, transform = matrix.lll(transform=True)
    assert reduced == transform * matrix
    small = [i for i, row in enumerate(reduced.tolist()) if sum(map(abs, row)) < scale]
    assert small
    if shift:
        assert len(small) == len(keys)
        stats["empty"] += 1
        return
    targets = [(p, q, rank)]
    if double:
        targets.append((p+12, q-18, rank+1))
    for point_p, point_q, s in targets:
        assert point_p**2+2*point_q**2 == base+jump*s
        u = p0*point_p + 2*q0*point_q - (p0*p0+2*q0*q0+base+jump*s)//2
        v1 = p0*point_q - q0*point_p
        vector = [s**j * point_p**(k-h) * point_q**h for j, k, h in keys]
        lifted = [s**j * u**(k-h) * v1**h for j, k, h in keys]
        assert all(abs(value) <= w for value, w in zip(lifted, weights))
        for i in small:
            origin = transform.tolist()[i]
            row = reduced.tolist()[i]
            assert all(y % w == 0 for y, w in zip(row, weights))
            assert sum(y*x1 for y, x1 in zip(origin, vector)) == 0
            assert sum((y//w)*x1 for y, w, x1 in zip(row, weights, lifted)) == 0
        source = transform.tolist()[small[0]]
        sites, _ = recover(source, keys, s, base+jump*s)
        assert (point_p, point_q) in sites
        stats["wrong sign"] += (point_p, -point_q) not in sites
        stats["sites"] += 1
        if mode == "shared" and s:
            stats["lost rank"] += (point_p, point_q) not in recover(source, keys, 0, base)[0]
        if len(small) == len(keys)-1:
            stats["unique"] += 1
            # Column missing from the transformed row basis gives its null vector.
            missing = next(j for j in range(len(keys)) if j not in small)
            inverse = transform.inv()
            assert all(inverse[j, missing] == y*inverse[0, missing] for j, y in enumerate(vector))
    if double:
        assert len(small) < len(keys)-1
        stats["double"] += 1
    stats["lattices"] += 1
    stats["short rows"] += len(small)


def polynomial_tests():
    stats, old = Counter(), Counter()
    for degree, second, positive in product((2, 3), (False, True), (False, True)):
        for control, regular in ((stats, False), (old, True)):
            plant(480, degree, "single", second, positive, 0, control, regular=regular)
            plant(640, degree, "shared", second, positive, -4 if positive else 3,
                  control, regular=regular)
        plant(640, degree, "shared", second, positive, -4 if positive else 3, stats, shift=751)
    for d in (2, 3):
        plant(640, d, "shared", False, True, -1, stats, double=True)
        plant(640, d, "shared", False, True, -1, old, double=True, regular=True)
    keys = [(0, 1, 0), (0, 1, 1), (1, 1, 0), (1, 1, 1)]
    result, removed = recover([10, -6, -5, 3], keys, 2, 59)
    assert removed == 1 and (3, 5) in result
    print("polynomials", dict(stats), "regular", dict(old))
    assert stats["wrong sign"] and stats["lost rank"] and stats["unique"]


def rotations():
    tests = 0
    for degree, prime in product(range(1, 19), (2, 3, 5, 7, 11, 13, 17, 19, 41, 79)):
        points = [36*j for j in range(4*degree+1) if (1+2*(36*j)**2) % prime][:2*degree+1]
        assert len(points) == 2*degree+1
        denominator = 36**(2*degree)*factorial(4*degree)
        for t in points:
            divisor = 1
            for other in points:
                if other != t:
                    divisor *= t-other
            assert denominator % divisor == 0
            p, q = 15, 16
            x = (1-2*t*t)*p - 4*t*q
            y = 2*t*p + (1-2*t*t)*q
            d = 1+2*t*t
            assert x*x+2*y*y == (p*p+2*q*q)*d*d
            assert (x-3*d) % 12 == (y+2*d) % 18 == 0
            tests += 1
    print("integral interpolation", tests)


def persistent_witnesses():
    scale, n, stride = 2**45, 8, 2**30
    start = (scale**2+54)//72
    top = start + (n-1)*stride
    length = 1 << 14
    stats = Counter()
    for j in range(24):
        v0 = scale//128 + j*131071*length
        center = (isqrt(1+8*(top-b(v0)))-1)//4
        slope = 4*center+1
        constant = top-f(center)-b(v0)
        found = None
        for u in range(length):
            raw = constant-(18*v0-2)*u
            for rank in range(n):
                z, slack = divmod(raw+(rank-n+1)*stride, slope)
                if 16*length**2 <= slack <= 4000*length**2:
                    found = (v0+u, center+z, rank)
                    break
            if found:
                break
        assert found
        v, x, i = found
        error = start+i*stride-f(x)-b(v)
        assert 0 < error < 4000*length**2
        stats["false points"] += 1
        for size_bits in range(14, 43):
            width = 1 << size_bits
            left = v//width*width
            normal = (isqrt(1+8*(top-b(left)))-1)//4
            slack = (start+i*stride-b(left)-f(normal)-(18*left-2)*(v-left)
                     -(4*normal+1)*(x-normal))
            assert 0 <= slack <= 4096*width**2 and abs(x-normal) <= 20*width
            stats["ancestors"] += 1
    print("affine", dict(stats))


def conic_controls():
    stats = Counter()
    for j in range(1, 5):
        k = 1 << j
        m, step = 2*k*k, 4*k*k
        modulus = m*step
        for target in range(11):
            for v in range(m):
                x = 0
                for bit in range(modulus.bit_length()-1):
                    x += (target-b(v)-f(x)) & (1 << bit)
                assert (f(x)+b(v)-target) % modulus == 0
                if ((4*x+1)*k + 18*v-2) % m == 0:
                    break
            else:
                raise AssertionError("missing slope")
            for h, l in product(range(-2, 3), repeat=2):
                assert (f(x+step*k*h) + b(v+step*(h+2*k*l))) % modulus == target
                stats["dyadic"] += 1
    # Integrate the periodic frequency majorant, checking the n=0 and n!=0 tails.
    for ratio in (.125, .51, 2.2, 4.1):
        for n in (1, 2, 7):
            total = 0
            for j in range(1024):
                theta = (j+.5)/1024
                total += sum(min(1, (ratio/(m-theta*n))**2) for m in range(-40, 49))
            assert total/1024 <= 4*ratio + .0001
            stats["angular"] += 1
        assert 2*sum(min(1, (ratio/m)**2) for m in range(1, 1000)) <= 4*ratio
        for j in range(1, 9):
            # A translated tent has the same Fourier magnitude.
            integral = sum((1-abs(x/512))*np.exp(2j*pi*j*(x/512+.173)*ratio)
                           for x in range(-511, 512))/512
            assert abs(abs(integral)-(sin(pi*j*ratio)/(pi*j*ratio))**2) < .00002
            stats["tents"] += 1
    high = 159847018
    l = 135976900
    first = log2(33*48)+2063687+1.5*high+R-3*l+4
    second = log2(33*4)+2063687+high/2+34000-l+5
    assert first < -67 and second < -53000000
    d = 750000
    assert 67+log2(48*d)+l+40*(d-1) < R-10
    assert 366*3/8192 + 2**-30 < .135
    print("directional", dict(stats), first, second)


def odd_cubes(rows, bits):
    if not bits:
        return rows[0]
    middle = 1 << (bits-1)
    left, right = rows[:middle], rows[middle:]
    return sum(odd_cubes(x, bits-1) for x in (left, right, [a ^ b for a, b in zip(left, right)]))


def scalar_sections():
    stats = Counter()
    rng = Random(265)
    for bits in range(1, 5):
        a = 1 << bits
        period, order = 8*a, 5*a-1
        rows = list(pascal(period))
        for _ in range(32):
            pairs = [(rng.randrange(period), rng.randrange(period)) for _ in range(11)]
            pairs.extend([pairs[0], pairs[0]])
            table = [[0]*a for _ in range(a)]
            for left, right in pairs:
                delta = (left+right+1) % a
                high = (left+right-delta) % period
                table[delta][right % a] ^= (rows[high] >> order) & 1
            totals = [xor_sum(row) for row in table]
            answers = []
            for offset in range(a):
                values = []
                for j in range(a):
                    direct = 0
                    for left, right in pairs:
                        lrow, rrow = rows[(left-offset) % period], rows[(right+offset) % period]
                        direct ^= xor_sum(((rrow >> b1) & (lrow >> (order-b1))) & 1
                                          for b1 in range(j, order+1, a))
                    folded = xor_sum(table[h][((j | h)-offset) % a] for h in range(a))
                    assert direct == folded
                    stats["entries"] += 1
                    values.append(folded)
                answers.append(values)
            assert sum(map(sum, answers)) >= odd_cubes(totals, bits)
            for mask in range(a):
                column = [xor_sum(row[j] for j in range(a) if j & mask == mask) for row in answers]
                highest = xor_sum(totals[h] for h in submasks(mask))
                coefficients = [xor_sum(column[s] for s in submasks(k)) for k in range(a)]
                assert coefficients[mask] == highest and not any(coefficients[mask+1:])
                stats["pivots"] += 1
            for low in range(bits):
                for start in range(1 << low):
                    part = [answers[t] for t in range(start, a, 1 << low)]
                    grouped = [[xor_sum(row[j:j+(1 << low)]) for j in range(0, a, 1 << low)]
                               for row in part]
                    assert sum(map(sum, grouped)) >= odd_cubes(totals[::1 << low], bits-low)
                    stats["folds"] += 1
            stats["unequal origins"] += min(map(sum, answers)) < max(map(sum, answers))
    assert stats["unequal origins"]
    rate = 1/(.03240017066179*(2*R+1)*np.log(2))
    def bias(k):
        step = round(38690/k)
        x = 8*k*step*rate
        return x*(1-1e-6-2**-23) - (12.05153+7.382/(2*step))*x*x - 1e-12
    gap = min(bias(k) for k in range(256, 513))
    assert gap > .0206
    power = comb(110730963, 8)
    survival = 1-((1-.0206)**24+1/power)/(1-2**-11)**2
    print("section table", dict(stats), gap, survival, log2(power)-12, log2(power)-20)


if __name__ == "__main__":
    dimensions()
    polynomial_tests()
    rotations()
    persistent_witnesses()
    conic_controls()
    scalar_sections()
