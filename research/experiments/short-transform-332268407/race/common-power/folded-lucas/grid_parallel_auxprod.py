"""Reduced eta/unitary readout, plus a finite binary-section obstruction."""
from collections import defaultdict
from itertools import combinations
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz, nmod_poly
from grid_parallel_auxread import local, read, recover

MODULUS = 1 << 62
TAG_BITS = 16
TAG = 1 + (1 << TAG_BITS)


def eta_coefficients(limit):
    """Positive signed divisor sums by two Jacobi logarithmic derivatives."""
    result = nmod_poly([], MODULUS)
    for shift, sign in ((1, -1), (5, 1)):
        theta = [0] * (limit+1)
        radius = isqrt(limit//6)+2
        for k in range(-radius, radius+1):
            degree = 6*k*(k-1) + shift*k
            if degree <= limit:
                theta[degree] = -1 if k % 2 else 1
        series = nmod_poly(theta, MODULUS)
        derivative = series.derivative()
        ratio = derivative.mul_low(series.inverse_series_trunc(limit), limit)
        result += sign * ratio
    return [0] + [int(result[i]) for i in range(limit)]


def unitary_weights(limit, delta):
    """Expand the binomial theorem for the unitary divisor convolution."""
    weights = [0] * (limit+1)

    def visit(product, start, depth, falling):
        weights[product] = (weights[product] + falling) % MODULUS
        following = falling * (delta-depth) % MODULUS
        if not following:
            return
        # The blocks are pairwise coprime integers >1, in increasing order.
        for block in range(start, limit//product+1, 2):
            if gcd(block, 3*product) == 1:
                visit(product*block, block+2, depth+1, following)

    visit(1, 5, 0, 1)
    return weights


def dilate(base, delta):
    """All coefficients of the tilted series on indices coprime to six."""
    limit = len(base)-1
    total = [0] * (limit+1)
    weights = unitary_weights(limit, delta)
    for c, weight in enumerate(weights):
        if not weight:
            continue
        for i in range(1, limit//c+1, 2):
            if i % 3:
                total[c*i] += weight * base[i]
    return [v % MODULUS for v in total]


def benchmark():
    labels = [1 + 16*j*j for j in (1, 5, 7, 11, 13)]
    limit = 17*2705
    batches = [group for size in range(1, len(labels)+1)
               for group in combinations(labels, size) if prod(group) <= limit]
    delta = -8*TAG
    start = process_time()
    base = eta_coefficients(limit)
    middle = process_time()
    total = dilate(base, delta)
    end = process_time()
    for n in range(1, limit+1, 2):
        if n % 3:
            expected = local(dict(fmpz(n).factor()), delta)
            assert (base[n], total[n]) == tuple(int(v % MODULUS) for v in expected)
    for group in batches:
        n = prod(group)
        count, _ = read(base[n], total[n], 1)
        assert count == sum(fmpz(v).is_prime() for v in group)
    n = 17*401
    count, word = read(base[n], total[n], 52)
    assert count == 2 and recover(count, TAG_BITS, 52, 3, fmpz(word)) == [1, 5]
    # Include a reduced example from the quadratic-in-R family, W=1+144 R.
    shaped = 1 + 16*(1+144*16)
    assert read(base[shaped], total[shaped], 1)[0] == 0
    assert not fmpz(shaped).is_prime()
    print("Grid batches, shaped composite, simultaneously located j",
          len(batches), shaped, [1, 5])
    print("Coefficient range, eta CPU, unitary CPU",
          limit, round(middle-start, 6), round(end-middle, 6))
    repeat = 5000
    begin = process_time()
    for _ in range(repeat):
        hits = [n for n in labels if pow(3, n//2, n) == n-1]
    direct = (process_time()-begin)/repeat
    assert hits == [17, 401]
    print("Five direct Euler powers CPU, recurrence/direct ratio",
          round(direct, 9), round((end-start)/direct))


def matrix_control():
    """Construct an actual identity submatrix with independently factored entries."""
    q, m, t = 41, 9, 25
    root = next(x for x in range(1, 1 << (m-1), 2)
                if (q*x*x-1) % (1 << m) == 0)
    stride = 1 << (t+1)
    groups = defaultdict(list)
    for x in range((1 << t)+root, 2 << t, 1 << (m-1)):
        if gcd(x, 15*q) != 1:
            continue
        high, low = divmod(q*x*x, stride)
        group = groups[high % (15*q*q)]
        group.append((high, low))
        if len(group) == 8:
            break
    assert len(group) == 8
    for i, (high, _) in enumerate(group):
        for j, (_, low) in enumerate(group):
            n = high*stride+low
            assert n % (1 << m) == 1 and n % 24 == 17 and gcd(n, 30) == 1
            f, u = local(dict(fmpz(n).factor()), -(1 << (m-1)))
            assert f % 16 == u % 16 == 8*(i == j)
    print("Verified F and U identity matrix order", len(group))


def compressed_control():
    """Check z -> F(1+2^m L z) for a squarefree composite multiplier."""
    d, m, ell, t = 17*73, 10, 5, 31
    step = (1 << m)*ell
    k = t-m-ell.bit_length()
    block = 1 << k
    start = 1 << t
    x0 = next(x for x in range(start+1, start+step, 2) if (d*x*x-1) % step == 0)
    classes = defaultdict(list)
    first = next(i for i in range(8) if ((d*(x0+i*(step//2))**2-1)//step) % 8 == ell)
    for i in range(first, block, 8):
        x = x0+i*(step//2)
        if gcd(x, 3*d) != 1:
            continue
        high, low = divmod((d*x*x-1)//step, block)
        group = classes[high % (3*d)]
        # Greedy compatible choices suffice for this small control.
        if any(gcd((1+step*(a*block+low))//d, d) != 1 or
               gcd((1+step*(high*block+b))//d, d) != 1 for a, b in group):
            continue
        group.append((high, low))
        if len(group) == 8:
            break
    assert len(group) == 8
    for i, (high, _) in enumerate(group):
        for j, (_, low) in enumerate(group):
            z = high*block+low
            n = 1+step*z
            assert z % 8 == ell and n % 24 == 17 and n % ell == 1
            f, u = local(dict(fmpz(n).factor()), -(1 << (m-1))*ell**2)
            assert f % 64 == u % 64 == 32*(i == j)
    print("Verified compressed F and U identity matrix order", len(group))


def full_bounds():
    q, m, t = 2_000_153, 160_044_210, 166_096_395
    assert fmpz(q).is_prime() and q % 48 == 41 and 2_000_000 < q < 1 << 21
    assert 2*t+20 == 332_192_810 and 2*(t+1)+21 == 332_192_813
    k = t+1-m
    ell = 3_026_094
    # The period is 3Pq, and P divides L.
    assert (3*q).bit_length()+ell < k-1
    assert 2_000_153 < 1 << 21
    rank_exponent = k-22-ell-(3*q*q).bit_length()
    assert rank_exponent == 3_026_026
    print("Split after low bits, log2 rank floor", t+1, rank_exponent)
    primes = 148_931
    pbits = 2_883_351
    dlimit = 1_600_000
    assert 1+pbits < 1 << 22
    assert dlimit-26 > primes+(pbits+1)//2+22+1
    log_d = dlimit-1
    k_min = 166_096_405-log_d//2-m-ell
    omega_max = dlimit//20
    compressed = k_min-5-(dlimit+2)-2*omega_max
    assert compressed == 466_095
    print("Compressed split min, log2 rank floor", k_min, compressed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    full_bounds()
    matrix_control()
    compressed_control()
    benchmark()
