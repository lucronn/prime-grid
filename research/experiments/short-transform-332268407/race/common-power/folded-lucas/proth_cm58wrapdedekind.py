"""Short floor-sum bounds and exact logarithmic readouts of the common window."""

from fractions import Fraction
from math import comb, gcd
from time import process_time

from flint import ctx, fmpz

from proth_cm58wraplogwindow import alias, weight


def constants():
    m = 332_192_807
    high = 948_967_414
    omega = (m+63)//29
    assert 18*omega*4 < high
    assert 29*comb(17, 8) > 5*2**17
    # Cancel the common power of two before doing the height comparison.
    assert (3 << ((m+28)//2-128-166_096_284)) > 4*17
    # 18^100 < 2^417. This avoids logarithms of the target-size bounds.
    assert 18**100 < 2**417
    r = 39_800_000
    assert (17*r).bit_length()+417*(r//100) < (m+28)//2


def derivative(sequence, step):
    for _ in range(17):
        sequence = [sequence[(i+step) % len(sequence)]-x for i, x in enumerate(sequence)]
    return sequence


def difference_checks():
    checked = 0
    for n, step, width in ((425, 3, 16), (3713, 29, 64), (14849, 29, 256)):
        assert gcd(step*width, n) == 1
        for p, a in fmpz(n).factor():
            p = int(p)
            q = p**a
            base = [sum(x % p**j == 0 for j in range(1, a+1)) for x in range(q)]
            grid = [0]*q
            radius = 8*width-7
            for j in range(-radius, radius+1):
                grid[j % q] += weight(width, j)
            # Log-prime coefficient of the translated convolution, by direct shifts.
            window = [sum(v*grid[(i-j) % q] for j, v in enumerate(base) if v)
                      for i in range(q)]
            for sequence in (base, window):
                support = sum(v != 0 for v in derivative(sequence, step))
                assert support > 0
                checked += 1
        for a in (1, step, pow(step, -1, n)):
            xs = [((a*x+5) % n)**16 for x in range(n)]
            assert sum(bool(v) for v in derivative(xs, pow(a, -1, n))) <= 17
    print("Nonvanishing prime components, wrap checks", checked, 9)


def scalar_checks():
    count = 0
    for n in (425, 3713, 14849):
        for p, a in fmpz(n).factor():
            p = int(p)
            first = third = 0
            for j in range(1, a+1):
                for x in range(0, n, p**j):
                    v = x*(n-x)
                    first += n*n-6*v
                    third += n**4-30*v*v
            for b, total in ((1, first), (3, third)):
                ratio = Fraction(total, n*a)
                assert ratio == Fraction(sum(p**(b*j) for j in range(1, a+1)), a)
                assert gcd(p**(b+1), ratio.numerator) == p**b
                count += 1
    print("Bernoulli coefficient and valuation checks", count)


def constants_for_cell(z):
    a = b = 0
    for d in range(1, 9):
        c = (-1)**(9-d)*comb(16, 8-d)
        j = int(d*z)
        a += c*(2*j+1)*d**13
        b += c*j*(j+1)*d**12
    return a, b


def cell_checks():
    cells = sorted({Fraction(j, d) for d in range(1, 9)
                    for j in range(d//2+1) if 2*j < d})
    assert len(cells) == 11
    for z in cells:
        a, b = constants_for_cell(z)
        assert 0 < abs(a) < 2**42 and abs(b) < 2**42
        assert (z == 0 and b == 0) or a % 29
    print("Farey cells", len(cells))


def precheck(n, k, unit):
    for d in range(1, 9):
        for j in range(13*d+1):
            g = gcd(n, k*j-d*unit)
            if g != 1:
                return g
    return 1


def window_value(m, q, k, unit):
    seq = [alias((m+h) % q, q) for h in range(14)]
    for _ in range(12):
        seq = [v-u for u, v in zip(seq, seq[1:])]
    leading = seq[1]-seq[0]
    result = k*seq[0]+(unit-6*k)*leading
    r = m % q
    sign = 1 if 2*r < q else -1
    r = min(r, q-r)
    a, b = constants_for_cell(Fraction(r, q))
    assert leading == sign*a
    u, rem = divmod(k*r+sign*unit, q)
    assert rem == 0 and 0 < u < k
    assert result == q*(a*u-k*b)
    assert 0 < abs(result) < (q << 106)
    return result


def recovery_checks():
    # Eight independently certified semiprime controls from the gate experiment.
    witnesses = (
        (41_165_473, 402_869_251), (10_036_025, 402_879_647),
        (35_589_779, 402_910_771), (61_720_044, 402_928_387),
        (29_319_318, 402_967_919), (25_196_236, 403_099_799),
        (64_135_965, 403_145_759), (62_672_692, 403_315_567),
    )
    for i, p in witnesses:
        k = 29*(3073+6*i)**2
        n = 1+(k << 395)
        q, rem = divmod(n, p)
        assert rem == 0 and fmpz(p).is_prime() and fmpz(q).is_prime()
        unit = 1 << (25 if k < 2**46 else 43)
        m = unit << 395
        assert precheck(n, k, unit) == 1
        assert gcd(window_value(m, p, k, unit), n) == p
        assert gcd(window_value(m, q, k, unit), n) == q
    print("Shifted-width component identities", 2*len(witnesses))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    constants()
    difference_checks()
    scalar_checks()
    cell_checks()
    recovery_checks()
    print("CPU", process_time()-start)
