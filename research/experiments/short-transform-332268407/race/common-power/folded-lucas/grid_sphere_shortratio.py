"""Checks for a short two-power root ratio on an affine prime-address grid."""
from collections import Counter
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_record_level7_predict import pixels
from grid_sphere_bandtransfer import split_counts
from grid_sphere_shortcount import SIZE, U, Y, lift_four

M = 166_096_406
LEVEL = 34
TRITS = 16


def decode(lower, upper, trits=TRITS):
    modulus = 3**trits
    return lift_four((upper*pow(lower, -1, modulus))**2 % modulus, trits)


def root_count(primes, level):
    return prod(gcd(1 << level, p-1) for p in primes)


def grid(m, wheel, addresses, unit, shift=0):
    """Small-instance CRT construction with the same common interval as the proof."""
    t = 1 << m
    step = 6*wheel
    left = (t+2*step-1)//(2*step)
    stop = t//step-max(addresses)-1
    assert left <= left+shift < stop and gcd(unit, wheel) == 1
    h0 = next(x for x in range(1, step, 6) if (1+t*x) % wheel == 0)
    h1 = next(x for x in range(0, step, 6) if (t*x-unit) % wheel == 0)
    row = []
    for a in addresses:
        h = h0+h1*a+step*(left+shift)
        n = 1+t*h
        assert t//2 <= h < t and h % 6 == 1 and n % 3 == 2
        assert (n-unit*a) % wheel == 0 and gcd(n, wheel) == 1
        row.append(n)
    return row, stop-left


def controls():
    for n in range(3, 301, 2):
        primes = {int(p) for p, _ in fmpz(n).factor()}
        for level in range(1, 7):
            assert root_count(primes, level) == sum(pow(x, 1 << level, n) == 1 for x in range(n))
    addresses = (11, 13, 17, 19)
    seen = {}
    failures = Counter()
    grids = hits = 0
    for unit in range(1, 35):
        if gcd(unit, 35) != 1:
            continue
        _, choices = grid(14, 35, addresses, unit)
        for shift in range(choices):
            row, _ = grid(14, 35, addresses, unit, shift)
            primes = {int(p) for n in row for p, _ in fmpz(n).factor()}
            actual = {n for n in row if fmpz(n).is_prime()}
            seen.update({n: int(n in actual) for n in row})
            hits += len(actual)
            grids += 1
            for k in (2, 4, 6, 8, 10, 12, 13):
                decoded = decode(root_count(primes, k), root_count(primes, k+1))
                assert decoded == sum((p-1) % (2 << k) == 0 for p in primes)
                assert decoded >= len(actual)
                failures[k] += int(decoded > len(actual))
    assert pixels(seen) == seen
    print("Grids, visible values, prime cells and grids with false hits", grids, len(seen),
          hits, dict(failures))

    # Both input grids agree entry by entry modulo the proposed output modulus.
    a, _ = grid(36, 35, addresses, 1)
    b, _ = grid(36, 35, addresses, 1, 3**15)
    assert all((x-y) % ((1 << 36)*35*3**16) == 0 for x, y in zip(a, b))
    for row, expected in ((a, 0), (b, 1)):
        primes = {int(p) for n in row for p, _ in fmpz(n).factor()}
        lower, upper = (root_count(primes, level) for level in (LEVEL, LEVEL+1))
        true = [n for n in row if pow(3, n//2, n) == n-1]
        assert true == [n for n in row if fmpz(n).is_prime()]
        assert len(true) == decode(lower, upper) == expected
        print("Input product mod 3^16, root counts, true hits", prod(row) % 3**16,
              lower, upper, true)


def smooth(log_t, q):
    """Check the zero exclusion and all constants in the smoothed reciprocal bound."""
    t, radius, degree = arb("0.008"), arb("0.00917"), 275
    log_q = arb(q).log()
    assert 3*(1/t+t)+5*log_q/2 < 4/radius
    assert (1/t+t+log_q/2)/t < 18_000
    assert radius**2*18_000+2 < 4
    assert 1+arb("0.1")**2*10 < arb.pi().log()
    for signs in ((1, -1, 1, -1), (1, -1, -1, 1), (1, 1, -1, -1)):
        start = sum(arb(v)/j for v, j in zip(signs, (1, 3, 5, 7)))
        assert start-2*arb(1)/9 > arb("0.38")
    assert 2*(1/arb(".98")+arb("1.02")/arb(".98")**2) < 5
    low = 206/log_t
    left = (degree-43000*t+degree*(43000*t/degree).log()).exp()
    right = (degree-206+degree*(arb(206)/degree).log()).exp()
    assert degree*(t/arb("0.09"))**degree < arb(2)**-900
    errors = 4*q*(t/radius)**degree + arb(2)**-800
    bound = (2+errors)*(t/low).log()/(1-left-right)
    assert bound < arb("16.822")
    return bound


def check_bounds():
    assert (M, Y, U, SIZE) == (166_096_406, 110_000_000, 218_000_000, 5_715_127)
    assert sum(split_counts(U)[U])-sum(split_counts(Y)[Y]) == SIZE
    log_two = arb(2).log()
    log_t = M*log_two
    assert (2*M-1)*log_two > 100_000_000*arb(10).log()
    assert M-158_689_626-30 > 7_000_000
    assert arb.const_euler().exp()*(arb(Y).log()+1/(5*arb(Y).log())) < 33
    assert arb(33).log()-log_two < 3 and arb(3)**64/arb(65).gamma() < arb(2)**-190
    assert 8192-37-27*64-1 > 6000
    assert SIZE < 3**(TRITS-1) and SIZE*2*M//35 < 3**29
    for trits, endpoint in ((TRITS, SIZE), (30, SIZE*2*M//35)):
        assert decode(1, pow(2, endpoint, 3**trits), trits) == endpoint
    q = 2 << LEVEL
    scale = 1 << 64
    exact = sum((scale+j-1)//j for j in range(1, 2**20+1) if fmpz(q*j+1).is_prime())
    assert 100*exact < 79*scale
    middle = 4*((43000-arb(q).log())/(20*log_two)).log()+4/(43000-arb(q).log())
    tail = smooth(log_t, q)
    limit = log_t-37*log_two
    edge = 4/limit+4*(limit/(limit-8192*log_two)).log()
    endpoint = 11*edge+132*4/limit
    small = (arb(exact)/scale+middle+tail+endpoint)*(1+arb(2)**-90)
    assert small < arb("49.8")

    tiny = 66*(1+8192*log_two)/(log_t-8192*log_two-arb(13).log())
    def cofactor(stop_log):
        high = log_t-stop_log-arb(13).log()
        integral = 1/high+((log_t-arb(13).log())/high).log()
        return (tiny+4*integral)*(1+arb(2)**-90)
    direct = cofactor(3*log_t/4)
    assert direct < arb("5.56")
    ratio = arb("1.01")
    blocks = log_t/(4*ratio.log())+1
    log_z = (M//4-4096)*log_two
    assert blocks < 2**32 and 100+32+1+27*64+1+37+8-8192 < -6000
    paired = (1+arb(2)**-90)*8*blocks*(ratio-1)*(1-1/(2*ratio))/log_z+arb(2)**-6000
    assert paired < arb("4.10")
    print("Small-factor reciprocal components", arb(exact)/scale, middle, tail, endpoint)
    print("Small factors, direct cofactors, inverse pairs", small, direct, paired)
    generic = 2+4*log_t.log()+4/limit+endpoint
    end_cofactors = (arb(2)/3*13+8)*(1+arb(2)**-90)
    for k, bound in ((36, generic+cofactor(log_t-12)+end_cofactors),
                     (35, generic+direct+paired), (34, small+direct+paired)):
        risk = SIZE*bound/(2 << k)
        assert risk < arb("0.01")
        print("Level k, familywise error bound in percent", k, 100*risk)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    started = process_time()
    controls()
    check_bounds()
    print("CPU seconds", process_time()-started)
