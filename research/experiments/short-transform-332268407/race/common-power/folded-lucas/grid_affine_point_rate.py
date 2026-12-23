"""Compare uniform two-square points with uniform screened affine labels."""
from array import array
from itertools import product
from math import factorial, gcd, isqrt, prod

from flint import arb, ctx, fmpz

from grid_affine_depth import BITS, LEAVES, N, TWO, W
from grid_affine_sign_bounds import CUTOFF, K_BITS, WHEEL_BITS, WHEEL_PRIMES
from grid_eisenstein_wheel import segments


def local_points(p):
    """The projective line through (-1,0), omitting singular slopes."""
    points = [(p-1, 0)]
    for t in range(p):
        if (1+t*t) % p:
            inv = pow(1+t*t, -1, p)
            points.append(((1-t*t)*inv % p, 2*t*inv % p))
    assert len(points) == len(set(points)) == p-(2-p % 4)
    assert all((x*x+y*y) % p == 1 for x, y in points)
    return points


def crt(a, m, b, n):
    return a + m*((b-a)*pow(m, -1, n) % n)


def replay(q, bits, cutoff):
    """Enumerate all accepted proposals for W=6 and one prime q."""
    assert q > cutoff and fmpz(q).is_prime()
    wheel = prod(p for p in range(5, cutoff+1) if fmpz(p).is_prime())
    modulus = 3*q
    step = 8*modulus
    count = ((1 << bits)+step-1)//step
    low = 1+4*modulus+step*count
    high = low+step*count
    assert high < q**3
    limit = isqrt(high-1)
    tile = 4*modulus
    multiplicity = array("H", [0])*count
    raw = screened = primitive = 0
    choices = product(local_points(3), local_points(q), (1, 3))
    for (u, v), (s, t), parity in choices:
        x0 = crt(crt(u, 3, s, q), modulus, parity, 4)
        y0 = crt(crt(v, 3, t, q), modulus, 2, 4)
        for x in range(x0, limit+1, tile):
            for y in range(y0, limit+1, tile):
                n = x*x+y*y
                if low <= n < high:
                    index, rem = divmod(n-low, step)
                    assert rem == 0
                    multiplicity[index] += 1
                    raw += 1
                    if gcd(n, wheel) == 1:
                        screened += 1
                        primitive += gcd(x, y) == 1
    labels = primes = 0
    for i, copies in enumerate(multiplicity):
        n = low+i*step
        if gcd(n, wheel) == 1:
            labels += 1
            if fmpz(n).is_prime():
                assert copies == 1
                primes += 1
    print("q, bits, cutoff, labels, raw points, screened points, primitive, primes",
          q, bits, cutoff, labels, raw, screened, primitive, primes)
    return raw, primes


def wheel_products():
    """Bound F on odd wheel primes and P/phi(P) by integer log sums."""
    exact = 100_000
    scale = 1 << 61
    small = []
    total = log_f = log_c = 0
    for block in segments(CUTOFF):
        small.extend(block[block <= exact].tolist())
        p = block[block > exact]
        assert len(p)*(scale//exact) < 2**63
        total += len(p)
        chi = 2-p % 4
        first = scale//p
        second = first//p//2
        third = first//p//p//3
        log_f -= int((chi*first).sum()) + int(second.sum()) + int((chi*third).sum())
        log_c += int(first.sum()) + int(second.sum()) + int(third.sum())
    extra = [p for p in small if p > 19]
    assert total+len(extra) == WHEEL_PRIMES
    f = arb(prod(p-(2-p % 4) for p in small))/prod(small)
    c = arb(prod(extra))/prod(p-1 for p in extra)
    error = 3*arb(total)/scale + arb(total)/exact**4
    assert error < arb("5.81e-12")
    print("Tail prime count, scaled log F and log C, error", total, log_f, log_c, error)
    return (f*(arb(log_f)/scale+arb(0, error)).exp(),
            c*(arb(log_c)/scale+arb(0, error)).exp())


def prize_rate():
    f, c = wheel_products()
    assert 2*c.log() < arb("3.42") and c < 6
    assert arb("3.42")**60/factorial(60) < TWO**-165
    slack = N//2-BITS*LEAVES-(W//2).bit_length()-2-60*CUTOFF.bit_length()
    assert slack > 55_145_810 and K_BITS-WHEEL_BITS > 1000
    assert 2*LEAVES/(TWO**(BITS-1)-1) < TWO**-492
    mean = arb.pi()/4*f*(1+arb(0, TWO**-492)) + arb(0, TWO**-145)
    gain = 1/mean
    assert arb("1.00000477502") < gain < arb("1.00000477506")
    print("Screen C(P), points per label, point sampling gain", c, mean, gain)
    assert slack-20_000_000 > 1000
    assert (N+2)//26 + 1000 < 20_000_000
    assert (N+2)//26 + (N+2)//2 + 1000 < K_BITS
    omitted = arb(1)/(2*(CUTOFF-1))+TWO**-100
    primitive_upper = gain/(1-omitted)
    assert primitive_upper < arb("1.000004782")
    print("Upper bound for primitive point gain", primitive_upper)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 160
    trials = [(1019, 28, 19), (4093, 34, 47), (16381, 40, 127)]
    totals = [sum(column) for column in zip(*(replay(*trial) for trial in trials))]
    assert totals == [3_123_269, 321_881]
    prize_rate()
