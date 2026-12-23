"""Amortize an annular norm sampler over consecutive lifts of its x coordinate."""
from contextlib import redirect_stdout
from io import StringIO
from math import gcd, isqrt, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_depth import BITS, LEAVES, M, N, TWO, W, primary
from grid_circle_certified import verify
from grid_order_new_theta36_knownpair import chi, conic, finite_products
from grid_strip_holdout import small_primes


def survive(p):
    character = 0 if p == 3 else chi(p)
    return (1-arb(1)/p)*(1-arb(character)/p)


def distinct(p):
    return (1-arb(2)/p)**2 if chi(p) == 1 else 1-arb(2)/(p*p)


def bounds():
    with redirect_stdout(StringIO()):
        _, _, p_low, _, _, _, loss = primary()
    values = dict(finite_products())
    small = prod(survive(p) for p in small_primes(19))
    corr = arb(1, TWO**-100)
    chance = p_low/M*arb(12).sqrt()/arb.pi()/values[19][1]*corr
    keep = values[1 << 24][0]*values[1 << 24][1]/values[19][1]*corr
    assert 2*LEAVES*TWO**-511 < TWO**-492
    assert 3*(BITS-1)*LEAVES > N+2
    level = 55_000_000
    radius = N//2-LEAVES*BITS-(4*W).bit_length()
    assert radius == 55_147_515
    assert 1000*TWO**(level-radius)*(1+2*level*TWO.log())**24 < TWO**-140_000
    assert radius-24_700_000-16-20 > 30_000_000
    c = sum(arb(1)/j-arb(1)/(j+1) for j in range(1, 3000, 3))
    assert c > arb("0.604")
    log_span = level*TWO.log()-2*arb(3000).log()
    pair = 2/((1-TWO**-492)*small*c*log_span)**2*corr
    print("Prime lower, screen rate, joint upper before gap adjustment",
          *(x.str(12) for x in (chance, keep, pair)))
    for width, rows, cap in [(1024, 25_215, 5_420_000), (4096, 6324, 5_450_000),
                             (65_536, 422, 6_100_000)]:
        prime_gaps = [arb(1)]*width
        screen_gaps = [arb(1)]*width
        common = arb(1)
        for p in small_primes(width):
            if p <= 19:
                continue
            w, v = survive(p), distinct(p)
            assert 0 < v < w*w < 1
            common *= v/(w*w)
            for h in range(p, width, p):
                prime_gaps[h] = prime_gaps[h]/(w*w)
                screen_gaps[h] = screen_gaps[h]*w/v
        hit = width*chance-pair*sum((width-h)*prime_gaps[h] for h in range(1, width))
        repeated = common*sum((width-h)*screen_gaps[h] for h in range(1, width))
        mean = width*keep
        variance = mean+2*keep**2*repeated*corr-mean**2
        excess = cap-rows*mean
        assert 0 < hit < 1 and variance > 0 and excess > 0
        tail = (-excess**2/(2*(rows*variance+width*excess/3))).exp()
        success = 1-(1-hit)**rows-tail-loss
        assert success > arb("0.5")
        print("Width, rows, raw, cap, expected, row variance, tail, success",
              width, rows, width*rows, cap,
              *(x.str(12) for x in (rows*mean, variance, tail, success)))


def local_counts():
    for p in small_primes(83):
        if p <= 3:
            continue
        for h in (0, 1, 3, p-1):
            count = sum((x*x+12*y*y)*((x+h)**2+12*y*y) % p != 0
                        for x in range(p) for y in range(p))
            theory = survive(p) if h == 0 else distinct(p)
            assert (theory*p**2).contains(count)


FACTORS = (1009, 1013, 1019, 1021, 1031, 1033)
Q = prod(FACTORS)
X = 1 << 176
S = 24*Q
K = (X+S-1)//S
LOW = 1+12*Q+K*S
END = LOW+S*K
PRIMES = [p for p in small_primes(997) if p > 3]
WHEEL = prod(PRIMES)


def sampler():
    assert all(fmpz(p).is_prime() for p in FACTORS)
    assert X < LOW < END < 3*X < Q**3
    rules = []
    for p in (24, *FACTORS):
        scale = S//p*pow(S//p, -1, p)
        local = conic(p) if p > 24 else (
            (x, y) for x in range(24) for y in range(24) if (x*x+12*y*y)%24 == 13)
        rules.append([(x*scale % S, y*scale % S) for x, y in local])
    xsize = isqrt(END-1)//S+1
    ysize = isqrt((END-1)//12)//S+1

    def draw(rng):
        while True:
            u = v = 0
            for options in rules:
                a, b = rng.choice(options)
                u += a
                v += b
            x = u % S+S*rng.randrange(xsize)
            y = v % S+S*rng.randrange(ysize)
            n = x*x+12*y*y
            if LOW <= n < END:
                return x, y, n

    return draw


def screen(x, y, width, rules):
    live = bytearray([1])*width
    for p, inv, root in rules:
        if y % p == 0:
            offsets = (0,)
        elif root is None:
            continue
        else:
            offsets = (root*y, -root*y)
        for offset in offsets:
            start = (offset-x)*inv % p
            if start < width:
                live[start::p] = bytes(1+(width-start-1)//p)
    return live


def rows(draw, rules, rng, count, width):
    for _ in range(count):
        x, y, n = draw(rng)
        live = screen(x, y, width, rules)
        step = 2*x*S+S*S
        second = 2*S*S
        for i in range(width):
            yield x, y, n, live[i]
            n += step
            step += second
            x += S


def direct(draw, rng, count):
    for _ in range(count):
        x, y, n = draw(rng)
        yield x, y, n, gcd(n, WHEEL) == 1


def ordinary_rows(rules, rng, count, width):
    """Reference progression with the same step, interval and sieve primes."""
    for _ in range(count):
        first = LOW + S*rng.randrange(K-width+1)
        live = bytearray([1])*width
        for p, inv, _ in rules:
            start = -first*inv % p
            if start < width:
                live[start::p] = bytes(1+(width-start-1)//p)
        for i, keep in enumerate(live):
            yield None, None, first+i*S, keep


def time_search(draw, rules, width):
    """Time batches through proof and check every decision against FLINT separately."""
    methods = ("independent pairs", "shifted pairs", "ordinary progression")
    timings = {method: [] for method in methods}
    counts = {method: [0, 0] for method in methods}
    for trial in range(3):
        for method in methods[trial:] + methods[:trial]:
            rng = Random(3715+trial)
            if method == "independent pairs":
                inputs = direct(draw, rng, 4*width)
            elif method == "shifted pairs":
                inputs = rows(draw, rules, rng, 4, width)
            else:
                inputs = ordinary_rows(rules, rng, 4, width)
            start = process_time()
            survivors = [n for _, _, n, keep in inputs if keep]
            candidates = [n for n in survivors if fmpz(n).is_probable_prime()]
            proved = []
            for n in candidates:
                if any(verify(n, FACTORS, base) for base in (2, 3, 5)):
                    proved.append(n)
                elif fmpz(n).is_prime():
                    raise AssertionError("Prime needs a further witness")
            timings[method].append(1000*(process_time()-start))
            counts[method][0] += len(survivors)
            counts[method][1] += len(proved)
            assert proved == [n for n in survivors if fmpz(n).is_prime()]
    for method in methods:
        print("Generator, three-run survivors and proofs, median search ms",
              method, *counts[method], median(timings[method]))


def replay():
    draw = sampler()
    rules = [(p, pow(S, -1, p), next((j for j in range(p) if (j*j+12)%p == 0), None))
             for p in PRIMES]
    count, width = 32, 4096
    trials = [[], []]
    for trial in range(3):
        for mode in (trial % 2, 1-trial % 2):
            rng = Random(3715+trial)
            inputs = (rows(draw, rules, rng, 4, width) if mode else direct(draw, rng, 4*width))
            start = process_time()
            retained = sum(hit for _, _, _, hit in inputs)
            trials[mode].append(1000*(process_time()-start))
            assert 0 < retained < 4*width
    a, b = map(median, trials)
    print("Single and batched generation + screen CPU ms, ratio", a, b, a/b)
    time_search(draw, rules, width)
    eligible = primes = 0
    for x, y, n, keep in rows(draw, rules, Random(3742), count, width):
        assert X < n < 3*X and (n-LOW)%S == 0 and n == x*x+12*y*y
        assert bool(keep) == (gcd(n, WHEEL) == 1)
        if keep:
            eligible += 1
            primes += bool(fmpz(n).is_prime())
    print("Raw, screened, FLINT primes", count*width, eligible, primes)


if __name__ == "__main__":
    ctx.prec = 192
    ctx.threads = 1
    local_counts()
    bounds()
    replay()
