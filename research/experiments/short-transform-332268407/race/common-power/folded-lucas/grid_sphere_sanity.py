"""Audit prime-pixel overlap, common divisors and the full shared order test."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from math import ceil, expm1, fsum, gcd, lcm, log, log1p, prod
from pathlib import Path
from random import Random
from runpy import run_path
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_radial_step import FILE, SIZE
from grid_record_level7_predict import pixels
from grid_reciprocal_flat import (
    ANY_ROWS, COUNT, HEIGHT, MIN_W, N, ROWS, SMALL_Y, T, TRIALS, wheel_bounds,
)
from grid_reciprocal_star_bounds import spectrum
from grid_sphere_liftcert import labels, layout, separate, shared
from grid_sphere_shortcount import U, Y


def finite_reference():
    """Use each archived exponent's own factoring depth and P-1 estimate once."""
    archive = Path(__file__).resolve().parents[2]/"broad-screen"
    saved = json.loads((archive/"ranking.json").read_text())
    model = run_path(str(archive/"rank.py"))
    sources = {}
    rows, counts = model["get_inputs"](False, sources)
    assert counts == saved["reports"]
    assert all(data == saved["sources"][name] for name, data in sources.items())
    path = model["DATA"]/"pm1prob.c"
    previous = json.loads((path.parent/"effort-ranking.json").read_text())
    assert sha256(path.read_bytes()).hexdigest() == previous["pm1_source_sha256"]
    survival = model["pm1_model"](path)
    rates = {}
    for p, (bits, b1, b2) in rows.items():
        assert fmpz(p).is_prime()
        rates[p] = (bits-1)/(p*model["GAMMA"]*survival(p, bits, b1, b2))
    leader = saved["leaders"][0]
    rate = rates[leader["p"]]
    assert abs(1/rate-leader["odds_denominator"]) < 1e-7
    count = ceil(log(0.5)/log1p(-rate))
    chance = -expm1(fsum(log1p(-prob) for prob in rates.values()))
    print("Archived candidates, expected hits, modeled independent chance, equal-odds median",
          len(rows), fsum(rates.values()), chance, count)
    print("13 equal-odds tests, equal independent probability needed for half",
          -expm1(13*log1p(-rate)), -expm1(log(0.5)/13))


def blind_inputs():
    """Use the first two stored 60-bit factors. Freeze every grid before testing."""
    with FILE.open("rb") as stream:
        records = [stream.read(SIZE) for _ in range(2)]
    seeds = [int.from_bytes(row[1:5], "big") for row in records]
    factors = [int.from_bytes(row[5:13], "big") for row in records]
    assert all(pixels(seeds).values()) and len(set(factors)) == 2
    for seed, factor in zip(seeds, factors):
        assert (factor-1) % seed == 0 and factor.bit_length() == 60
        assert fmpz(factor).is_prime()
    q = prod(factors)
    wheel = int(fmpz.primorial_ui(173))
    rng = Random(202612185715127)
    grids = []
    digest = sha256()
    proposed = 0
    for _ in range(64):
        v = rng.randrange(2**63, 2**64)
        while not fmpz(v).is_prime():
            v = rng.randrange(2**63, 2**64)
        z = rng.randrange(wheel)
        tickets = []
        while len(tickets) < 4:
            t = rng.randrange(v)
            proposed += 1
            if gcd(v+q*(z+t), wheel) == 1:
                tickets.append(t)
        grid = layout(wheel, v, z, tickets, 4)
        values = tuple(n for _, n in labels(q, wheel, grid))
        assert len(set(values)) == 16
        for n in values:
            assert q*q < n < q**3 and gcd(n, wheel) == 1
            digest.update(n.to_bytes(44, "big"))
        grids.append((grid, values))
    assert digest.hexdigest() == "0cb0d29fa9d13b2d40036631fecf72343edde2fae1ffcae7b8f1c239d675a754"
    print("Viewer seeds, factors, proposals, label digest", seeds, factors, proposed, digest.hexdigest())
    return factors, wheel, grids


def repeated_factors(values):
    """Duplicate labels must be removed before using a common divisor as evidence."""
    distinct = set(values)
    bulk = prod(distinct)
    return {n for n in distinct if gcd(n, bulk//n) > 1}


def blind_check():
    factors, wheel, grids = blind_inputs()
    q = prod(factors)
    truth = []
    distribution = Counter()
    excluded = set()
    widths = set()
    for _, values in grids:
        hits = {n for n in values if fmpz(n).is_prime()}
        truth.append(hits)
        distribution[len(hits)] += 1
        widths.update(n.bit_length() for n in values)
        removed = repeated_factors(values)
        assert not hits & removed
        pairs = [pair for pair in combinations(values, 2) if gcd(*pair) > 1]
        assert removed == {n for pair in pairs for n in pair}
        assert removed == repeated_factors(values+values[:2])
        excluded.update(removed)
    print("Bits, grids by prime count, primes, common-divisor exclusions",
          sorted(widths), dict(distribution), sum(map(len, truth)), len(excluded))

    def search(method):
        answers = []
        for grid, values in grids:
            active = values
            if method == "prune":
                removed = repeated_factors(values)
                active = [n for n in values if n not in removed]
            if method == "share":
                result = shared(grid, q, factors[0], wheel, 2, values)
            else:
                result = separate(active, factors[0], grid.v, 2)
            answers.append({n for n in active if result % n == 0 and verify(n, factors, 2)})
        return answers

    # Interleave the complete searches, counting retrieval and proof on every run.
    names = ["separate", "prune", "share"]
    timings = {name: [] for name in names}
    for offset in range(3):
        for name in names[offset:]+names[:offset]:
            started = process_time()
            result = search(name)
            timings[name].append(process_time()-started)
            assert result == truth
    print("CPU seconds on all grids", timings)
    times = {name: median(samples) for name, samples in timings.items()}
    print("Medians, shared/direct", times, times["share"]/times["separate"])


def collision_bounds():
    """Average over v and z and the independent tickets for a fixed valid q."""
    two = arb(2)
    log2 = two.log()
    c_min, c_max = wheel_bounds()
    lam = spectrum()
    assert Y > U-Y and T < SMALL_Y
    assert T+1 < SMALL_Y and SMALL_Y == 153_330_000
    gamma = arb.const_euler().exp()

    def mertens(log_x, sign):
        return gamma*(log_x+sign/(5*log_x))

    small = arb(150_000_000)
    large_subwheel = mertens(small.log(), -1)
    small_subwheel = mertens(arb(25_000_000).log(), -1)
    large_bits = small*(1+arb("0.05")/small.log()**2)/log2
    # The elementary P(x) <= 4^x suffices at the smaller cutoff.
    assert large_bits+1000 < MIN_W
    assert 2*25_000_000+HEIGHT//2+1000 < MIN_W
    # A label has at most one prime above sqrt(H). Count distinct factors only.
    max_ratio = mertens(HEIGHT*log2/2, 1)
    sum_mu = T*(1/c_min + ((max_ratio/c_min).log()+two**-1000)/small_subwheel)
    cutoff = two**60
    y = arb(SMALL_Y)
    log_y = y.log()
    epsilon = arb("0.05")/log_y**2
    prime_tail = ((1+epsilon)*(1-1/(log_y+2))+2*epsilon)/(y*log_y)
    small_sq = (T/large_subwheel)**2 * (1+cutoff*two**-1000)**2 * prime_tail
    large_sq = T*(1/cutoff+two**(-MIN_W))*sum_mu
    sum_second = small_sq+large_sq+lam*sum_mu
    print("Sum of means, small squares, large squares, spectral charge",
          sum_mu, small_sq, large_sq, lam*sum_mu)
    tau = arb("0.99")
    bad = lam*c_max/(1-tau)**2
    expected = TRIALS*tau/c_max
    for m, limit in [(ANY_ROWS, "0.00170"), (ROWS, "0.00195")]:
        pair_charge = (m-1)*sum_second*(c_max/tau)**2/T
        shortfall = (-(expected-m)**2/(2*expected)).exp()
        conditional = (bad+pair_charge)/(1-bad-shortfall)
        assert expected > m and conditional < arb(limit)
        print("Rows, bad acceptance, shortfall, conditional fraction, labels",
              m, bad, shortfall, conditional, conditional*m*T)


def width_bounds():
    """An upper bound for all shared factors touching any distinct accepted label."""
    two = arb(2)
    total = TRIALS*T
    bits = 2048
    assert total < 2**28
    assert 2*total*(221_460_671+13) < 2**57
    # Bound the product over possible prime divisors of each difference product.
    alpha = arb(1)/10
    y = arb(SMALL_Y)
    log_y = y.log()
    log_limit = 60*two.log()
    harmonic = ((log_limit+1/(5*log_limit))/(log_y-1/(5*log_y))).log()
    # Above 2^60 there are fewer than 2^57/60 such primes.
    sigma = 1-alpha
    prime_sum = two**(60*alpha)*harmonic+two**57/60*two**(-60*sigma)
    log_product = prime_sum/(1-y**(-sigma))
    huge = two**57*(two**(-bits)+two**(-MIN_W))
    medium = log_product.exp()*two**(-bits*alpha)+two**(2*bits-MIN_W)
    tail = total*(huge+medium)
    assert tail < two**-100
    print("Log Euler product, log2 tail, max loss percent",
          log_product, tail.log()/two.log(), bits*100/N)
    for count in (ANY_ROWS*T, COUNT):
        size = (N-bits)*count//8
        years = size*2*(N-513)/(320*10**9*365*86400)
        print("Distinct cells, minimum LCM bytes, dense years", count, size, years)


def check_differences():
    """Exhaust a small wheel, including both possible wraps and repeated tickets."""
    q, wheel, v, width = 29*31, 2310, 13, 4
    inv = pow(v, -1, wheel)
    checks = nontrivial = 0
    for z in range(wheel):
        tickets = [t for t in range(v) if gcd(v+q*(z+t), wheel) == 1]
        grid = layout(wheel, v, z, tickets, width)
        cells = dict(labels(q, wheel, grid))
        bulk = prod(cells.values())
        merged = lcm(*cells.values())
        loss = 1
        for (t, d), n in cells.items():
            diff = 1
            for u, e in cells:
                if u == t:
                    continue
                delta = (u-t)*inv % wheel
                diff *= (delta+(e-d)*wheel)*(delta+(e-d-1)*wheel)
            common = gcd(n, bulk//n)
            assert diff and diff % common == 0 and gcd(n, diff) % common == 0
            assert common == 1 or not fmpz(n).is_prime()
            loss *= common
            nontrivial += common > 1
            checks += 1
        assert merged*loss >= bulk
    assert nontrivial > 0
    print("Small-wheel labels and nontrivial overlaps", checks, nontrivial)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    started = process_time()
    collision_bounds()
    width_bounds()
    check_differences()
    blind_check()
    finite_reference()
    print("CPU seconds excluding Node", process_time()-started)
