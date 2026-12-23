"""Independent wheel, Jacobi, correlation and quota replay for gfn_sign_pairs.md."""

from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, localcontext
from hashlib import sha256
from math import gcd
from random import Random

from flint import fmpz
import gmpy2 as mp
import numpy as np

from gfn_cell_budget import MIXED, PLAIN, YEAR, carry, tariff
from gfn_progression_supply import census
from structure import primes_through


K = 1 << 55
W = 15_015
J = 1 << 24
TRIALS = 524_288
POPULATION = 3_600_000
ROWS = 16_384
PAIRS = 65_536
GRID = D("1e-12")
LIMIT = D(".05")
PRIOR = {
    82: ((".030897087712", 1_604_290), (".030936940974", 1_620_499)),
    83: ((".041692243795", 1_586_684), (".041739130999", 1_602_701)),
}
DRAW_HASHES = (
    "9ae49dc2453a71741a77399cd7ce40b5334d2ec10f2569a8ed50a75ef4a297f9",
    "36fcaac6d714d8e0fd2444f18ad29f6822348aae4bd3c135b3c1b1c81cecf5a0",
    "963093370cc0ba357a8866a561bc15827d927b1995676d3867a83609d42a9499",
)
MOMENT_HASHES = {
    82: (
        "63680a45cb29fad491c3faa5ae946347d08b645581d180e656ddb883238e9386",
        "de994cb6fc550e43b8ad2ad62a9019c3ff51a15710b274a8f16f31c462dd30f8",
        "8a8e0e548c035ab6677b3a8c004164bae94fdc8c47bd3f75765f0fe36d2fe46d",
    ),
    83: (
        "b60a2ba6a9f16a4335ea1de9640505969089e6f6ed2b320e55891459e47f455b",
        "766d8b622f54a44a6659096ba1ba9949af4bf4eaa418462d1f271d58ceececc6",
        "bc05bc7415df4cee739715033629c46ec831e26b5873e93ba3145b359809d412",
    ),
}


def digest(values, dtype="<u4"):
    return sha256(np.asarray(values, dtype=dtype).tobytes()).hexdigest()


def wheel():
    # Translation by J^{-1} identifies each block with the reduced residues.
    units = [i for i in range(W) if gcd(i, W) == 1]
    assert len(units) == 5760
    width = K // W
    offsets = []
    for j in range(4):
        start = (K << j) + pow(J, -1, W)
        offsets.append(sorted((u-start) % W for u in units))
    rng = Random(202612215160)
    positions = []
    for _ in range(TRIALS):
        j = rng.randrange(4)
        block = rng.randrange(width << j)
        k = (K << j) + W*block + rng.choice(offsets[j])
        if rng.randrange(k) >= K << j:
            continue
        q = J*k+1
        # GMP zero is a compositeness certificate. Require a FLINT proof for every acceptance.
        if mp.is_probab_prime(q, 5) and fmpz(q).is_prime():
            assert gcd(q, W) == 1 and K << j <= k < K << (j+1)
            positions.append(k)
    return positions, D(4*width*len(units))/K


def mismatch_words(sample, positions):
    """Compute the prime signs by Jacobi on all columns, then trial-divide sampled rows."""
    qs = [J*k+1 for k in positions]

    def pack(bits):
        return mp.mpz.from_bytes(np.packbits(bits, bitorder="little").tobytes(), "little")

    target = pack(np.asarray(positions, dtype="<u8") % 2)
    primes = primes_through(2017)
    masks = {2: 0}
    words = []
    for i, d in enumerate(sample):
        word = target
        rest = d
        for p in primes:
            if rest == 1:
                break
            if rest % p:
                continue
            if p not in masks:
                signs = np.fromiter((mp.jacobi(q, p) for q in qs), dtype=np.int8, count=len(qs))
                assert np.all(signs)
                masks[p] = pack(signs < 0)
            while rest % p == 0:
                rest //= p
                word ^= masks[p]
        assert rest == 1
        j = i % len(qs)
        assert bool(word[j]) == (mp.jacobi(d, qs[j]) != (-1)**(positions[j] % 2))
        words.append(word)
    print("Odd prime Jacobi evaluations, direct checks", (len(masks)-1)*len(qs), len(words))
    return words


def moments(positions, words, pairs, bits):
    ks = [k for k in positions if (J*k+1).bit_length() <= bits]
    m = len(ks)
    reduced = [w & mp.bit_mask(m) for w in words]
    counts = [m-mp.popcount(w) for w in reduced]
    pair_scores = [max(0, m-2*mp.hamdist(reduced[a], reduced[b])) for a, b in pairs]
    deficit = sum(max(0, m-2*c) for c in counts)
    peak = m-2*min(counts)
    print("Depth, m, clipped numerator, peak, pair sum", bits, m, deficit, peak, sum(pair_scores))
    hashes = digest(ks, "<u8"), digest(counts), digest(pair_scores)
    assert hashes == MOMENT_HASHES[bits]
    print("Positions, counts, positive correlations", *hashes)
    return m, D(deficit)/(2*m*ROWS), D(peak)/(2*m), D(sum(pair_scores))/(m*PAIRS)


def kl_limit(observed, size, upper):
    """Invert the Bernoulli bound continuously, then verify the two adjacent grid points."""
    def outside(p):
        ratio = observed*(observed.ln()-p.ln())+(1-observed)*((1-observed).ln()-(1-p).ln())
        return size*ratio > D(10**9).ln()

    inner, outer = observed, D(int(upper))
    for _ in range(64):
        middle = (inner+outer)/2
        if outside(middle):
            outer = middle
        else:
            inner = middle
    limit = outer.quantize(GRID, rounding=ROUND_CEILING if upper else ROUND_FLOOR)
    assert outside(limit) and not outside(limit-GRID if upper else limit+GRID)
    return limit


def certificate(bits, normalizer, data):
    m, shortfall, peak, correlation = data
    max_row = peak+(D(ROWS*10**9).ln()/(2*m)).sqrt()
    assert max_row <= LIMIT
    p_min = kl_limit(D(m)/TRIALS, TRIALS, False)
    v = kl_limit(correlation, PAIRS, True)/4

    def parameters(stake):
        rate = min(D(stake), D("1.95")*ROWS/m)
        rho = (1-(-LIMIT*m*rate/ROWS).exp())/LIMIT
        penalty = -4*(1-rate/2).ln()-2*rate
        return rho, D(10**9).ln()+m*(rate*shortfall+penalty*v)

    rho, charge = parameters(".9")
    a_max = (1-(-charge/ROWS).exp())/rho
    rho, charge = parameters(".15" if bits == 83 else ".13")
    p_alt = 2*(D(bits)/79).ln()/normalizer
    likelihood = m*(p_alt/p_min).ln()+(TRIALS-m)*((1-p_alt)/(1-p_min)).ln()
    slope = (m-TRIALS*p_min)/(p_min*(1-p_min))
    assert slope > 0
    crossing = (charge-likelihood)/(ROWS*rho)
    print("H lower, 4V, max-row, A upper, crossing",
          *(round(x, 15) for x in (p_min*normalizer, 4*v, max_row, a_max, crossing)))

    def removal(n, joint):
        def bound(a):
            extra = ROWS*rho*max(D(0), a-crossing)/slope if joint else D(0)
            return (1-(-(p_min+extra)*normalizer/2).exp())*(1-2*POPULATION*a/n)
        endpoints = [D(0), a_max, max(D(0), min(crossing, a_max))]
        return min(map(bound, endpoints)).quantize(GRID, rounding=ROUND_FLOOR)

    return removal


def cap(n, fraction):
    """Search integer thresholds directly in the logarithmic Freedman bound."""
    mean = n*fraction
    variance = mean+D(255*n*(n-1))/(K-1)

    def passes(count):
        delta = mean+count-n
        return delta > 0 and delta**2 >= 2*D(10**10).ln()*(variance+delta*n/(3*K))

    lo, hi = 0, n
    while hi-lo > 1:
        mid = (lo+hi)//2
        if passes(mid):
            hi = mid
        else:
            lo = mid
    assert not passes(lo) and passes(hi)
    return lo


def price(bits, removal, bill):
    base = bill.overhead + carry.MIXED*MIXED + carry.PLAIN*PLAIN
    retry = bill.retry+D("1.05")*carry.SPAN*MIXED
    screen = D(".278581776")*((1 << (bits-24))-(1 << 48))/(1 << 22)
    for i, (n, retries, prior_score) in enumerate(((1_653_856, 3_289_210, ".50008762869633"),
                                                   (1_670_641, 3_322_566, ".50008766392898"))):
        old, old_cap = PRIOR[bits][i]
        assert cap(n, D(old)) == old_cap
        for mode, f in (("old", D(old)), ("primary", removal(n, False)), ("joint", removal(n, True))):
            debit = D("1.48e-8") if mode == "joint" else D("1.28e-8")
            assert D(prior_score)+D("4.4e-9")-debit > D(".500087571661")
            jobs = cap(n, f)
            saving = (4*jobs-879_313)*carry.L*(MIXED-PLAIN)
            total = jobs*base-saving+retries*retry+bill.fixed
            costs = [D("58.675")+(total+screen*D(rate))/YEAR for rate in ("1.25", "2.5")]
            print(bits, n, mode, f, jobs, *(round(x, 6) for x in costs))


def run():
    ranks = np.random.default_rng(202612215161).integers(POPULATION, size=ROWS, dtype="<u4")
    pairs = np.random.default_rng(202612215162).integers(ROWS, size=(PAIRS, 2), dtype="<u4")
    with redirect_stdout(None):
        sample = census()[ranks].tolist()
        bill = tariff(4, carry.prices())
    hashes = digest(ranks), digest(sample, "<u8"), digest(pairs)
    assert hashes == DRAW_HASHES
    print("Ranks, row D, pair index digests", *hashes)
    positions, normalizer = wheel()
    # Stable partition keeps each 82-bit row in the low bits of the packed word.
    ordered = sorted(positions, key=lambda k: k >= 1 << 58)
    words = mismatch_words(sample, ordered)
    pairs = pairs.tolist()
    for bits in (82, 83):
        data = moments(positions, words, pairs, bits)
        price(bits, certificate(bits, normalizer, data), bill)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable deterministic checks")
    with localcontext() as context:
        context.prec = 60
        run()
