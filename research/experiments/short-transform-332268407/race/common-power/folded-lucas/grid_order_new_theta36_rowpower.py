"""Shared Euler powers and transfer bounds for a fresh grid with correlated rows."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import mpz, powmod

from grid_order_new_theta36_chaincost import HEIGHT, MIN_W, SHIFT, UNIQUE_BITS, smooth_tail
from grid_order_new_theta36_rowjump import CASES, DOMAIN, N, ROWS, TWO, WIDTH, YEAR_BITS, mertens
from grid_order_new_theta36_screenyield import odd_powers, prove
from grid_strip_holdout import small_primes


RAW = ROWS*WIDTH
CLIP = 221_000_000
SHORT = 19_200_000
RISK = TWO**-40
DEEP = ((256, 600_000), (512, 300_000), (560, 260_000))


def shared(q, start, step, cells, joint):
    """Take the halves before multiplying by q, even on odd-slope grids."""
    modulus = prod({n for _, _, n in cells})
    unit = powmod(2, q, modulus)
    left, parity = divmod(start, 2)
    right, odd = divmod(step, 2)
    if joint and right:
        origin, stride = odd_powers(unit, [left, right], modulus, 4)
    else:
        origin = powmod(unit, left, modulus)
        stride = powmod(unit, right, modulus)
    results = []
    for t, i, n in cells:
        suffix = parity+t*odd+i
        assert suffix % 2 == 0 and suffix < 2*DOMAIN
        moved = origin % n * powmod(stride % n, t, n) % n
        results.append(moved * powmod(unit % n, suffix//2, n) % n)
    return results


def batch(q, start, step, cells, size, method):
    if method == "direct":
        return [powmod(2, n//2, n) for _, _, n in cells]
    if method == "direct-window":
        return [odd_powers(mpz(2), [int(n//2)], n, 4)[0] for _, _, n in cells]
    output = []
    for offset in range(0, len(cells), size):
        output.extend(shared(q, start, step, cells[offset:offset+size], method == "joint"))
    return output


def sample(rng, bits, count):
    factors = []
    while len(factors) < 3:
        p = rng.randrange(2**(bits-1)+1, 2**bits, 2)
        if p not in factors and fmpz(p).is_prime():
            factors.append(p)
    q = prod(factors)*factors[0]
    x = 1 << (3*q.bit_length()-6)
    d = (x+q-1)//q
    start, step = d+rng.randrange(d), rng.randint(1, d >> 48)
    wheel = prod(small_primes(3001))
    cells = []
    while len(cells) < count:
        t, i = rng.randrange(DOMAIN), rng.randrange(WIDTH)
        n = 1+q*(start+t*step+i)
        if gcd(wheel, n) == 1:
            assert x < n < 3*x < q**3
            cells.append((t, i, mpz(n)))
    return factors, q, start, step, cells


def audit():
    """Exercise both low bits, zero and unit slopes, repeats and shared divisors."""
    cases = shared_divisors = 0
    q = 17
    for start, step in product((500, 501), (0, 1, 2, 3, 9)):
        cells = []
        for t in (0, 1, 1, 9, DOMAIN-1):
            for i in (0, 1, 2, 3, WIDTH-2, WIDTH-1):
                n = 1+q*(start+t*step+i)
                if n % 2:
                    cells.append((t, i, mpz(n)))
        numbers = {int(n) for _, _, n in cells}
        shared_divisors += sum(gcd(x, y) > 1 for x, y in combinations(numbers, 2))
        expected = [pow(2, int(n)//2, int(n)) for _, _, n in cells]
        assert shared(q, start, step, cells, True) == expected
        cases += len(cells)
    assert shared_divisors
    print("Boundary and repeat checks, pairs sharing divisors", cases, shared_divisors)


def benchmark():
    rng = Random(84217)
    for bits, count in ((16, 256), (32, 128), (65, 32)):
        factors, q, start, step, cells = sample(rng, bits, count)
        numbers = [int(n) for _, _, n in cells]
        reference = [pow(2, n//2, n) for n in numbers]
        passes = primes = proofs = 0
        for n, value in zip(numbers, reference, strict=True):
            prime = bool(fmpz(n).is_prime())
            passed = value == (1 if n % 8 in (1, 7) else n-1)
            assert not prime or passed
            primes += prime
            if passed:
                passes += 1
                proved = any(prove(n, factors, 1, a) for a in (3, 5, 7))
                assert proved == prime
                proofs += proved
        print("Bits, positions, Euler passes, primes, proofs",
              max(n.bit_length() for n in numbers), count, passes, primes, proofs)
        methods = [("direct", 1), ("direct-window", 1)]
        methods += [(method, size) for size in (2, 4, 8) for method in ("pooled", "joint")]
        samples = {key: [] for key in methods}
        for _ in range(3):
            rng.shuffle(methods)
            for method, size in methods:
                begin = process_time()
                answers = batch(q, start, step, cells, size, method)
                samples[method, size].append(1000*(process_time()-begin))
                assert answers == reference
        for key, values in samples.items():
            print("Method, group, median CPU ms", *key, round(median(values), 4))


def prefix_control():
    """Enumerate the first over-budget position and every zero-weight target."""
    checked = 0
    for weights in combinations(range(1, 7), 3):
        weights = (0, 0, *weights)
        for budget in range(1+sum(weights)):
            counts = [0]*len(weights)
            for order in permutations(range(len(weights))):
                spent = 0
                for j in order:
                    counts[j] += 1
                    spent += weights[j]
                    if spent > budget:
                        break
            assert counts[0] == counts[1] == min(counts)
            assert Fraction(counts[0]*sum(weights), factorial(len(weights))) <= budget+max(weights)
            checked += 1
    print("Exact prefix distributions", checked)


def exceptions():
    """Terms independent of the chosen trial depth."""
    assert HEIGHT == N+44 and MIN_W == 221_243_946
    assert 16*YEAR_BITS < 2**71 and RAW < 2**28
    assert 2*mertens(560)[1].log() < 14
    # Fix a small-prime residue box, then impose one extra prime on either axis.
    margin = MIN_W-49-560*256-CLIP-1026
    assert margin > 99_000 and DOMAIN*TWO**-48 < 1
    assert arb(14)**256/factorial(256) + 16*TWO**(21-margin) < TWO**-709
    small = RAW*smooth_tail(160, 20_000, "3")
    overlap = comb(RAW, 2)*HEIGHT*(TWO**-160+TWO**(-MIN_W))
    short = RAW*(CLIP+1026)*TWO**-1023
    common_order = 2*RAW*(1+CLIP*TWO.log())**2*TWO**-160
    tiny_slope = WIDTH*TWO**(49-MIN_W)
    assert small+overlap+short+common_order+tiny_slope+TWO**-41 < RISK
    print("Small part, common large prime, short order, common order risks",
          small.str(8), overlap.str(8), short.str(8), common_order.str(8))


def packed_score():
    """Check the mean charge for the triangular weight and the order losses."""
    cutoff = 8192
    log2 = TWO.log()
    slope = 1+arb("0.05")/(cutoff*log2)**2
    left = N-CLIP
    band = 2*CLIP-N-2
    radius = CLIP-N//2
    assert 4*band > N+2 and cutoff < band < left and 4*radius < CLIP
    assert 4*(2+arb(CLIP-band)/3) < CLIP
    assert 0 < SHORT <= CLIP//2

    def reciprocal(lo, hi):
        return slope*((arb(hi)/lo).log()+1/(lo*log2))

    triangle = slope*(CLIP*(2*arb(CLIP)/N).log()+left*(2*arb(left)/N).log()
                      +radius/(left*log2))/CLIP
    narrow = (CLIP-band)*reciprocal(band, left+2)/(3*CLIP)
    assert triangle+narrow < arb("0.086")
    # A single prime above CLIP+1026 supplies the entire score without a loss.
    large_count = reciprocal(cutoff, CLIP+1026)
    loss = (arb("1.00016")*(cutoff+2)+1026*large_count+160*large_count**2)/CLIP
    assert loss+TWO**-600 < arb("0.00016")
    print("Triangular and narrow-band charges, normalized order loss",
          triangle.str(12), narrow.str(12), loss.str(12))


def transfers(depth, cap, clip):
    """Bound a capped uniform order, charging each explicit rational gate once."""
    log2 = TWO.log()
    low, high = mertens(depth)
    assert 40 <= depth <= 560
    theta = 1+arb("0.05")/(depth*log2)**2
    assert theta < arb("1.00016") and theta/log2 < 4
    assert clip in (SHORT, CLIP)
    mu = arb("0.086") if clip == CLIP else arb(0)
    order_loss = arb("0.00016") if clip == CLIP else arb("0.00032")
    row = WIDTH/low
    mean = RAW*(1-mu)/high - TWO**-600
    variance = ROWS*(1+arb(ROWS-1)/DOMAIN)*(row+row**2*mu*(1-mu))
    variance += 18*ROWS**2/low**2+TWO**-600
    repeats = comb(ROWS, 2)*row/DOMAIN
    squareful = RAW*(TWO**(-depth)+TWO**(HEIGHT//2+1-MIN_W))
    loss = repeats+squareful+order_loss*ROWS*row+TWO**-600
    # A budget in bits yields a bound on the total normalized weight consumed.
    width = UNIQUE_BITS-SHIFT-1
    annual = 4*YEAR_BITS*(2*arb(cap)*HEIGHT).log()/(width*clip*log2)
    allowance = arb(2*75*cap)/clip
    prime_mean = RAW*(1+TWO**-52)/(N*log2)
    bt_mean = 2*RAW*(1+TWO**-492)/(MIN_W*log2)

    def upper(expected):
        rhs = (annual+allowance+2)*expected+loss
        return ((variance.sqrt()+(variance+4*mean*rhs).sqrt())/(2*mean))**2+RISK

    target = arb("0.5")-RISK
    any_prime = 1-(1-prime_mean/ROWS)**ROWS
    if (depth, cap) in DEEP:
        # Test every survivor, granting success whenever the grid exceeds the cap.
        assert clip == CLIP
        survivor_mean = ROWS*row+TWO**-600
        survivor_var = survivor_mean*(1+arb(ROWS-1)/DOMAIN)+18*ROWS**2/low**2+TWO**-600
        assert survivor_mean < cap
        overflow = survivor_var/(cap-survivor_mean)**2
        deficit = mean-annual-allowance-2
        assert deficit > 0
        numerator = mean*any_prime+prime_mean*deficit+loss+variance.sqrt()/2
        chance = numerator/(mean+2*deficit)+overflow+RISK
        assert prime_mean/2 < chance < arb("0.5")
        print("Free depth, survivor upper, overflow bound, one-year chance upper",
              depth, survivor_mean.str(12), overflow.str(12), chance.str(14))
        return
    single = 2*target-prime_mean
    assert single > 0 and single > any_prime-target > 0
    needed = mean-(mean*(any_prime-target)+loss+variance.sqrt()/2)/single-2
    years = (needed-allowance)/annual
    assert 1 < years < 16
    print("Depth, clip, minimum transfer years for 50%", depth, clip, years.str(13))
    if clip == CLIP:
        assert upper(prime_mean) < arb("0.067") and upper(bt_mean) < arb("0.20")
        bypasses = int((needed-annual-allowance).ceil().unique_fmpz())
        assert 0 < bypasses < cap
        print("Minimum free skips allowed for 50% in one year, fraction of cap",
              bypasses, (arb(bypasses)/cap).str(12))
        print("Weight mean lower, deviation upper, loss upper, annual weight cap",
              mean.str(12), variance.sqrt().str(12), loss.str(12), (annual+allowance).str(12))
        print("One-year upper, fresh q and fixed eligible q",
              upper(prime_mean).str(13), upper(bt_mean).str(13))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    begin = process_time()
    exceptions()
    packed_score()
    for depth, cap in CASES:
        transfers(depth, cap, CLIP)
        transfers(depth, cap, SHORT)
    for depth, cap in DEEP:
        transfers(depth, cap, CLIP)
    prefix_control()
    audit()
    benchmark()
    print("CPU seconds", round(process_time()-begin, 3))
