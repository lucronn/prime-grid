"""One-root wrapped sieve, dense Euler certificates and conditional direct calendars."""

from collections import Counter
from decimal import Decimal as D, getcontext
from functools import cache
from math import ceil, factorial, isqrt, sqrt
from random import Random
from statistics import median
from time import process_time

from flint import fmpz

from prime_near_affine_trials import enumerate_hits, wrap_line
from prime_norm_window_reciprocal import HEIGHT, LN2, R as EXPONENT, WORD, public_primes

getcontext().prec = 50
LOSS = D(".002002")
LAMBDA = 175
G = EXPONENT+LAMBDA-3
DIGIT_CAP = G//2+2**17+3
DIGIT_LOSS = D(2)**-260
RAW_RATE = 3/(HEIGHT*LN2)
GRH_RATE = (1-D(2)**-80)*RAW_RATE
LIMIT = 2**24
YEAR = D(36525)*864
SQUARES = D(".0066899224")*(HEIGHT-2)


def split_exists(total, product):
    if total < 2 or total > product+1:
        return False
    disc = total**2-4*product
    return disc >= 0 and isqrt(disc)**2 == disc


def proof_checks():
    assert G == 64*2_595_259
    assert 2*LAMBDA+1 < EXPONENT-LAMBDA
    assert D(99999999)*D(10).ln() < (HEIGHT-1)*LN2 < HEIGHT*LN2 < D(100000000)*D(10).ln()
    assert 4*HEIGHT*LN2*D(2)**(EXPONENT-G) < D(2)**-80*RAW_RATE
    stats = Counter()
    for r, loss in ((7, 1), (9, 2), (11, 3), (13, 3)):
        power = 2**(r-loss)
        assert 2**(2*loss+1) < power
        for x in range(2**(r+loss-3)):
            u = 3+6*x
            n = 2**(2*r)+power*u+1
            assert n % 24 == 17 and n < 7*2**(2*r-2)
            product, total = divmod((n-1)//power, power)
            split = split_exists(total, product)
            if split:
                delta = isqrt(total**2-4*product)
                a, b = (total+delta)//2, (total-delta)//2
                assert a > 0 and b > 0 and (1+a*power)*(1+b*power) == n
            prime = bool(fmpz(n).is_prime())
            stats["small sum primes"] += prime and 2 <= total <= 2**(2*loss+1)
            for base in (3, 6):
                passes = pow(base, (n-1)//2, n) == n-1
                assert (passes and not split) == prime
                stats["Euler composites"] += passes and not prime
            stats["splits"] += split
            stats["prime"] += prime
            stats["labels"] += 1
    assert stats["splits"] and stats["small sum primes"]
    for a in range(1, 33):
        for b in range(1, 33):
            assert split_exists(a+b, a*b)
            stats["planted"] += 1
    print("dense certificates", dict(stats))


def digit_checks():
    assert 12*LIMIT*(D(-2*2**34)/G).exp() < DIGIT_LOSS
    checked = 0
    for bits in range(2, 15):
        period = 2**bits
        counts = Counter()
        for x in range(period):
            u = 3+6*x
            high, middle = divmod(u//2, period)
            assert high < 4 and u.bit_count() == 1+middle.bit_count()+high.bit_count()
            counts[middle] += 1
            checked += 1
        assert len(counts) == period and max(counts.values()) == 1
    print("digit checks, cap, union bound", checked, DIGIT_CAP, float(DIGIT_LOSS))


def top_word(remainder, top, root, period_mod_p, p, word):
    carry = (root-remainder)*pow(period_mod_p, -1, p) % p
    return (word*carry+top)//p, (-carry) % p


def rotation_checks():
    rng = Random(248)
    stats = Counter()
    for bits, word_bits in ((9, 4), (23, 12), (257, 64), (2075, 64)):
        period, word = 2**bits, 2**word_bits
        n = min(97, word//2)
        limb = period//word
        for p in (5, 7, 13, 23, 31):
            for _ in range(12):
                stride = rng.randrange(period) | 1
                for start in (0, period-1, limb, rng.randrange(period)):
                    line = wrap_line(start, stride, period, n)
                    a, b, q = line
                    scale = pow(2, EXPONENT-LAMBDA, p)
                    root = -(pow(2, 2*EXPONENT, p)+3*scale+1)*pow(6*scale, -1, p) % p
                    for value in (root, start % p, ((start+(n-1)*stride) % period) % p):
                        z, c = top_word(start % p, start//limb, value, period % p, p, word)
                        h, d = top_word(stride % p, stride//limb, 0, period % p, p, word)
                        inv = pow(p, -1, period)
                        assert z == ((start-value)*inv % period)//limb
                        assert h == (stride*inv % period)//limb
                        assert c*period % p == (start-value) % p
                        assert d*period % p == stride % p
                        shift = n-1 if h & 1 else 0
                        proposals = enumerate_hits((z+shift) % word, h | 1, word, n,
                                                   n-1+(word+p-1)//p)
                        got = {i for i in proposals if (c+i*d-(a+i*b)//q) % p == 0}
                        want = {i for i in range(n) if (start+i*stride) % period % p == value}
                        assert got == want
                        stats["top omitted"] += z != top_word(start % p, 0, value, period % p, p, word)[0]
                        stats["borrow"] += start % limb < value
                        stats["hits"] += len(got)
                        stats["excess"] += len(proposals)-len(got)
                        stats["roots"] += 1
    assert stats["top omitted"] and stats["borrow"]
    print("dense rotations", dict(stats))


def tree(primes, start, stride):
    levels = [[fmpz(p) for p in primes]]
    while len(levels[-1]) > 1:
        row = levels[-1]
        levels.append([row[i]*row[i+1] for i in range(0, len(row), 2)])
    modulus = levels[-1][0]
    values = [(start % modulus, stride % modulus)]
    for row in reversed(levels[:-1]):
        values = [(values[i//2][0] % p, values[i//2][1] % p) for i, p in enumerate(row)]
    return values


def tree_pilot():
    rng = Random(248)
    checked = 0
    for bits in (50, 63):
        panel = public_primes(2**bits, 8192)
        for size in (512, 2048, 8192):
            primes = panel[:size]
            width = 64*((bits*size)//64+1)
            start, stride = fmpz(rng.getrandbits(width)), fmpz(rng.getrandbits(width) | 1)
            elapsed = []
            for _ in range(3):
                begin = process_time()
                residues = tree(primes, start, stride)
                elapsed.append((process_time()-begin)*1e6/size)
            indexes = range(size) if size == 512 else [0, size-1]+rng.sample(range(1, size-1), 30)
            for i in indexes:
                assert residues[i] == (start % primes[i], stride % primes[i])
                checked += 1
            print("tree bits, leaves, median us/prime", bits, size, round(median(elapsed), 6))
    print("checked leaves", checked)


def bounds():
    assert 3/(D("1.782")*(63*LN2+1/(126*LN2))) > D("-3.33").exp()
    assert D("1.256")*2**63/(63*LN2) < 2**58
    rounding = D(33)*D(2)**(58*32-2075)/factorial(32)
    assert D("3.33")**32/factorial(32)+rounding < D("1e-16")
    for n in (5, 6, 7, 1000, 8_972_000, LIMIT):
        period = 2**2075
        m = (period-1)//(n-1)
        assert n*(m-m//2+m//4) < period
    # Unwrapped starts cannot have the required all-pairs inclusion bound.
    for period in range(128, 257):
        for n in range(5, 9):
            m = (period-1)//(n-1)
            pairs = {(d, 2*d) for d in range(m//4+1, m//2+1)}
            assert len({x for ab in pairs for x in ab}) == 2*len(pairs)
            assert n*(m-len(pairs)) < period
    print("unwrapped obstruction and supply bounds OK")


@cache
def survival(j):
    t = j*LN2
    return 3/(D("1.781")*(t-D(".5")/t))+D("1e-16")


@cache
def prime_count(j, sparse):
    t = j*LN2
    pad = D("1.00000000000001") if sparse else D(1)
    return ceil(pad*2**j/t*(1+D("1.5")/t))


def score(blocks, n, first, later, c, rate):
    z = n*rate
    assert 0 < z < 1
    failure = D(1)
    for j, copies in ((first, 1), (later, blocks-1)):
        root = (n*survival(j)).sqrt()
        debit = (D(1+c*c).sqrt()-c)/(2*(root+c))
        prob = z-z*z/2-debit-D(2)**-16-D(2)**-70
        failure *= (1-max(D(0), prob))**copies
    return 1-failure-LOSS


def length(blocks, first, later, c, rate):
    # Search in floating point, then verify the boundary in Decimal for each winner.
    raw = float(rate)
    one, many = float(survival(first)), float(survival(later))
    loss = (sqrt(1+c*c)-c)/2

    def enough(k):
        n = 1000*k
        z = n*raw
        miss = 1-z+z*z/2+2**-16+2**-70
        initial = miss+loss/(sqrt(n*one)+c)
        recurring = miss+loss/(sqrt(n*many)+c)
        return min(1, initial)*min(1, recurring)**(blocks-1) <= .497998

    low, high = 0, LIMIT//1000
    if not enough(high):
        return None
    while high-low > 1:
        mid = (low+high)//2
        if enough(mid):
            high = mid
        else:
            low = mid
    return high*1000


@cache
def block_cost(n, j, c, sparse):
    cutoff = 2**j
    count = prime_count(j, sparse)
    mu = n*survival(j)
    attempts = ceil(mu+c*mu.sqrt())
    random_bytes = (520 if sparse else G//4)+16*n
    proposal_mass = D("3.33") if sparse else D("3.5")
    cap = 65536*(proposal_mass*n+D(count*n*n)/WORD)
    if sparse:
        cap *= D("1.00000000000001")
    setup = 4660+80*((random_bytes+41_524_200)//41_524_201)
    fixed = D(setup)+D(".0010003")*n+D("1.25e-8")*cutoff+D("2.5e-7")*ceil(cap)
    return attempts, fixed, count


def calendar(policy, us, ms, sparse, capped):
    blocks, n, first, later, c = policy
    a, first_fixed, first_count = block_cost(n, first, c, sparse)
    b, next_fixed, next_count = block_cost(n, later, c, sparse)
    price = D(us)/10**6
    total = a+(blocks-1)*b
    initial = first_fixed+price*first_count+total
    recurring = next_fixed+price*next_count
    digits = 2078 if sparse else (DIGIT_CAP if capped else G+3)
    linear = D(ms)*digits/1000
    step = SQUARES+1+2*linear
    replay = SQUARES+1+3*linear
    end = initial+max(total*step, recurring+(blocks-1)*b*step,
                      (blocks-1)*recurring+b*step)
    return (end+replay+75*86400)/YEAR, total, a, b


def check(policy, us, ms, rate, sparse, capped=False):
    blocks, n, first, later, c = policy
    before = score(blocks, n-1000, first, later, c, rate)
    after = score(blocks, n, first, later, c, rate)
    if capped:
        assert after-D(".5") > DIGIT_LOSS
    assert before < D(".5") <= after
    years, total, a, b = calendar(policy, us, ms, sparse, capped)
    clock = D(0)
    elapsed = D(total)
    for j in [first]+[later]*(blocks-1):
        cap, fixed, count = block_cost(n, j, c, sparse)
        elapsed += fixed+D(us)*count/10**6
        unit = D(ms)*(DIGIT_CAP if capped else (2078 if sparse else G+3))/1000
        clock = max(clock, elapsed)+cap*(1+SQUARES+2*unit)
    assert abs((clock+75*86400+SQUARES+1+3*unit)/YEAR-years) < D("1e-35")
    print(us, ms, "cap" if capped else "full", policy, (a, b, total),
          f"{years:.6f}", f"{before:.12f}", f"{after:.12f}")


def grid(prices, lo, hi, rate, sparse=False):
    policies = []
    for blocks in range(4, 13):
        for first in range(lo, hi+1):
            for later in range(first, hi+1):
                for c in (1, 2, 4):
                    n = length(blocks, first, later, c, rate)
                    if n is not None:
                        policies.append((blocks, n, first, later, c))
    print("policies, sparse, density", len(policies), sparse, float(rate))
    for price in prices:
        modes = [(0, False), (1, False)]
        if not sparse:
            modes.append((1, True))
        for ms, capped in modes:
            best = min(policies, key=lambda policy: calendar(policy, price, ms, sparse, capped)[0])
            check(best, price, ms, rate, sparse, capped)


def annual_limit():
    # Give the strategy the full TF63 list for free. Only the flag count is known.
    t = 63*LN2
    survivors = 3/(D("1.782")*(t+1/(2*t)))-D("1e-16")
    # 2^-100 covers both integer rounding and the removal of ten previous picks.
    rate = (GRH_RATE+D(2)**-100)/(survivors-D(2)**-100)
    assert 10 < 2**(G-100)
    for ms in (0, 1):
        linear = D(ms)*DIGIT_CAP/1000
        step = SQUARES+1+2*linear
        replay = SQUARES+1+3*linear
        trials = int((YEAR-75*86400-replay)//step)
        assert trials <= 10
        need = 1-(1-D(".502002"))**(D(1)/trials)
        gross = 1-(1-rate)**trials
        print("annual ms, trials, gross, target rate, enrichment", ms, trials, float(gross),
              float(need), float(need/rate))


if __name__ == "__main__":
    proof_checks()
    digit_checks()
    bounds()
    rotation_checks()
    tree_pilot()
    for price, later in ((3, 63), (6, 62)):
        for ms in (0, 1):
            check((6, 8_972_000, 57, later, 1), price, ms, RAW_RATE, True)
    grid((3,), 54, 63, RAW_RATE*D(".9"), True)
    grid((13_000, 26_000), 40, 54, GRH_RATE)
    grid((10, 30, 100), 40, 63, GRH_RATE)
    annual_limit()

