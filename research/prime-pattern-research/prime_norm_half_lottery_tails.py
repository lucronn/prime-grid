"""Finite support bounds and independent noisy queries of a signed product."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb, gcd, isqrt, lcm, prod

from flint import arb

from prime_norm_half_lottery_anchors import unary
from prime_norm_half_lottery_inert import bit, indices, packed
from prime_norm_half_lottery_lines import first, second
from prime_norm_half_lottery_orbits import sites
from structure import primes_through


CAP = 7_600_000
MARKS = Fr(96, 100)
SCALE = 10**9
UPPER = 169_000
LOWER = 1_250


def reciprocal_tails(primes, depth, unit):
    """Bound the elementary symmetric sums, collecting the last tail separately."""
    terms = [unit]+[0]*(depth+1)
    for p in primes:
        terms[-1] += (terms[-2]+terms[-1]+p-1)//p
        for j in range(depth, 0, -1):
            terms[j] += (terms[j-1]+p-1)//p
    return terms


def corner_price():
    primes = [p for p in primes_through(2**22+1) if p >= 17 and p % 3 == 2]
    assert len(primes) == 148076
    for count in (6, 9, 12):
        selected = primes[:count]
        common = prod(selected)
        exact = [sum(common//prod(group) for group in combinations(selected, k))
                 for k in range(count+1)]
        for depth in range(count):
            assert reciprocal_tails(selected, depth, common) == (
                exact[:depth+1]+[sum(exact[depth+1:])])
    unit = 1 << 100
    terms = reciprocal_tails(primes, 16, unit)
    visits = 0
    for depth in range(17):
        error = Fr(4*sum(terms[depth+1:]), unit)
        visits += comb(len(primes), depth)
        if depth in (0, 1, 2) or error*CAP < 1:
            print("corner depth", depth, "risk per bit", float(error),
                  "both", float(CAP*error), "number of subsets", visits-1)
        if error*CAP < Fr(1, 50):
            break
    else:
        raise AssertionError("deeper tail needed")


def odds(p):
    return Fr(p-1, p*p-p+1)


def supported(primes, cutoff):
    """Squarefree indices built by including each admissible prime at most once."""
    factors = {1: ()}
    for p in primes:
        factors.update({n*p: ps+(p,) for n, ps in factors.items() if n*p <= cutoff})
    return factors


def finite_sieve():
    stats = Counter()
    for cutoff, all_primes, step in product((11, 31, 67, 127), (False, True), (1, 5, 22)):
        primes = [p for p in primes_through(cutoff)
                  if p > 3 and step % p and (all_primes or p % 3 == 2)]
        factors = supported(primes, cutoff)
        weights = {n: prod((odds(p) for p in ps), start=Fr(1)) for n, ps in factors.items()}
        total = sum(weights.values())
        density = {n: prod((Fr(p-1, p*p) for p in ps), start=Fr(1))
                   for n, ps in factors.items()}
        coeff = {n: (-1)**len(ps)*sum(w for v, w in weights.items() if v % n == 0)
                 / (density[n]*total) for n, ps in factors.items()}
        assert coeff[1] == 1 and all(abs(v) <= 1 for v in coeff.values())
        main = sum(coeff[u]*coeff[v]*density[u]*density[v]/density[gcd(u, v)]
                   for u in factors for v in factors)
        assert main == 1/total
        stats["main terms"] += 1
        counts = Counter()
        for i in range(173):
            label = 31+96*(11+step*i)
            bad = prod(p for p in primes if label % p == 0 and label % (p*p))
            value = sum(weight for n, weight in coeff.items() if bad % n == 0)
            assert value**2 >= int(bad == 1)
            counts[bad] += 1
            stats["positions"] += 1
        for k in {lcm(u, v) for u in factors for v in factors}:
            ps = [p for p in primes if k % p == 0]
            expected = 173*prod((Fr(p-1, p*p) for p in ps), start=Fr(1))
            observed = sum(v for n, v in counts.items() if n % k == 0)
            assert abs(observed-expected) <= 2**len(ps)
            stats["endpoints"] += 1
        if step == 1:
            reciprocal = sum(Fr(1, n) for n in factors)
            conversion = prod(1-Fr(1, p**3+1) for p in primes)
            assert total >= reciprocal*conversion
            stats["conversions"] += 1
    print("finite sieve", dict(stats))


def harmonic_checks():
    limit = 127
    primes = primes_through(limit)
    for full in (False, True):
        keep = [p for p in primes if p > 3 and (full or p % 3 == 2)]
        indices = supported(keep, limit)
        convolution = Counter()
        rest = Counter({1: 1})
        for p in primes:
            local = {1: 1}
            power = p
            while power <= limit:
                if full:
                    local[power] = int(p <= 3 or power == isqrt(power)**2)
                elif p <= 3:
                    local[power] = 2 if p == 2 else 1
                elif p % 3 == 2:
                    local[power] = int(power == isqrt(power)**2)
                power *= p
            rest = Counter({u*v: a*b for u, a in rest.items() for v, b in local.items()
                            if u*v <= limit and a*b})
        for a in indices:
            for b in ([1] if full else indices):
                for r, weight in rest.items():
                    d = a*b*r
                    if d > limit:
                        continue
                    for j in range(1, 2 if full else limit//d+1):
                        convolution[d*j] += weight*(1 if full else (0, 1, -1)[j % 3])
        assert all(convolution[n] == 1 for n in range(1, limit+1))
    print("harmonic coefficients", 2*limit)


def constants():
    """Enclose finite products with explicit tails, using ball arithmetic."""
    bound = 10000
    primes = primes_through(bound)[2:]
    inert = [p for p in primes if p % 3 == 2]
    remainder = prod(1+arb(1)/(p*p-1) for p in inert)*(arb(1)/(bound-1)).exp()
    inflation = prod(1+arb(p-1)/(p*(p*p-p+1)) for p in inert)*(arb(1)/bound).exp()
    conversion = prod(1-arb(1)/(p**3+1) for p in inert)*(1-arb(1)/(2*bound**2))
    all_conversion = prod(1-arb(1)/(p**3+1) for p in primes)*(1-arb(1)/(2*bound**2))
    assert all_conversion > .97
    log2 = arb(2).log()
    character = arb.pi()/(3*arb(3).sqrt())

    def denominator(bits):
        return conversion*((bits*log2-1)/(character*remainder*9/2)).sqrt()

    print("Euler R, inflation, conversion", remainder*9/2, inflation, conversion)
    print("inert denominators", denominator(166096300), denominator(1149900))
    upper_rate = inflation/denominator(166096300)
    zlog = 110730800*log2
    assert (arb(1)/20).exp()*(1+20*zlog).log() < 23
    lower_rate = 24*arb("1.1")*arb("3.30")/(arb(".97")*zlog)
    for bits, power, width in ((166096300, 2, 332192781), (110730800, 3, 332192781),
                               (1149900, 2, 2300000)):
        assert (2 if power == 3 else 1)*(1+bits)**2 < 2**(width-power*bits-100)
    assert upper_rate+arb(2)**-100 < arb(UPPER)/SCALE
    assert (inflation-1)/denominator(166096300)+arb(2)**-100 < arb(9300)/SCALE
    assert lower_rate+arb(2)**-100 < arb(LOWER)/SCALE
    assert 329858571+2300000+100 < 332192781
    omitted = (arb(11054546)/2**25+arb(3092243)/(22*2**22)).exp()/arb(".30733")
    guarded = arb("5.375")*(omitted/denominator(1149900)+arb(2)**-100)
    guarded += 2*(arb(2)**-25+arb(2)**-100)
    print("support upper, lower, guarded", upper_rate, lower_rate, guarded)
    assert guarded < arb(".05")


def tail(n, k, p, scale):
    return sum(comb(n, i)*p**i*(scale-p)**(n-i) for i in range(k, n+1))


def risk(n, k, p):
    if p >= SCALE:
        return 1, 1
    extra = CAP*tail(n, k, p, SCALE)
    missed = 96*tail(n, n-k+1, p, SCALE)
    return 100*extra+missed, 100*SCALE**n


def per_bit(c, mode):
    turns = 3473393//(4*c)
    if mode == "all clipped":
        return turns*UPPER
    if mode == "complete prefix":
        prefix = 262129//(8*(c+1))
        complete = 3473393//(8*c)
        suffix = 1+(3473393+8*(prefix+1))//(8*c)
        return suffix*UPPER+9300*prefix+complete*LOWER
    upper = 3735522//(8*c)
    return upper*UPPER+(turns-upper)*LOWER


def folded_product(xs, ys, period):
    left = packed(x % period for x in xs)
    right = packed(y % period for y in ys)
    word = 0
    for x in indices(left):
        word ^= right << x
    return (word & ((1 << period)-1)) ^ (word >> period)


def signed_panels():
    stats = Counter()
    small = primes_through(127)[2:]
    for limit in (600, 1200, 2400):
        xs, ys = unary(limit)
        product_counts = Counter(x+y for x in xs for y in ys)
        clipped, full = [], []
        for v in range(2*limit+1):
            points = list(sites(v))
            count = sum(first(x, branch) <= limit and second(y) <= limit
                        for x, y, branch in points)
            assert count == product_counts[v]
            label = 96*v+31
            bad = [p for p in small if label % p == 0 and label % (p*p)]
            if any(p % 3 == 2 for p in bad):
                assert not points
                stats["forced empty"] += 1
            if len(bad) > 1:
                assert len(points) % 2 == 0
                stats["forced even"] += 1
                stats["odd when clipped"] += count % 2
            full.append(len(points) % 2)
            clipped.append(count % 2)
        periods = range(limit//4, limit//2+1)
        words = {q: folded_product(xs, ys, q) for q in periods}
        for s in range(17*limit//20, limit+1):
            if gcd(96*s+31, 5*7*11) > 1:
                continue
            stats["screened positions"] += 1
            assert clipped[s] == full[s]
            for c in range(1, 25):
                unit = 7
                prefix = (limit-s)//((c+1)*unit)
                upper = (2*limit-s)//(c*unit)
                assert prefix+s//(c*unit) <= limit//(c*unit)
                assert upper-prefix <= 1+(limit+unit*(prefix+1))//(c*unit)
                stats["suffix checks"] += 1
            errors = []
            for q, word in words.items():
                reply = bit(word, s % q)
                assert reply == sum(clipped[s % q::q]) % 2
                stats["cyclic queries"] += 1
                stats["wrong clip"] += reply != sum(full[s % q::q]) % 2
                err = reply != full[s]
                errors.append(err)
                if err:
                    stats["loss" if full[s] else "addition"] += 1
            sample = errors[::limit//16]
            assert len(sample) == 5
            failures = sum(sum(draw) >= 2 for draw in product(sample, repeat=3))
            assert failures == tail(3, 2, sum(sample), len(sample))
            stats["triples"] += len(sample)**3
            stats["reused period differs"] += failures != sum(sample)*len(sample)**2
    print("signed panels", dict(stats))


def optimize():
    assert 2*1024*32767*(Fr(130289, 10**13)+Fr(1259, 10**12)) < MARKS
    for mode, majority in product(("all clipped", "negative only", "complete prefix"), (True, False)):
        best = None
        for n in range(1, 65):
            for k in ([n//2+1] if majority else range(1, n+1)):
                low, high = 0, 10001
                while low+1 < high:
                    c = (low+high)//2
                    loss, denom = risk(n, k, per_bit(c, mode))
                    if loss*50 < denom:
                        high = c
                    else:
                        low = c
                if high > 10000:
                    continue
                result = (n*(high+1), n, k, high)
                if best is None or result < best:
                    best = result
        width, n, k, c = best
        error = per_bit(c, mode)
        debit = Fr(*risk(n, k, error))
        print(mode, "majority", majority, "cost n k c", best,
              "p", error/SCALE, "debit", float(debit),
              "floors", [float(Fr(v)-debit) for v in (".5255148", ".5235489")])
    for n in range(1, 65):
        losses = [(k, Fr(*risk(n, k, SCALE//20))) for k in range(1, n+1)]
        passing = [(k, loss) for k, loss in losses if loss < Fr(1, 50)]
        if passing:
            print("guarded", n, [(k, float(r)) for k, r in passing])
            break
    n, k, c = 21, 15, 581
    assert best == (12222, n, k, c)
    p = per_bit(c, "complete prefix")
    print("raw and expected marked bounds", CAP, float(MARKS),
          "false positive", CAP*tail(n, k, p, SCALE)/SCALE**n,
          "false negative", float(MARKS*tail(n, n-k+1, p, SCALE)/SCALE**n))
    print("extra draw bytes", (n*332192781+7)//8, "extra scan seconds", n*CAP//1000,
          "width reduction", 1-n*(c+1)/102602.518)
    for slow, fast in ((15375589, 17368916), (16448608, 18109703)):
        print("remaining", slow-n*(80+CAP//1000), fast-n*(16+CAP//1000))


def short_periods():
    """One anchor transcript fixes one residue, including any adaptive termination."""
    stats = Counter()
    for size in (509, 1031, 2077):
        cells = {}
        for a in range(size):
            replies = []
            for q in (5, 7, 6 if a % 5 < 2 else 10):
                replies.append((q, a % q))
            if a % 7 in (1, 3):
                q = 9 if replies[-1][1] % 2 else 14
                replies.append((q, a % q))
            cells.setdefault(tuple(replies), []).append(a)
        for replies, members in cells.items():
            modulus = lcm(*(q for q, _ in replies))
            assert members == list(range(members[0] % modulus, size, modulus))
            assert len(members) >= size//modulus
            stats["leaves"] += 1
            stats["partial"] += size % modulus != 0
            stats["singletons"] += len(members) == 1
    print("adaptive observations", dict(stats))
    scale = 1 << 64
    density = scale
    for p in primes_through(2**22+1)[2:]:
        density = density*(p-1)//p
    assert 100*density > 11*scale
    for bits in (0, 26000000, 104000000, 157000000, 157700000):
        height = 166096762-2*(2**22+1)-24-bits
        log_z = (height//2-64)*arb(2).log()
        price = 3*(arb(bits)/(22*2**22)).exp()/log_z + arb(2)**-128
        cap = price/arb(".11")
        print("residue bits", bits, "height", height, "posterior below", cap)
        if bits == 0:
            prime_after_caps = arb("1.30288e-8")-cap*arb(".00115922")
            assert prime_after_caps > arb("1.245e-8")
        if bits == 26000000:
            p = arb("1.30288e-8")
            alpha = (p-cap*arb("1.42879e-8"))/(p+price*(1+arb(2)**-100))
            assert alpha > arb(".1301")
            print("minimum uniform error above", alpha)
        if bits == 104000000:
            error = arb(".12786655")
            required = prime_after_caps*(1-error)**2
            possible = price*(arb("1.42879e-8")/arb(".11")+error**2*(1+arb(2)**-100))
            assert required > possible
            print("two-vote required and possible", required, possible)
        if bits == 157700000:
            assert cap < arb(".05434")


def dyadic_price(bits):
    """Spend the available prime-product bits in decreasing order of cost per bit."""
    remaining = bits
    inflation = arb(0)
    j = 22
    while remaining:
        used = min(remaining, 1 << (j+1))
        inflation += arb(used)/(j*2**j)
        remaining -= used
        j += 1
    half_height = (157708128-bits)//2-64
    return 3*inflation.exp()/(half_height*arb(2).log())+arb(2)**-128


def stable_price():
    for budget in (26000000, 157000000, 157700000):
        print("dyadic cap", budget, dyadic_price(budget)/arb(".11"))
    retained_prime = arb("1.30288e-8")-arb(".00115922")*dyadic_price(0)/arb(".11")
    price = dyadic_price(26000000)
    error = ((retained_prime-price*arb("1.42879e-8")/arb(".11")) /
             (retained_prime+price*(1+arb(2)**-100)))
    assert error > arb(".1366")
    print("capped error", error)
    budget = 157000000
    cap = dyadic_price(budget)/arb(".11")
    print("expected log lcm beyond", budget*(arb(".5")-cap))
    for bits in (32, 64, 128, 1024, 4096):
        draws = budget//bits
        tolerance = arb(".00225")*(arb(bits)/64).sqrt()
        bound = cap+2*CAP*(-2*draws*tolerance**2).exp()
        assert bound < arb(".0005")
        print("stable", bits, draws, tolerance, bound)


def stable_panel():
    limit = 600
    xs, ys = unary(limit)
    targets = [s for s in range(510, limit+1) if gcd(96*s+31, 5*7*11) == 1]
    stats = Counter()
    # Each exact score is in fifths and each sample score in thirds.
    # Scale to sixtieths so the threshold 1/2 and tolerance .15 are integral.
    def select(scores):
        top = max(scores)
        return scores.index(top) if top >= 30 else None

    for periods in ((5, 7, 11, 13, 17), (6, 9, 12, 15, 18), (5, 5, 7, 10, 14)):
        words = [folded_product(xs, ys, q) for q in periods]
        for index in range(len(targets)-3):
            slots = targets[index:index+4]
            votes = [[bit(word, s % q) for s in slots] for word, q in zip(words, periods)]
            scores = [12*sum(column) for column in zip(*votes)]
            best, second_best = sorted(scores, reverse=True)[:2]
            stable = best < 21 or (best > 39 and best-second_best > 18)
            chosen = select(scores)
            stats["panels"] += 1
            stats["ties"] += best == second_best
            stats["stable"] += stable
            stats["near boundary"] += abs(best-30) <= 9
            for sample in product(votes, repeat=3):
                empirical = [20*sum(column) for column in zip(*sample)]
                close = all(abs(a-b) <= 9 for a, b in zip(empirical, scores))
                changed = select(empirical) != chosen
                assert not (stable and close and changed)
                stats["triples"] += 1
                stats["stable and close"] += stable and close
                stats["unstable changes inside"] += close and changed
                stats["stable changes outside"] += stable and changed
    print("stability panel", dict(stats))


if __name__ == "__main__":
    corner_price()
    finite_sieve()
    harmonic_checks()
    constants()
    signed_panels()
    optimize()
    short_periods()
    stable_price()
    stable_panel()
