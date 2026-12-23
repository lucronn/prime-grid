"""Short binary lists on the actual prime packet laws, using finite differences."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, gcd, isqrt, prod
from random import Random

from flint import arb, ctx

from prime_norm_half_lottery_inert import bit, indices
from structure import primes_through


INITIAL_BITS = 22_889_252+172*64
ANCHORS = {"deep": 166_096_762, "shallow": 221_461_780}
ERROR_BITS = 200
SLOTS = 2*1024*32767


def popular_sums():
    checks = Counter()
    for n in range(2, 9):
        sets = [tuple(indices(word)) for word in range(1, 1 << n)]
        subgroup = max(d for d in range(1, n) if n % d == 0)
        for u, v in product(sets, repeat=2):
            if len(u) < len(v) or len(u)+len(v) > n:
                continue
            values = Counter((a+b) % n for a in u for b in v)
            for t in range(1, len(v)+1):
                loss = t*(len(u)+len(v)-t)-sum(min(t, a) for a in values.values())
                assert 4*loss <= subgroup**2
                assert loss <= t*subgroup
                checks["cutoffs"] += 1
                checks["loss"] += int(loss > 0)
                checks["sharp"] += int(4*loss == subgroup**2)
    for n in (9, 15):
        group = range(0, n, 3)
        t = len(group)//2
        counts = Counter((a+b) % n for a in group for b in group)
        total = sum(min(t, a) for a in counts.values())
        assert total == t*len(group) < t*(2*len(group)-t)
        checks["odd counterexample"] += 1
    print("popular sums", dict(checks))


def difference(word, n, shift):
    s = shift % n
    return word ^ ((word >> s) | ((word & ((1 << s)-1)) << (n-s)))


def minority(word, n):
    return min(word.bit_count(), n-word.bit_count())


def cap_checks():
    checks = Counter()
    for n in range(3, 12, 2):
        subgroup = max(d for d in range(1, n) if n % d == 0)
        for word in range(1 << n):
            weights = [minority(difference(word, n, h), n) for h in range(n)]
            p = minority(word, n)
            # Fixed .05 clip: count how frequently the .90 drift survives small groups.
            clipped = sum(min(80*w*(n-w), n*n) for w in weights)
            old = min(80*p*(n-p), n*n)
            checks["weak fixed drift"] += int(10*clipped < 9*n*old)
            for top in range(1, n+1):
                # u = top/(2n), clear the denominator 4n².
                price = 2*sum(min(2*w, top) for w in weights)
                assert price >= min(4*n*p, 2*n*top-top*top-4*(subgroup**2+1))
                assert price >= min((8*n-2*top)*p, 2*n*top-top*top-4*top*(subgroup+1))
                checks["caps"] += 1
            if n <= 7:
                for h, j in product(range(n), repeat=2):
                    assert difference(difference(word, n, h), n, j) == (
                        difference(difference(word, n, j), n, h))
                    checks["commute"] += 1
    assert difference(1, 2, 1) == 3 and minority(3, 2) == 0
    assert difference(1, 2, 0) == 0
    print("cap and direction", dict(checks))


def split_residues(b, n, leaves):
    if leaves == 1:
        return [b]
    half = b*pow(2, -1, n) % n
    left = leaves//2
    return split_residues(half, n, left)+split_residues(half, n, leaves-left)


def direction_controls():
    rng = Random(199)
    checks = Counter()
    for n in (3, 5, 9, 11, 15):
        for k, b in product(range(1, 9), range(n)):
            word = rng.getrandbits(n)
            target = difference(word, n, b)
            for h in split_residues(b, n, k):
                word = difference(word, n, h)
            assert word == target
            checks["collapse"] += 1
    for length, strides in product((17, 31, 105, 211), ((3,), (3, 5), (3, 5, 7))):
        for trial in range(8):
            # All 3² equally likely ordered draws for each direction.
            initial = rng.getrandbits(length)
            words = [initial]
            for g in strides:
                words = [difference(word, length, (a-b)*g)
                         for word in words for a, b in product(range(3), repeat=2)]
            mean = Fraction(length-2*initial.bit_count(), length)
            final = Fraction(sum(length-2*word.bit_count() for word in words), length*len(words))
            assert final >= mean**(2**len(strides))
            checks["Jensen"] += 1
    # True unwrapped differences on a truncated integral interval.
    for length, periods in product((31, 121, 385), ((3, 5, 7), (5, 7, 11))):
        tables = [rng.getrandbits(q) for q in periods]
        seq = [sum(bit(w, x % q) for w, q in zip(tables, periods)) % 2
               for x in range(length)]
        for g in periods[1:]:
            seq = [a ^ b for a, b in zip(seq, seq[g:])]
        reduced = tables[0]
        for g in periods[1:]:
            reduced = difference(reduced, periods[0], g)
        assert seq == [bit(reduced, x % periods[0]) for x in range(len(seq))]
        checks["interval"] += 1
    # Equal balanced summands can cancel on a short interval or with shared factors.
    assert all(bit(3, x % 5) == bit(3, x % 7) for x in range(5))
    assert bit(3, 5 % 5) != bit(3, 5 % 7)
    assert all((x % 6) % 3 == (x % 9) % 3 for x in range(18))
    assert gcd(6, 9) > 1
    print("directions", dict(checks))


def transfer_controls():
    rng = Random(199)
    checks = Counter()
    for n in range(1, 9):
        for _ in range(12):
            deficits = [Fraction(rng.randrange(17), 16) for _ in range(n)]
            terms = [Fraction(1)]
            for a in deficits:
                terms = [v-a*w for v, w in zip(terms+[0], [0]+terms)]
            exact = prod(1-v for v in deficits)
            for t in range(0, n+1, 2):
                assert exact <= sum(terms[:t+1]) <= exact+abs(terms[t])
                checks["upper"] += 1
    for n in range(1, 8):
        for count in range(n+1):
            for t in range(1, n+1):
                terms = [(-2)**j*comb(count, j) for j in range(t+1)]
                assert abs((-1)**count-sum(terms[:t])) <= abs(terms[t])
                checks["Taylor"] += 1
    for q, r in ((5, 7), (7, 9)):
        for _ in range(80):
            x = [rng.randrange(2) for _ in range(q)]
            y = [rng.randrange(2) for _ in range(r)]
            prime = [rng.randrange(2) for _ in range(q)]
            if 2*sum(x) > q:
                x = [1-v for v in x]
                y = [1-v for v in y]
            if 2*sum(y) > r:
                continue
            hits = sum((a ^ b)*p for a, p in zip(x, prime) for b in y)
            assert hits == (r-2*sum(y))*sum(a*p for a, p in zip(x, prime))+sum(y)*sum(prime)
            checks["two packets"] += 1
    print("transfer", dict(checks))


def joint_controls():
    """Compare the exact mixed expansion of a choice on the observed support."""
    rng = Random(199)
    checks = Counter()
    for n in range(1, 9):
        fixed = [rng.randrange(16) for _ in range(n)]
        for default in (0, 1, 8, 15):
            answers = []
            for subset in range(1 << n):
                word = default
                for j in indices(subset):
                    word ^= fixed[j]
                winner = word & -word
                answers.append(winner)
                checks["multiple positives"] += int(word.bit_count() > 1)
            for winner in (0, 1, 2, 4, 8):
                coeffs = [int(value == winner) for value in answers]
                truth = coeffs[-1]
                for j in range(n):
                    for subset in range(1 << n):
                        if bit(subset, j):
                            coeffs[subset] -= coeffs[subset ^ (1 << j)]
                terms = [0]*(n+1)
                for subset, coeff in enumerate(coeffs):
                    terms[subset.bit_count()] += coeff
                assert sum(terms) == truth
                for t in range(1, n+1):
                    assert abs(truth-sum(terms[:t])) <= 2**t*comb(n, t)
                    checks["remainders"] += 1
    print("joint decoding", dict(checks))


def basis_controls():
    rng = Random(199)
    checks = Counter()
    for size in range(1, 7):
        for value in range(1 << size):
            hits = sum((mask & value).bit_count() % 2 for mask in range(1, 1 << size))
            assert hits == (1 << (size-1) if value else 0)
            checks["averages"] += 1
        for length in (7, 29, 61):
            for trial in range(20):
                raw = [rng.getrandbits(length) if trial else 0 for _ in range(size)]
                span = [0]
                for word in raw:
                    if all(100*(word ^ y).bit_count() > 43*length for y in span):
                        span += [word ^ y for y in span]
                assert len(set(span)) == len(span)
                zero = (1 << length)-1
                for y in span:
                    zero &= ~y
                for word in raw:
                    residue = min((word ^ y for y in span), key=int.bit_count)
                    assert 100*residue.bit_count() <= 43*length
                    assert residue & zero == word & zero
                    checks["residuals"] += 1
    print("basis", dict(checks))


def upper_integer(x):
    # Use the certified upper endpoint, allowing either neighbor near an integer.
    return int(x.upper().ceil().unique_fmpz())


def prime_price(path):
    h = ANCHORS[path.removesuffix(" GRH")]-INITIAL_BITS-1
    # One more block, plus the factors at two and three.
    w = 2**25
    log_w = arb(w).log()
    inverse = arb("1.782")*log_w*(1+1/(2*log_w**2))
    inverse *= (arb(INITIAL_BITS+72)/(25*(w-1))).exp()
    level = (h-100064)//2
    denominator = arb(level)*arb(2).log()
    if path.endswith("GRH"):
        assert h-64-166096420-29 > 100000
        denominator = 99999999*arb(10).log()
    cost = inverse/denominator+arb(2)**-1000
    return h, Fraction(upper_integer(cost*10**10), 10**10)


def budgets(h, alpha, groups, steep):
    """Return a sufficient residual log-lcm allowance with the joint error price."""
    k = groups-1
    slope = arb(1)
    limit = arb(1)/2
    for _ in range(k):
        u = limit/slope
        if steep:
            limit *= 1-u-arb(4)/1024
            slope *= 2-u
        else:
            limit -= u**2+arb(2)/1024**2
    assert limit > 0 and slope >= 1
    density = arb(alpha.numerator)/alpha.denominator
    loss = upper_integer(-(1-2*density).log()*2**k)
    if loss > h:
        return None
    order = 4*(loss+10)+64
    assert (arb(1).exp()*(loss+3)/order).log()*order < -loss-10
    shift_bits = 98*order+2*loss+80
    group_bits = h-shift_bits-2*loss-100
    if group_bits <= 64:
        return None
    cap = Fraction(groups*(loss+2), 2)
    inverse = max(12/slope, 1/limit)
    blocks = upper_integer(arb(cap.numerator)*inverse/cap.denominator)+3001
    if blocks >= 2**29:
        return None
    weight = min(64, 67-blocks.bit_length())
    assert weight >= 37
    margin = h-weight*blocks-35*3001-20
    if margin < 1000:
        return None
    assert (arb(1).exp()/3).log()*3000 < -2*ERROR_BITS*arb(2).log()
    return groups*(group_bits-64), groups, loss, order, blocks, margin, float(limit)


def width(log_lcm):
    # Split at an integer power of two. Charge 64 bits for every small higher-power base.
    best = 0
    for j in range(21, 37):
        x = 2**j
        free = log_lcm-x-40-64*isqrt(x)
        best = max(best, free*x//j)
    return min(best, 2**66)


def experiments():
    assert len(primes_through(1024)) == 172
    assert INITIAL_BITS == 22900260
    debit = arb(3)/(83000000*arb(2).log())/(2**22+1)
    debit += arb(2)**-127+arb(2)**(128+166000000-ANCHORS["deep"])
    assert debit*SLOTS < arb("8.35e-7")
    print("screened composite debit", float(debit*SLOTS))
    for path in ("deep", "shallow", "shallow GRH"):
        h, price = prime_price(path)
        print("path, h, price", path, h, float(price))
        for name in ("list 1", "list 2", "list 10", ".041", ".045", ".05", ".10"):
            if name.startswith("list"):
                count = int(name.split()[-1])
                alpha = Fraction("2.01")*count*price
                ceiling = count*price/alpha
            else:
                alpha = Fraction(name)
                sparse = 1+Fraction("1.12")*7600000*price
                slope = max(sparse, 1/(alpha-price))
                ceiling = slope*Fraction(".020000835")+(sparse-1)*price
            assert ceiling+Fraction(1, 2**100) < Fraction(1, 2)
            assert -(1-arb(2)*alpha.numerator/alpha.denominator).log()/2 < (
                arb("1.12")*alpha.numerator/alpha.denominator)
            grids = [[budgets(h, alpha, m, steep) for m in range(1, 41)]
                     for steep in (False, True)]
            old, best = [max(row for row in grid if row is not None) for grid in grids]
            assert best[0] >= old[0]
            assert best[1] < 40
            neighbor = grids[1][best[1]]
            print(name, "ceiling", round(float(ceiling), 9), "old", old[0],
                  "log-lcm, groups, loss, order, blocks, margin, cap", best,
                  "dyadic", width(best[0]).bit_length()-1, "next", neighbor and neighbor[0])
        nu = Fraction(".198234") if path == "deep" else Fraction(".195308")
        local = Fraction(".4371606")-nu/2
        occupancy = 1-(1-local)**2-Fraction(".00115922")
        floor = arb(occupancy.numerator)/occupancy.denominator
        print("GRH capped prime occupancy lower", float(floor))
        for name in (".43", ".49", ".499", ".4998"):
            alpha = Fraction(name)
            price_ratio = arb(alpha.numerator)/alpha.denominator
            mean = -(1-2*price_ratio).log()/2+arb(2)**-150
            cutoff = alpha-price
            raw = [budgets(h, alpha, m, True) for m in range(1, 41)]
            best = max(row for row in raw if row is not None)
            assert best[1] < 40
            rate = max(mean, arb(1))/price_ratio
            required = int((arb(".4999999999")/(rate*price.numerator/price.denominator))
                           .lower().floor().unique_fmpz())
            plans = [(710000, 36000000)] if name == ".4998" else [
                (200000, 50000000), (600000, 40000000)]
            for order, level in plans:
                ratio = 2*arb(1).exp()*32768*mean/order
                if ratio >= 1:
                    assert name != ".43" and order == 200000
                    continue
                assert ratio.log()*order < -300*arb(2).log()
                assert 99*order+2*level+1000 < h
                assert 2*((3800000+32767)//32768) == 232
                group_price = 232*3*arb("1.664295")/(arb(".11")*level*arb(2).log())
                group_price += arb(2)**-100
                threshold = arb(cutoff.numerator)/cutoff.denominator
                ceiling = arb(".020000835")/threshold+group_price
                error = (floor-group_price)*threshold-arb(".000000835")
                dimension = 16 if name == ".4998" else 14
                basis_debit = dimension*arb(price.numerator)/price.denominator
                dense = 2*(1-arb(2)**(-dimension))*price_ratio-basis_debit
                joint_price = group_price+basis_debit
                basis_ceiling = arb(".020000835")/dense+joint_price
                basis_error = (floor-joint_price)*dense-arb(".000000835")
                if dimension == 16:
                    correct = max(1-dense, joint_price)+arb(".000000835")
                    assert correct < arb(".000434")
                    print("direct correct nonempty, GRH error", float(correct),
                          float(floor-correct))
                print("joint", name, "order", order, "posterior factor", float(rate),
                      "list needs over", required, "group, ceiling, error",
                      *(round(float(v), 9) for v in (group_price, ceiling, error)),
                      "basis ceiling, error", round(float(basis_ceiling), 9),
                      round(float(basis_error), 9),
                      "budget", best, "width", width(best[0]), "dyadic",
                      width(best[0]).bit_length()-1)


if __name__ == "__main__":
    ctx.prec = 140
    popular_sums()
    cap_checks()
    direction_controls()
    transfer_controls()
    joint_controls()
    basis_controls()
    experiments()

