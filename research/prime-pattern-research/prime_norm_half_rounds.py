"""Compare parity trees with a final rank word on independent fixed-wheel rows."""

from collections import Counter
from functools import cache, reduce
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, exp, floor, gcd, isqrt, prod
from operator import xor

from prime_norm_prefix import K_BITS, L, LOSS, rates
from prime_norm_public_sieve import exp_partial, prime, remainders
from prime_norm_section_shift import log_bounds


U = F(".2811038975")
V = F(".2811039304")
PAIR = F(".0790194197")
WHEEL = F(".03240017066179")
LOW, HIGH = log_bounds(F(2))
EXTRA = rates()[3]
CUTS = tuple((64+j) << (b-6) for b in range(35, 38) for j in range(64))+(2**38,)


def success(rows, q, rule):
    """Probability that the selected row has odd weight under iid parity flags."""
    if rule == "any":
        return 1-(1-q)**rows
    t = 1-2*q
    if rule == "flat":
        return q*(1+(rows-1)*(t**(rows//2)+t**(rows//2-1))/2)
    assert rule == "split"
    return 1-(1-q)*(1-t**rows)/(2*q*rows)


def probability_floor(rows, width, overflow, rule):
    p = width*U/L-width*(width-1)*PAIR/L**2
    v = width*V/L
    assert 0 < p < v < F(".88")/rows
    # Every summand 1-(1-2q)^j in split has log derivative q*A'/A > 1/4.
    assert F("1.76")*(1-F("1.76")/rows)**(rows-1) > F(1, 4)
    assert (1-F(".88")/rows)**(rows-1) > F(1, 4)
    gross = success(rows, p, rule)
    if rule == "flat":
        gross = p*success(rows, v, rule)/v
    return gross-LOSS-rows*width*EXTRA/L-overflow


@cache
def log_lower(cutoff):
    bits = cutoff.bit_length()-1
    estimate = bits*LOW+log_bounds(F(cutoff, 2**bits))[0]
    return F(int(estimate*10**12), 10**12)


def sigma_bound(cutoff):
    x = log_lower(cutoff)
    return F(ceil(10**12/(WHEEL*F("1.781")*(x-1/(2*x)))), 10**12)


def search(rows, cutoff, rule, target=None):
    cap = 2**22//rows
    sigma = float(sigma_bound(cutoff))
    best = None
    for j in range(4, 73):
        delta = j/4000
        width = floor(cap*(1-delta)/sigma)
        h = max(512, min(32768, round(cap*delta/(1-cap/width))))
        if width >= 2*(cap-h):
            continue
        p = width*float(U)/L-width*(width-1)*float(PAIR)/L**2
        x = width*sigma/cap-1
        exponent = h*(x-x*x/2)+(1/cap-1/width)*comb(h, 2)/(1-h/cap)
        overflow = rows*width*float(V)/L*exp(exponent)
        value = success(rows, p, rule)-float(LOSS)-rows*width*float(EXTRA)/L-overflow
        proposal = value, width, h, j
        if target is not None:
            # Width decreases as the safety margin increases.
            if value > target:
                best = proposal
        elif best is None or proposal > best:
            best = proposal
    return best


def certify(rows, cutoff, rule, record):
    cap = 2**22//rows
    _, width, h, j = record
    sigma = sigma_bound(cutoff)
    delta = F(j, 4000)
    assert width == int(cap*(1-delta)/sigma)
    assert h == max(512, min(32768, round(cap*delta/(1-F(cap, width)))))
    assert cap < width < 2*(cap-h) and width < 2**22
    assert rows*width < 2**23 and 4*h*(38+15)+24 < K_BITS-32-200
    assert 3*F(".43")/4 < F(1, 2) and h >= 512
    x = width*sigma/cap-1
    exponent = h*(x-x*x/2)+(F(1, cap)-F(1, width))*comb(h, 2)/(1-F(h, cap))
    assert exponent < 0
    # For a large negative exponent round up to -30 before the Taylor bound.
    exponent = max(F(-30), F(ceil(exponent*10**9), 10**9))
    overflow = rows*width*V/L/exp_partial(-exponent)+F(1, 2**100)
    net = probability_floor(rows, width, overflow, rule)
    assert abs(float(net)-record[0]) < 1e-10
    return net, overflow


def cost(rows, width, cutoff):
    count = ceil(cutoff/log_lower(cutoff)*(1+F(3, 2)/log_lower(cutoff)))
    prices = []
    for microseconds, linear, io in ((1000, F(".001"), 20), (100, F(0), 4)):
        after_proof = (365-75)*86400-10800-rows*io
        after_proof -= 2*(546_863_877*F(".0066899224")+761_534_917*linear)
        public = F(cutoff, 2*10**8)+count*F(1000*microseconds+50, 10**9)
        public += F(rows*width, 1000)
        prices.append(floor(after_proof-public))
    return count, prices


def grid():
    assert F("1.782")*38*HIGH*(1+1/(2*(38*LOW)**2))*F(".03240017180909") < exp_partial(F(".43"), 6)
    assert EXTRA < F("8.4e-9")
    tail = F(".000023512")
    pad = F(1, 2**100)
    ratio = F(".03240017180909")*F("1.782")*44*F(".69315")*(1+1/(2*(44*F(".69314"))**2))
    ceiling = (ratio*V+pad)*(1/(1-tail)+pad)**32+32*(tail+pad)
    assert ceiling < F(".496388")
    print("21-bit ceiling with TF44 on 32 rows", float(ceiling))
    for rows in (4, 8, 16, 32):
        decisions = rows.bit_length()-1
        print("rows, random bytes", rows, (rows*(2*K_BITS-32)+7)//8)
        for rule in ("any", "split"):
            records = {cut: search(rows, cut, rule) for cut in CUTS}
            print("integer floors", rows, rule,
                  *(round(float(certify(rows, 2**d, rule, records[2**d])[0]), 7)
                    for d in range(35, 39)))
            for target in (F(".50"), F(".502")):
                index = next((i for i, cut in enumerate(CUTS) if records[cut][0] > target), None)
                if index is None:
                    continue
                cut = CUTS[index]
                _, width, h, j = records[cut]
                net, overflow = certify(rows, cut, rule, records[cut])
                assert net > target
                if index:
                    prev = CUTS[index-1]
                    assert certify(rows, prev, rule, records[prev])[0] < target
                if index+1 < len(CUTS):
                    following = CUTS[index+1]
                    assert certify(rows, following, rule, records[following])[0] > target
                count, prices = cost(rows, width, cut)
                assert min(prices) > 0 and width <= 2_676_000
                flat = probability_floor(rows, width, overflow, "flat")
                print("first", rows, rule, float(target), cut//2**29, width, h, j,
                      "loss/net/flat", *(round(float(x), 10) for x in (overflow, net, flat)),
                      "prime cap/free seconds", count, prices)
                if target == F(".502"):
                    cheapest = search(rows, cut, rule, float(target))
                    cheapest_net, _ = certify(rows, cut, rule, cheapest)
                    assert cheapest_net > target
                    print("minimum raw cost at same cutoff", cheapest[1:], float(cheapest_net),
                          cost(rows, cheapest[1], cut)[1])
                    releases = decisions+1
                    scans = rows-1+22-decisions
                    print("rank bytes/batches", ceil(width*(22-decisions)/8), ceil(count/2**19),
                          "days per stage", [round(t/(86400*releases), 3) for t in prices],
                          "days per scalar", [round(t/(86400*scans), 3) for t in prices],
                          "quarter stress remaining", [floor(t*(4-releases)/4) for t in prices])


def pick(mask, rows, rule):
    if rule == "flat":
        return reduce(xor, (i for i in range(rows) if mask >> i & 1), 0)
    start = 0
    size = rows
    while size > 1:
        size //= 2
        left = (mask >> start) & ((1 << size)-1)
        if not (left if rule == "any" else left.bit_count() % 2):
            start += size
    return start


def root_check():
    pairs = [(1 << i)+(1 << j) for i, j in combinations(range(4), 2)]
    best = Counter(m.bit_count() for m in range(16) if m >> pick(m, 4, "split") & 1)
    checked = 0
    for root, even, odd in product(range(16), pairs, pairs):
        achieved = Counter()
        for mask in range(16):
            choices = odd if (mask & root).bit_count() % 2 else even
            if mask & choices:
                achieved[mask.bit_count()] += 1
        assert all(sum(best[j]-achieved[j] for j in range(k+1)) >= 0 for k in range(5))
        checked += 1
    print("first parity, arbitrary last row question", checked, dict(best))


def decisions():
    stats = Counter()
    for rows in (4, 8, 16):
        for rule in ("any", "split", "flat"):
            wins = Counter()
            for mask in range(1 << rows):
                chosen = pick(mask, rows, rule)
                if mask >> chosen & 1:
                    wins[mask.bit_count()] += 1
                stats["binary"] += 1
            for q in (F(1, 13), F(1, 5), F(1, 2)):
                exact = sum(n*q**k*(1-q)**(rows-k) for k, n in wins.items())
                assert exact == success(rows, q, rule)
    for rows in (4, 8):
        patterns = Counter()
        for counts in product(range(4), repeat=rows):
            mask = sum((z % 2) << i for i, z in enumerate(counts))
            result = counts[pick(mask, rows, "split")]
            patterns[(tuple(counts.count(i) for i in range(4)), result)] += 1
            stats["count words"] += 1
            stats["wrong odd credit"] += result == 3
        for law in ((7, 2, 1, 0), (16, 2, 1, 1), (31, 5, 1, 1)):
            total = sum(law)
            q = F(law[1]+law[3], total)
            exact = sum(n*prod(x**a for x, a in zip(law, shape))
                        for (shape, z), n in patterns.items() if z == 1)
            assert F(exact, total**rows) == F(law[1], total)*success(rows, q, "split")/q
    assert all(4*(z == 1)-3*(z % 2) >= z*(2-z) for z in range(100))
    print("decisions", dict(stats))
    root_check()


def survivors(anchor, step, width, stats):
    primes = (7, 11, 13, 17)
    live = set(range(width))
    for p, a, s in zip(primes, remainders(anchor, primes), remainders(step, primes), strict=True):
        if s:
            root = -a*pow(s, -1, p) % p
            live.difference_update(range(root, width, p))
            stats["repeated strikes"] += root+p < width
        elif a == 0:
            live.clear()
            stats["all hit"] += 1
        else:
            stats["none hit"] += 1
    assert live == {i for i in range(width) if gcd(anchor+i*step, prod(primes)) == 1}
    return sorted(live)


def address():
    max_n = 127+480*(15+15*24)
    high = (max_n-7)//24
    triangular = sum(1 << (t*(t+1)//2) for t in range(isqrt(2*high)+1))
    euler = 0
    for j in range(-isqrt(high), isqrt(high)+1):
        euler ^= triangular << (2*j*(3*j-1))
    norms = Counter()
    for x in range(1, isqrt(max_n//4)+1):
        for y in range(1, isqrt((max_n-4*x*x)//3)+1):
            norms[4*x*x+3*y*y] += 1
    stats = Counter()
    for a, delta in product(range(16), range(9, 25)):
        anchor, step = 127+480*a, 480*delta
        live = survivors(anchor, step, 16, stats)
        hits = []
        for i in range(16):
            label = anchor+i*step
            bit = (euler >> ((label-7)//24)) & 1
            assert bit == norms[label] % 2
            assert not prime(label) or (bit and i in live)
            if bit:
                hits.append(i)
        end = (anchor+15*step-7)//24
        coarse = reduce(xor, (euler << (i*step//24) for i in range(16)), 0)
        assert (coarse >> end) & 1 == len(hits) % 2
        answer = 0
        for j in range(4):
            series = reduce(xor, (euler << ((15-i)*step//24)
                                  for rank, i in enumerate(live) if rank >> j & 1), 0)
            answer |= ((series >> end) & 1) << j
        expected = reduce(xor, (rank for rank, i in enumerate(live) if i in hits), 0)
        assert answer == expected
        if len(live) > 8:
            stats["shortened aliases"] += len(live)-8
        for rank, i in enumerate(live):
            stats["rank zero"] += rank == 0
            stats["shifted singleton"] += rank != i
            assert live[rank] == i
        stats["wrong raw mask"] += expected != reduce(xor, (i for i in live if i in hits), 0)
        stats["ordinary extras"] += sum(not prime(anchor+i*step) for i in hits)
        stats["rows"] += 1
    assert all(stats[k] for k in ("all hit", "repeated strikes", "wrong raw mask",
                                  "rank zero", "shortened aliases"))
    print("addresses", dict(stats))


if __name__ == "__main__":
    grid()
    decisions()
    address()
