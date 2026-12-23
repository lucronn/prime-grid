"""Checks for the common TF25 divisor sum and the cost of truncation."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, gcd, lcm, prod

from flint import arb, ctx, fmpz

from prime_norm_window_jacobi import (
    E, HIGH, LIMIT, LN_LOW, LOSS, WHEEL_LOW, WHEEL_HIGH, address, gross, window,
)


TOTAL = 7_234_702
FIRST = 3_483_207
WHEEL = 2**25
KAPPA = 117_522_239
ANCHOR = E+395-117_698_471
TAIL = 2**20
ERROR = Q(1, 2**50)


def power_charge():
    # Each length-six interval contains two possible cofactors.
    bound = Q(2, WHEEL**2)+Q(1, 3*WHEEL)
    extra = bound/(WHEEL_LOW*(E-289)*LN_LOW)+Q(1, 2**127)
    for total in (TOTAL-1, TOTAL, 2*LIMIT):
        first = LIMIT if total == 2*LIMIT else FIRST
        exact = gross(first, total-first)-LOSS
        assert (exact-total*extra > Q(1, 2)) == (total >= TOTAL)
        print("slots, ordinary debit and floor", total, float(total*extra), float(exact-total*extra))
    assert 25*2**24 > E
    assert 2*LIMIT*(Q(1, 3*WHEEL**3)+Q(1, 2**(E//4+424))) < Q(1, 2**53)


def traffic():
    a, b = 1024, 105_000_000
    panel = 2*LIMIT
    bandwidth = 320*10**9*8*365*86400
    assert ANCHOR == 214_494_764
    assert 82_025+Q(48_574_163, 20) < 2_510_734
    assert ANCHOR-2_510_734-2*b-2*b.bit_length() > 1_983_900
    assert KAPPA-105-b-b.bit_length() > 12_522_000
    assert 46-a < -970 and b+46+210-2*KAPPA < -970
    with ctx.workprec(120):
        assert (1/(3*arb(".0324"))).log() < arb("2.34")
    assert Q("2.34")**25/factorial(25) < Q(1, 2**53)
    lower = WHEEL_LOW/2-Q(1, 2**44)-Q(1, WHEEL)
    upper = WHEEL_HIGH/2+Q(1, 2**44)
    assert lower*LN_LOW > Q(".011228")
    assert upper*Q(".693148") < Q(".01123")
    for weighted in (True, False):
        c = 720*(b if weighted else 1)
        if weighted:
            minimum = Q(".005614")*(b*b-a*a)-a
            leading = Q(".005616")*b*b
            integral = Q(8, 15)*leading**2+Q(4, 3)*leading*c+c*c
            target = bandwidth
        else:
            minimum = Q(".011228")*(b-a)-1
            leading = Q(".01123")*b
            integral = leading**2/3+leading*c+c*c
            target = 2*10**12
        second = 720*(leading+c)**2+Q(".02246")*b*integral
        for n in (FIRST, LIMIT, TOTAL, panel):
            gap = n*minimum-target
            assert gap > 0
            probability = gap**2/(gap**2+n*second+1)-Q(1, 2**970)
            assert probability > Q(".5189" if weighted else ".5375")
            print("bits" if weighted else "rows", n, float(n*minimum),
                  float(n*minimum/target), float(probability))


def sieve_depth(g, z, bits):
    mass = g*(z-25+Q(".09"))+30
    assert mass < 68_000_000
    assert 25+Q(48_574_164, WHEEL) < 30
    with ctx.workprec(120):
        t = 1/(2*(25*arb(2).log())**2)
        assert -(1-t).log() < arb(".501")/(25*arb(2).log())**2
        assert Q("1.002")/(25*LN_LOW**2) < Q(".09")
        assert (arb(".51")*67*68_000_000/2**28).exp() < 2**13
    # The 32nd moment after expansion into single prime hit indicators.
    assert Q(2**14*factorial(32), 64**32) < Q(1, 2**59)
    assert 32*(2*67+8)+256 < bits-128
    assert 8*(Q(1, 2**76)+Q(1, 2**59)+Q(1, 2**200)) < ERROR
    assert 210*WHEEL_LOW/48 > Q(1, 8)
    cut = (mass.numerator+mass.denominator-1)//mass.denominator+TAIL
    return (bits-3*cut)//2-256


def full_table():
    for n, z in ((TOTAL, 34), (2*LIMIT, 33), (LIMIT, 41), (TOTAL, 67), (2*LIMIT, 67)):
        if z == 67:
            assert 3*n*(z-25) > ANCHOR
            continue
        exponent = sieve_depth(n, z, ANCHOR)
        assert exponent > 0
        upper = Q("1.782")*z*(1+1/(2*(z*LN_LOW)**2))
        cap = upper*(1+ERROR)/exponent+ERROR
        assert 7*cap < Q(".00015")
        print("free table, slots, z, remaining exponent, per choice, seven",
              n, z, exponent, float(cap), float(7*cap))


def collision_rate():
    with ctx.workprec(128):
        s, t = 50*arb(2).log(), 67*arb(2).log()
        harmonic = (t/s).log()/2-(1/s-1/t+3/(2*s**2)+1/(2*t**2))/80
        assert harmonic > arb(".14622")
        overlap = arb(880_000)*(E+25)/(50*2**50)
        assert harmonic-overlap > arb(".14")
        print("isolated class mass, maximum loss", float(harmonic), float(overlap))


def occupancy_bound(slides, stride, bias):
    probability = Q(1, 2*stride)+bias
    best = slides
    for threshold in range(2, 42):
        for r in range((threshold+3)//2, threshold+2):
            excess = comb(slides, r)*probability**(r-1)/comb(threshold+1, r)
            best = min(best, threshold+excess)
    return best/slides


def recovery():
    # All c and a together form a wheel-restricted ordinary progression.
    prime_upper = 2/(WHEEL_LOW*ANCHOR*LN_LOW)
    assert prime_upper < Q("4.16e-7")
    for stride in (128, 256, 512):
        for n, first in ((TOTAL, FIRST), (2*LIMIT, LIMIT)):
            unconditional = conditional = Q(0)
            fractions = []
            for size, strips in ((first, 2), (n-first, 3)):
                slides = 1+880_000//(strips*stride)
                spread = stride*(slides-1)
                endpoints = strips*spread
                assert spread < min(first, n-first)
                assert n+spread < WHEEL
                assert 1+endpoints*(n+spread+1) < 2**52
                assert sieve_depth(endpoints, 67, KAPPA-1) > 0
                with ctx.workprec(128):
                    assert (-arb(".28")*(stride-1)).exp() < arb("1e-15")
                fraction = occupancy_bound(slides, stride, Q(1, 10**15))
                fractions.append((slides, float(fraction)))
                effective = (size+spread)*(fraction*(1+ERROR)+ERROR)
                unconditional += effective*prime_upper
                conditional += effective*HIGH
            assert unconditional < Q(".032")
            if stride == 512:
                assert unconditional < (Q(".023469") if n == TOTAL else Q(".026785"))
            print("stride, slots, slides and fractions, BT, GRH", stride, n,
                  fractions, float(unconditional), float(conditional+Q(1, 2**40)))


def uniform_cutoff():
    # Choose an isolated band included at each cutoff, up to 2^67.
    with ctx.workprec(128):
        for start, stop in ((39, 41), (42, 64)):
            s, t = start*arb(2).log(), stop*arb(2).log()
            lower = (t/s).log()/2-(1/s-1/t+3/(2*s**2)+1/(2*t**2))/80
            assert lower > arb(".024")
            print("fixed band, harmonic lower", start, stop, float(lower))
    stride, slides = 512, 160
    spread = stride*(slides-1)
    maximum = 3*spread
    assert sieve_depth(maximum, 67, KAPPA-1) > 0
    assert 2*LIMIT+spread < 2**24
    assert 2*23+1 <= 105
    assert Q(2, 39)*Q("1.09") < Q(".056")
    # Count every root involved in a coincidence, allowing ordered pairs.
    loss = maximum*(maximum-1)*(Q(".056") / 2**39 + Q(1, 2**200))
    bad = loss/(Q(".01")*(stride-1))
    with ctx.workprec(128):
        assert (-arb(".028")*(stride-1)).exp() < arb("1e-6")
    portion = occupancy_bound(slides, stride, Q(1, 10**6))
    effective = (2*LIMIT+2*spread)*((portion+bad)*(1+ERROR)+ERROR)
    cap = 2*effective/(WHEEL_LOW*ANCHOR*LN_LOW)
    assert cap < Q(".062808")
    print("all cutoffs above 41, bad cells, fraction, BT, GRH",
          float(bad), float(portion), float(cap), float(effective*HIGH+Q(1, 2**40)))


def sign_bit(value):
    return int(value % 12 in (5, 7))


def divisor_rows(n):
    factors = fmpz(n).factor()
    primes = [int(p) for p, e in factors]
    return [prod(subset) for r in range(len(primes)+1) for subset in combinations(primes, r)
            if not sign_bit(prod(subset))]


def arithmetic_checks():
    stats = Counter()
    labels = set(range(7, 60_001, 60))
    labels.update([7**5, 7**3, 43**3, 7*61**2, 7*11**4, 7*11**8, 7*13**4, 7*11**2*13**2])
    for n in sorted(labels):
        assert sign_bit(n)
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        rows = divisor_rows(n)
        power = int(len(factors) == 1)
        assert len(rows) % 2 == power
        if n < 100_000 and n % 60 == 7:
            assert sum(gcd(x, n) == 1 for x in window(n)) % 2 == power
            stats["window"] += 1
        for k in (2, 4, 8, 16, 32):
            terms = prod(comb(e+k-1, k-1) for p, e in factors)
            assert terms % k == 0
            # Remove a perfect kth power, then require a single prime in the residual.
            count = 0
            for removed in product(*(range(e//k+1) for p, e in factors)):
                left = [p for (p, e), h in zip(factors, removed) if e > k*h]
                if len(left) == 1:
                    count += sign_bit(left[0])
            assert count % 2 == terms//k % 2
            if count % 2 != power:
                assert max(e for p, e in factors) >= k
                stats[k] += 1
            stats["orders"] += 1
        for bound in (1, 13, 64, 1024):
            row_sum = sum(s <= bound for s in rows)
            explicit = sum((13*(n//s)//30-2*(n//s)//5) for s in rows if s <= bound)
            assert row_sum % 2 == explicit % 2
            stats["wrong cutoff"] += row_sum % 2 != power
        stats["labels"] += 1
    assert stats[2] and stats[4] and stats[8] and stats["wrong cutoff"]
    print("arithmetic", dict(stats))


def shared_checks():
    stats = Counter()
    for n in (8, 16, 32):
        for seed in range(6):
            polynomial = (seed, 2*seed+1, 6, -2*seed, 2*seed+8, 4)
            xs = [address(polynomial, i, n) for i in range(n)]
            labels = [127+480*x for x in xs]
            rows = [divisor_rows(value) for value in labels]
            for cutoff in (1, 13, 61, 131, max(labels)):
                bits = [sum(s <= cutoff for s in row) % 2 for row in rows]
                parity = tag = 0
                combined = Counter()
                for j, row in enumerate(rows):
                    if bits[j]:
                        parity ^= 1
                        tag ^= j
                    for s in row:
                        if s <= cutoff:
                            combined[s] ^= (j << 1) | 1
                result = 0
                for mask in combined.values():
                    result ^= mask
                assert (tag << 1) | parity == result
                stats["shared"] += 1
                if cutoff == max(labels):
                    assert bits == [int(fmpz(value).is_prime()) for value in labels]
            for i, j in combinations(range(n), 2):
                common = set(rows[i]) & set(rows[j])
                assert all((xs[i]-xs[j]) % s == 0 and s < n for s in common)
                stats["nontrivial repeats"] += len(common)-1
                stats["pairs"] += 1
    for bound in (16, 32, 60, 90):
        pool = [s for s in range(2, bound+1) if gcd(s, 30) == 1 and not sign_bit(s)]
        for weights in ({s: 1 for s in pool}, {s: s.bit_length() for s in pool}):
            direct = sum(Q(weights[s]*weights[t], lcm(s, t)) for s in pool for t in pool)
            split = sum(int(fmpz(g).euler_phi())*
                        sum(Q(weights[s], s) for s in pool if s % g == 0)**2
                        for g in range(1, bound+1))
            assert direct == split
            stats["gcd"] += 1
    assert stats["nontrivial repeats"]
    print("shared", dict(stats))


def crt_checks():
    stats = Counter()
    for primes in ((5, 7), (5, 7, 11), (7, 11, 13)):
        period = prod(primes)
        for offsets in ((0, 1, 2), (0, 5, 7), (1, 8, 12), (0, 5, 10, 15)):
            options = {}
            for p in primes:
                buckets = Counter(tuple(i for i, v in enumerate(offsets) if (a+v) % p == 0)
                                  for a in range(p))
                options[p] = buckets
                stats["shared roots"] += any(len(key) > 1 for key in buckets)
                stats["wrong independent"] += buckets[()]*p**(len(offsets)-1) != (p-1)**len(offsets)
            counts = Counter()
            for a in range(period):
                tape = tuple(tuple(i for i, v in enumerate(offsets) if (a+v) % p == 0)
                             for p in primes)
                counts[tape] += 1
            for tape in product(*options.values()):
                mass = prod(options[p][hit] for p, hit in zip(primes, tape))
                assert counts[tape] == mass
                stats["leaves"] += 1
            # Exact sieve sums and interval counts on hit-free sets.
            for extra in ((), (17,), (17, 19)):
                forbidden = {p: {-offset % p for offset in offsets} for p in primes}
                forbidden.update({p: {2} for p in extra})
                for q in (1, 6, 13, 40, 120):
                    entries = list(forbidden)
                    denominator = sum(prod(Q(len(forbidden[p]), p-len(forbidden[p])) for p in subset)
                                      for k in range(len(entries)+1)
                                      for subset in combinations(entries, k) if prod(subset) <= q)
                    for start, length in ((0, 50), (54, 101), (92, 600)):
                        survivors = sum(all(i % p not in roots for p, roots in forbidden.items())
                                        for i in range(start, start+length))
                        assert survivors*denominator <= length+q*q
                        stats["sieve"] += 1
    assert stats["wrong independent"] and stats["shared roots"]
    print("CRT", dict(stats))


def low_masks(first, second, stride, group, step):
    start = step*stride
    offset, length = (0, first) if group == 0 else (first, second)
    masks = {}
    for i in range(start, start+first):
        masks[i] = stride
    for local in range(length):
        i = start+offset+local
        masks[i] = masks.get(i, 0) ^ (local % stride)
    return masks


def transition_checks():
    stats = Counter()
    for stride in (2, 4, 8):
        slides = 4
        spread = (slides-1)*stride
        for first, second in product((spread, spread+1, spread+stride+1), repeat=2):
            n = first+second
            for group in (0, 1):
                states = [low_masks(first, second, stride, group, step) for step in range(slides)]
                differences = []
                for old, new in zip(states, states[1:]):
                    vectors = {i: old.get(i, 0) ^ new.get(i, 0) for i in set(old) | set(new)}
                    vectors = {i: v for i, v in vectors.items() if v}
                    assert not any(set(used) & set(vectors) for used in differences)
                    for mask in range(1, 2*stride):
                        support = sum((mask & v).bit_count() % 2 for v in vectors.values())
                        assert support >= stride
                        stats["masks"] += 1
                    differences.append(vectors)
                for start, stop in combinations(range(slides), 2):
                    changes = [states[start].get(i, 0) ^ states[stop].get(i, 0)
                               for i in range(n+spread)]
                    for mask in range(1, 2*stride):
                        support = sum((word & mask).bit_count() % 2 for word in changes)
                        assert support >= (stop-start)*stride
                        stats["intervals"] += 1
                offset, size = (0, first) if group == 0 else (first, second)
                flags = [(j*j+5*j+3) % 7 < 3 for j in range(n+spread)]
                for i in range(offset, offset+size+spread):
                    initial = flags[i]
                    for focal in (True, False):
                        flags[i] = focal
                        words = []
                        for state in states:
                            value = 0
                            for j, word in state.items():
                                if flags[j]:
                                    value ^= word
                            words.append(value)
                        relative = [word ^ words[0] for word in words]
                        target = (stride if group == 0 else 0) | ((i-offset) % stride)
                        credit = sum(word == target and 0 <= i-offset-t*stride < size
                                     for t, word in enumerate(words))
                        assert credit <= max(Counter(relative).values())
                        stats["wrong uniform start"] += credit*2*stride > slides
                        stats["boundary"] += 1
                    flags[i] = initial
    assert stats["wrong uniform start"]
    print("slides", dict(stats))


def translated_draw():
    stats = Counter()
    for size, step in ((8, 2), (16, 2), (16, 4)):
        for high in ((0, 0, 0, 0), (2, 4, 2, 6), (4, 6, 4, 2)):
            seen = set()
            for a in range(size):
                for b in range(1, size, 2):
                    coeff = (a, b, *high)
                    moved = tuple(sum(comb(j, i)*step**(j-i)*coeff[j] for j in range(i, 6)) % size
                                  for i in range(6))
                    assert moved[1] % 2 == 1 and all(v % 2 == 0 for v in moved[2:])
                    assert all(address(coeff, i+step, size) == address(moved, i, size)
                               for i in range(size))
                    seen.add(moved)
                    stats["translations"] += 1
            assert len(seen) == size**2//2
    for size in (16, 32, 64):
        for i in (0, 3, 8):
            for anchor in (0, size//2, size-1):
                pairs = Counter()
                for b in range(1, size, 2):
                    for d in range(0, size, 2):
                        coeff = (0, b, d, 2, 6, 4)
                        a = (anchor-address(coeff, i, size)) % size
                        fixed = (a, *coeff[1:])
                        assert address(fixed, i, size) == anchor
                        pairs[tuple(address(fixed, j, size) for j in (i+1, i+2))] += 1
                low = Counter()
                for (x, y), count in pairs.items():
                    low[x % 4, y % 4] += count
                assert all(v*(size//4)**2 == low[x % 4, y % 4] for (x, y), v in pairs.items())
                stats["conditioned"] += 1
    for m, boxes in ((4, 4), (5, 4), (4, 8)):
        moments = Counter()
        for walk in product(range(boxes), repeat=m):
            counts = Counter(walk)
            peak = max(counts.values())
            for r in range(1, m+1):
                value = sum(comb(v, r) for v in counts.values())
                moments[r] += value
                for k in range(1, m):
                    if (k+3)//2 <= r <= k+1:
                        assert (peak-k)*comb(k+1, r) <= value
            stats["walks"] += 1
        for r in range(1, m+1):
            assert moments[r] == comb(m, r)*boxes**(m-r+1)
    print("translated and anchored", dict(stats))


def miniature_decoder():
    stats = Counter()
    size = 128
    labels = [127+480*x for x in range(size)]
    rows = [divisor_rows(n) for n in labels]
    truth = [int(fmpz(n).is_prime()) for n in labels]
    for seed in range(10):
        polynomial = (seed, 2*seed+1, 6, 8, 4*seed, 10)
        xs = [address(polynomial, i, size) for i in range(size)]
        for bound in (1, 13, 49, 113, 4096, max(labels)):
            bits = [sum(s <= bound for s in rows[x]) % 2 for x in xs]
            for first, second in ((17, 19), (20, 23), (32, 32)):
                for start in range(0, 20, 4):
                    parity = sum(bits[start:start+first]) % 2
                    offset, length = (0, first) if parity else (first, second)
                    tag = 0
                    for j in range(length):
                        if bits[start+offset+j]:
                            tag ^= j
                    masks = low_masks(first, second, 4, 1-parity, start//4)
                    word = 0
                    for i, mask in masks.items():
                        if bits[i]:
                            word ^= mask
                    assert word == 4*parity+tag % 4
                    correct = tag < length and truth[xs[start+offset+tag]]
                    altered = any(bits[i] != truth[xs[i]]
                                  for i in range(start, start+first+second))
                    stats["lucky"] += correct and altered
                    stats["wrong"] += not correct
                    stats["panels"] += 1
    assert stats["wrong"] and stats["lucky"]
    print("miniatures", dict(stats))


def cut_checks():
    # Nested dyadic cuts on a fully masked list of factorizations.
    a, b = 1024, 105_000_000
    assert 2+46+3*(1+b).bit_length()-a < -890
    assert E-33-2*b > b
    assert 46+(1+b).bit_length()+b+105-KAPPA < -12_521_900
    stats = Counter()
    for size in (16, 32, 64):
        for seed in range(8):
            polynomial = (seed, 2*seed+1, 4, -2*seed, 8, 2*seed+4)
            labels = [480*(10**5+address(polynomial, i, size))+127 for i in range(size//2)]
            edges = [(s, n//s) for n in labels for s in divisor_rows(n) if 5 < s < 4096]
            if len(edges) < 2:
                continue
            for cut in range(1, 16):
                lows = {s % 2**cut for s, t in edges}
                highs = {t >> cut for s, t in edges}
                private = len(lows) == len(highs) == len(edges)
                stats["shared prefix"] += len(lows) < len(edges)
                stats["shared suffix"] += len(highs) < len(edges)
                if private:
                    rows = [(s % 2**cut, t % 2**cut) for s, t in edges]
                    cols = [(s >> cut, t >> cut) for s, t in edges]
                    matrix = {(row, col) for row, col in zip(rows, cols)}
                    assert all(((row, col) in matrix) == (i == j)
                               for i, row in enumerate(rows) for j, col in enumerate(cols))
                    stats["identity minors"] += 1
    assert min(stats[key] for key in ("shared prefix", "shared suffix", "identity minors")) > 0
    print("interleaved cuts", dict(stats))


if __name__ == "__main__":
    arithmetic_checks()
    shared_checks()
    crt_checks()
    transition_checks()
    translated_draw()
    miniature_decoder()
    cut_checks()
    power_charge()
    traffic()
    full_table()
    collision_rate()
    recovery()
    uniform_cutoff()

