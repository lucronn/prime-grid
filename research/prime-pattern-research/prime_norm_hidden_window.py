"""Sieve moment ceilings for incomplete anchor words and true parity controls."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, gcd, lcm, prod

from flint import fmpz

from prime_norm_half_jump import positive
from prime_norm_half_rounds import HIGH, L, LOW, PAIR, U, V, WHEEL
from prime_norm_prefix import H


N = 2**22-1
P = 2**25
U_RATE = U/L
V_RATE = V/L
PAIR_RATE = PAIR/L**2
FALSE_MARK = F("8.4e-9")/L


def scalar_panel():
    width = 4096
    copies = 32
    length = width*copies
    last = length+3*128
    counts = positive(127+96*last)
    primes = bytearray(bool(fmpz(127+96*i).is_prime()) for i in range(last))
    marks = bytearray(counts[127+96*i] % 2 for i in range(last))
    assert all(not p or m for p, m in zip(primes, marks))
    stats = Counter()
    for stride, low in product((127, 128), range(width)):
        hits = [0, 0]
        prime_xor = norm_xor = 0
        for i in range(low, length, width):
            j = i+3*stride
            bits = primes[i] ^ primes[j]
            actual = marks[i] ^ marks[j]
            hits[0] += primes[i]
            hits[1] += primes[j]
            prime_xor += bits
            norm_xor += actual
            stats["factorial"] += 2*primes[i]*primes[j]
            stats["coupling"] += bits != actual
        stats["norm errors"] += min(norm_xor, copies-norm_xor)
        stats["prime errors"] += min(prime_xor, copies-prime_xor)
        stats["varied"] += 0 < norm_xor < copies
        stats["prime count"] += sum(hits)
        stats["conditional squares"] += sum(hits)**2
        stats["diagonal"] += hits[0]**2+hits[1]**2
        stats["off diagonal"] += 2*hits[0]*hits[1]
    assert stats["norm errors"] == 92367 and stats["prime errors"] == 84631
    assert stats["coupling"] == 14522 and stats["varied"] == 8192
    assert stats["diagonal"] == 705313 and stats["off diagonal"] == 643524
    assert stats["conditional squares"] == stats["diagonal"]+stats["off diagonal"]
    mean = F(stats["prime count"], 2*length)
    variance = F(stats["conditional squares"], 2*length*copies)-mean**2
    lower = mean-F(stats["factorial"], 2*length)-variance/(1-2*mean)
    assert lower <= F(stats["prime errors"], 2*length)
    assert lower-F(stats["coupling"], 2*length) <= F(stats["norm errors"], 2*length)
    print("scalar panel", dict(stats), "variance", float(variance), "prime floor", float(lower))


def envelope(moment, order, guesses, copies):
    """Invert the piecewise linear convex interpolation of the integer binomial."""
    lo, hi = order-1, copies+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if guesses*comb(mid, order) <= moment:
            lo = mid
        else:
            hi = mid
    if lo == copies:
        return F(guesses), lo
    excess = (moment-guesses*comb(lo, order))/comb(lo, order-1)
    return (guesses*lo+excess)/copies, lo


def small_lists():
    stats = Counter()
    for bits, hidden in ((6, 2), (7, 3)):
        size = 2**bits
        copies = 2**hidden
        flags = [[bool(fmpz(127+96*(a+step)).is_prime()) for a in range(size+size)]
                 for step in (0, 13, 31, 51)]
        for offset in range(bits-hidden+1):
            unit = 2**offset
            visible = [a for a in range(size) if (a//unit) % copies == 0]
            totals = [[sum(row[a+unit*x] for x in range(copies))
                       for row in flags] for a in visible]
            for s in range(2, copies+1):
                observed = sum(comb(y, s) for scores in totals for y in scores)
                grouped = extended = 0
                for differences in combinations(range(1, copies), s-1):
                    for row in flags:
                        for a in range(size):
                            if row[a] and all(row[a+unit*d] for d in differences):
                                extended += 1
                                grouped += (a//unit) % copies+differences[-1] < copies
                assert observed == grouped <= extended
                assert copies*comb(copies-1, s-1) == s*comb(copies, s)
                stats["grouped"] += 1
                stats["ignored range loss"] += s*grouped > extended
                moment = F(observed, len(visible))
                for guesses in range(1, len(flags)+1):
                    actual = F(sum(sum(sorted(scores, reverse=True)[:guesses]) for scores in totals),
                               len(visible)*copies)
                    bound, pivot = envelope(moment, s, guesses, copies)
                    assert actual <= bound
                    for y in range(copies+1):
                        assert ((y-pivot)*comb(pivot, s-1) <= comb(y, s)-comb(pivot, s))
                        stats["tangents"] += 1
                    stats["menus"] += 1
                joint = F(observed, len(visible)*len(flags)*comb(copies, s))
                rate = F(sum(map(sum, totals)), len(visible)*len(flags)*copies)
                stats["independence errors"] += joint != rate**s
    assert stats["ignored range loss"] and stats["independence errors"]
    print("menus", dict(stats))


def small_sieve():
    stats = Counter()
    for p in (11, 13, 17, 19, 23, 29, 31):
        for power, s in product(range(6), range(2, 9)):
            step = 2**power
            roots = {(-step*j) % p for j in range(s)}
            assert len(roots) == s
            assert (F(p, p-1)**s-1) <= F(s, p-s)
            scores = [F(s-p, s) if x in roots else F(1) for x in range(p)]
            assert sum(scores) == 0 and sum(x*x for x in scores) == F(p*(p-s), s)
            stats["local"] += 1
            for shifts in ((0, 0), (0, p)):
                assert len({(step*j) % p for j in shifts}) == 1
                stats["gap errors"] += 1
    print("sieve", dict(stats))


def selberg_panels():
    stats = Counter()
    primes = (5, 7, 11, 13)
    level = 77
    factors = {prod(group): group for count in range(5)
               for group in combinations(primes, count) if prod(group) <= level}
    for s in (2, 3, 4):
        h = {d: prod((F(s, p-s) for p in group), start=F(1)) for d, group in factors.items()}
        total = sum(h.values())
        weights = {}
        for d, group in factors.items():
            partial = sum(h[j] for j in h if gcd(j, d) == 1 and j*d <= level)
            weights[d] = (-1)**len(group)*prod(F(p, p-s) for p in group)*partial/total
            assert abs(weights[d]) <= 1
        assert weights[1] == 1
        for d in factors:
            transformed = sum(weights[j]*F(s**len(factors[j]), j) for j in weights if j % d == 0)
            assert transformed == (-1)**len(factors[d])*h[d]/total
            stats["dual coefficients"] += 1
        lcm_weights = Counter()
        for d, j in product(weights, repeat=2):
            lcm_weights[lcm(d, j)] += weights[d]*weights[j]
        degrees = {q: sum(q % p == 0 for p in primes) for q in lcm_weights}
        assert sum(w*F(s**degrees[q], q) for q, w in lcm_weights.items()) == 1/total
        for offset in range(7):
            step = 2**offset
            block = 4*step
            subset = [a for a in range(256) if a % block < step]
            exact = square = 0
            struck = Counter()
            for a in subset:
                polynomial = prod(37+a+step*j for j in range(s))
                exact += all(polynomial % p != 0 for p in primes)
                square += sum(w for d, w in weights.items() if polynomial % d == 0)**2
                struck.update(q for q in lcm_weights if polynomial % q == 0)
            assert square == sum(value*struck[q] for q, value in lcm_weights.items())
            error = 0
            for q in lcm_weights:
                counts = Counter(a % q for a in subset)
                center = F(len(subset), q)
                discrepancy = max(abs(count-center) for count in counts.values())
                if len(counts) < q:
                    discrepancy = max(discrepancy, center)
                error += (3*s)**degrees[q]*discrepancy
                assert abs(struck[q]-center*s**degrees[q]) <= s**degrees[q]*discrepancy
                assert abs(lcm_weights[q]) <= 3**degrees[q]
                stats["remainder bounds"] += 1
            assert exact <= square <= len(subset)/total+error
            stats["squares"] += 1
    for block in (4, 8, 16, 32, 64):
        length = 256
        for d in range(1, 80, 2):
            counts = Counter(a % d for a in range(length) if a % block < block//4)
            discrepancy = max(abs(F(counts[j])-F(length, 4*d)) for j in range(d))
            geometric = F(1, 4)
            for freq in range(1, block//2+1):
                residue = freq*d % block
                geometric += F(block, 2*freq*min(residue, block-residue))
            assert discrepancy <= geometric and discrepancy <= length//block
            stats["Fourier bounds"] += 1
        assert (block//2)*2 % block == 0
        stats["even poles"] += 1
    print("Selberg", dict(stats))


def sharp_caps(hidden):
    bits = H//2+400
    low_log = sum(F(2, (2*i+1)*3**(2*i+1)) for i in range(10))
    assert F(".69314718") < low_log and bits*F(".694")+1 < 2**27
    assert F("30.865")*WHEEL > 1
    caps = {}
    for s in range(2, 33):
        level = (bits-27*(9*s*s+3*s)-6000)//2
        split = 243*s*s+3000
        assert 2*level+split+27*(3*s-1) <= bits-3000
        assert 27*9*s*s+62-split <= -2*1469
        unit = F("30.865")/(level*F(".69314718"))
        assert unit > F(1, 2**21) and -1469+hidden < -21*s-700
        assert unit < F(31, 83048000)/F(".69314")
        caps[s] = 2*N*comb(2**hidden, s)*factorial(s)*unit**s*(1+F(1, 2**700))
    return caps


def allocation_check():
    stats = Counter()
    for a, b, d in product(range(13), range(13), range(10)):
        residual = max(0, 10-d-a)*max(0, 10-d-b)
        for left in range(d+1):
            first = max(0, 10-left-a)
            second = max(0, 10-(d-left)-b)
            assert first*second*(10-d) >= 10*residual
            stats["allocations"] += 1
            stats["unclipped errors"] += first*second*(10-d) < 10*(10-d-a)*(10-d-b)
    assert stats["unclipped errors"]
    print("allocation", dict(stats))


def row_bound(caps, guesses, s, pivot):
    slope = comb(pivot, s-1)
    d = guesses*F(pivot*s-pivot+s-1, s*P)
    alpha = caps[s]/(2*P*slope)
    assert d+alpha < 1
    return d+2*alpha-alpha**2/(1-d)


def moment_caps(group_factor, q_bits=83048000, density=F(1, 31)):
    unit = 1/(density*q_bits*F(".69314"))
    inflation = 1+F(1, 2**700)
    caps = {}
    for s in range(2, 33):
        eta = inflation*factorial(s)*unit**s
        caps[s] = 2*N*comb(P, s)*eta*(s if group_factor else 1)
    return caps


def menu_bound(caps, guesses, copies=P):
    return min((bound, s, pivot) for s, moment in caps.items()
               for bound, pivot in [envelope(moment, s, guesses, copies)])


def menu_threshold(name, caps):
    lo, hi = 1, 2*N
    while hi-lo > 1:
        mid = (lo+hi)//2
        if menu_bound(caps, mid)[0] < F(1, 2):
            lo = mid
        else:
            hi = mid
    best, order, pivot = menu_bound(caps, 1)
    below = menu_bound(caps, lo)
    above = menu_bound(caps, hi)
    assert below[0] < F(1, 2) <= above[0] and best < 100*U_RATE
    print(name, "single", float(best), "order", order, "pivot", pivot,
          "enrichment upper", float(best/U_RATE), "second moment", float(menu_bound({2: caps[2]}, 1)[0]))
    print(name, "first unexcluded", hi, "previous", float(below[0]), below[1:],
          "next", float(above[0]), above[1:])
    for count in (2**16, 2**17):
        bound = menu_bound(caps, count)
        print(name, count, float(bound[0]), bound[1:])
    return best, hi


def physical():
    k = H//2
    assert 2*83048000-(k+343) == -763
    endpoint = F(1, 2**314)
    pair_error = F(2**29, 2**368)+N*endpoint
    assert pair_error < F(1, 2**291)
    lower_main = 1/(F(".03240017180909")*H*HIGH)
    upper_main = 1/(WHEEL*(H-27)*LOW)
    assert lower_main-endpoint > U_RATE and upper_main+endpoint < V_RATE
    assert upper_main*(upper_main+endpoint)+pair_error < PAIR_RATE
    tail = upper_main*(H-27)/((H-283)*2**25)+129*endpoint+F(1, 2**128)+F(1, 2**343)
    assert tail < FALSE_MARK
    q = 2**22
    moments = (q*q-q-1, 2*q**3-2*q*q-3*q-1)
    assert 92705**4*(q-2)+(moments[0]-92705**2)**2 > moments[1]*(q-2)
    lo, hi = (q+1-92701)//2-2, (q+1+92703)//2
    assert (lo, hi) == (2050800, 2143504)
    eta = F("5.801e-13")
    assert 2*31**2*(1+F(1, 2**700))/(83048000*F(".69314"))**2 < eta
    assert PAIR_RATE >= U_RATE**2 and eta > PAIR_RATE
    variance = hi**2*(PAIR_RATE-U_RATE**2)+hi*(eta-PAIR_RATE)+hi*V_RATE/P
    advantage = variance/(1-2*hi*V_RATE)
    baseline = min(i*U_RATE-i*(i-1)*PAIR_RATE for i in (lo, hi))
    lower = baseline-advantage-hi*FALSE_MARK
    one = min(i*(U_RATE-eta-FALSE_MARK)-2*i*(i-1)*PAIR_RATE for i in (lo, hi))
    any_bit = min(i*(U_RATE-2*eta-FALSE_MARK)-3*i*(i-1)*PAIR_RATE for i in (lo, hi))
    assert lower > F(".19932297") and one > F(".1222136") and any_bit > F(".0396614")
    print("risk", float(variance), float(advantage), float(lower), float(one), float(any_bit))
    print("clip", float(lower*(1-F(1, 2**32))/2), float(lower*(1-F(1, 2**32))))
    print("exact reader bits at depth k", float(2*any_bit*(110944625+400)))
    top, threshold = menu_threshold("end", moment_caps(False))
    inside, _ = menu_threshold("interior", moment_caps(True))
    assert threshold > 100000
    for hidden in range(20, 26):
        caps = sharp_caps(hidden)
        score, s, pivot = menu_bound(caps, 1, 2**hidden)
        assert (score < 100*U_RATE) == (hidden >= 21)
        print("window", hidden, "enrichment", float(score/U_RATE), "order", s, "pivot", pivot)
    sharp, _ = menu_threshold("uniform", caps)
    for guesses in (160552, 160553):
        value, pivot = min((row_bound(caps, guesses, 5, j), j) for j in range(90, 115))
        print("independent rows", guesses, "score", float(value), "pivot", pivot)
        assert (value < F(1, 2)) == (guesses == 160552)
    row = N*U_RATE-N*(N-1)*PAIR_RATE/2
    both = (2-N*U_RATE)*row
    for name, price in (("end", top), ("interior", inside), ("uniform", sharp)):
        assert both-2*N*FALSE_MARK-price > F(".58")
        print(name, "recovery error", float(row-N*FALSE_MARK-price),
              float(both-2*N*FALSE_MARK-price))


if __name__ == "__main__":
    scalar_panel()
    small_lists()
    small_sieve()
    selberg_panels()
    allocation_check()
    physical()
