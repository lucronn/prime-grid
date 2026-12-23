"""Check capped positive norm reads, the finite sieves and the cost of collisions."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import ceil, factorial, gcd, isqrt, lcm, log, prod, sqrt

from flint import fmpz

from prime_cache_edges import actual_points
from prime_norm_budget import ACCEPT, ALLOWANCES, K_LOG, LENGTH
from prime_norm_tree import operands, panels, read_tree
from prime_norm_wheel import designs, permitted, progression
from structure import primes_through


UPPER = F(".26347593000")
HIT = F(".26347447784") - F(".06941920653")/2
TARGET = F(".502")
ONE = F(1)
CASES = {
    "original": (F(".00109"), F(".0002872")),
    "smooth": (F(".000750"), F(".0001975")),
    "disk": (F(".0006661"), F(".0001755")),
    "joint": (F(".000018"), F(".000004743")),
}


def constants():
    t = 57_550_000
    assert 83_048_000*F(".693147") > t
    wheel = F("28.93")
    assert F(2084512095586322913, 2**56) < wheel
    smooth = F("1.1157479967")*wheel*(1+2/(10000*F(".60459")))/(t-5000)
    disk = F(75050, 74950)**2*F("3.141592654")/4*F(t+150100, t+50)
    square = F(1, 2**21)
    tau = {"original": F(".001089"), "smooth": F(".000749552"),
           "disk": F(".000666080"), "joint": F(".000017986")}
    assert F("34.068")*(2*t+5)/t**2 < (tau["original"]-square)**2
    assert smooth < (tau["smooth"]-square)**2
    assert smooth*disk < (tau["disk"]-square)**2
    gamma = prod(F(4*i, 4*i+3) for i in range(1, 1025))
    assert 1025**3*gamma**4 < F(".9192")**4
    assert 28930**4*5750327034205578 < 15377**4*2**56
    joint = (F(".9192")*F("15.377")*F(50064, 49936))**4
    joint *= (F(".484")+F(576, 200000))/(1-F(300000, t))
    joint *= F(t+200256, (t+64)*t)**3
    assert joint < F(".0000179852")**4
    assert F(".0000179852")*(1+square)+F(1, 2**40)+square**2 < tau["joint"]
    for mode, (occupied, collision) in CASES.items():
        assert tau[mode]*F(".22")**10/factorial(10) < F("1e-16")
        error = (F("1e-16")+F(1, 2**(785-266)))/ACCEPT
        assert tau[mode]+error < occupied
        bound = tau[mode]*UPPER*(1+F("7e-8"))+LENGTH*error
        assert bound < collision
        print(mode, "tau and collision upper", float(tau[mode]), float(bound))


def skip_cap(reads, width):
    return reads*((LENGTH+width-1)//width)+(width-1).bit_length()


def calendars():
    for name, (occupied, collision) in CASES.items():
        best = {}
        for reads in range(3, 13):
            multiplier = sum((1-UPPER)**j for j in range(reads))
            debit = reads*F(".000000156412")+F(".002002")+F(1, 2**60)
            slack = HIT*multiplier-debit-TARGET
            assert slack > 0
            reached = reads-HIT*(reads-multiplier)/UPPER
            cost = 0
            for b in range(22):
                blocks = (LENGTH+(1 << b)-1) >> b
                if b:
                    cost += 2*min(blocks, LENGTH*occupied)
                extra = ceil(reached*cost/slack)
                charge = reached*cost/extra if extra else 0
                row = reads*blocks+extra, reads, 1 << b, HIT*multiplier-debit-charge
                best["both"] = min(best.get("both", row), row)

            for fresh in (False, True):
                def floor(width):
                    single = max(0, HIT-(width-1)*collision)
                    if fresh:
                        return 1-(1-single)**reads-debit
                    return multiplier*single-debit

                low, high = 1, LENGTH
                while high-low > 1:
                    mid = (high+low)//2
                    if floor(mid) >= TARGET:
                        low = mid
                    else:
                        high = mid
                assert floor(low) >= TARGET > floor(high)
                for label, widths in (("all", range(1, low+1)),
                                      ("dyadic", (1 << i for i in range(low.bit_length())))):
                    cap, width = min((skip_cap(reads, w), w) for w in widths)
                    key = ("fresh " if fresh else "shared ")+label
                    row = cap, reads, width, floor(width)
                    best[key] = min(best.get(key, row), row)
        for mode, (cap, reads, width, floor_value) in best.items():
            assert floor_value >= TARGET
            slopes = reads if mode.startswith("fresh") else 1
            random_bytes = (64*reads*K_LOG+slopes*(K_LOG-35)+7)//8
            seconds = tuple((100*t//cap)/100 for t in ALLOWANCES)
            print(name, mode, cap, reads, width, round(float(floor_value), 10),
                  "seconds", seconds, "bytes", random_bytes)
        if name == "original":
            assert best["both"][:3] == (579449, 9, 256)
            assert best["shared all"][:3] == (50668, 5, 207)
            assert best["shared dyadic"][:3] == (57352, 7, 256)


def convolution(a, b):
    result = [0]*len(a)
    for d in range(1, len(a)):
        if a[d]:
            for n in range(d, len(a), d):
                result[n] += a[d]*b[n//d]
    return result


def harmonic():
    limit = 4096
    chi = [0, 1, -1]*(limit//3+1)
    chi = chi[:limit+1]
    units = [0]+[1]*limit
    primes = primes_through(limit)
    for wheel in (6, 30, 330):
        f = units.copy()
        correction = units.copy()
        derivative = [0.0]*(limit+1)
        for p in primes:
            inert = wheel % p and chi[p] == -1
            for i in range(p, limit+1, p):
                if not inert:
                    f[i] = 0
                correction[i] *= 0 if wheel % p else 1-chi[p]
            if inert:
                power = p
                while power <= limit:
                    derivative[power] = log(p)
                    power *= p
        squares = [0]*(limit+1)
        for a in range(1, isqrt(limit)+1):
            squares[a*a] = f[a]
        pair = convolution(f, f)
        assert convolution(pair, convolution(chi, correction)) == convolution(units, squares)
        weighted = convolution(f, derivative)
        mass = moment = powers = area = 0
        values = []
        for n in range(1, limit+1):
            s = log(n)
            assert abs(weighted[n]-f[n]*s) < 1e-12
            mass += f[n]/n
            powers += derivative[n]/n
            moment += f[n]*s/n
            area += pair[n]/n
            integral = s*mass-moment
            assert abs(powers-s/2) < 50
            assert (s-50)*mass <= 1.5*integral <= (s+50)*mass
            values.append(mass)
        assert all(value <= mass*(75050/74950)*sqrt((log(n)+75050)/(s+50))
                   for n, value in enumerate(values, 1))
        assert area <= mass**2
    # Integrate the staircase exactly on each of the truncated log intervals.
    L = 3.141592653589793/(3*sqrt(3))
    count = 0
    for width in (.5, 3, 10, 10000):
        for edge in (-3, 0, .25, 2, 4, log(limit)):
            integral = sum(chi[n]/n*max(0, min(width, edge-log(n))) for n in range(1, limit+1))
            assert integral/width <= L+2/width
            count += 1
    print("convolution, logarithmic derivative and tail cases", limit*3, count)


def sieve_checks():
    primes = (5, 11, 17)
    divisors = {1: (1, 1)}
    for j in range(1, len(primes)+1):
        for group in combinations(primes, j):
            d = prod(group)
            if d <= 55:
                divisors[d] = ((-1)**j, prod(p-1 for p in group))
    G = sum(ONE/phi for _, phi in divisors.values())
    weights = {}
    for d, (sign, phi) in divisors.items():
        inner = sum(ONE/bphi for b, (_, bphi) in divisors.items()
                    if b*d <= 55 and gcd(b, d) == 1)
        weights[d] = sign*d*inner/(G*phi)
    assert weights[1] == 1 and max(map(abs, weights.values())) == 1
    terms = Counter()
    for d, x in weights.items():
        for e, y in weights.items():
            terms[lcm(d, e)] += x*y
    assert sum(c/d for d, c in terms.items()) == 1/G
    ordinary = terms.copy()
    paired = terms.copy()
    for p in primes:
        ordinary[p*p] += 1
        if p <= 11:
            for d, coeff in terms.items():
                paired[d*p*p] += coeff
        else:
            paired[p*p] += 1
        for q in primes:
            paired[p*p*q*q] += 1
    scale = lcm(*(c.denominator for c in terms.values()))

    def majorant(table, n):
        return sum(c for d, c in table.items() if n % d == 0)

    failures = fourths = 0
    for i in range(5**3):
        n = 5**(i % 5)*11**(i//5 % 5)*17**(i//25 % 5)
        valid = True
        for p in primes:
            reduced = n
            while reduced % (p*p) == 0:
                reduced //= p*p
            valid &= reduced % p != 0
        for table in (ordinary, paired):
            assert majorant(table, n) >= valid
        failures += valid and majorant(terms, n) < 1
        fourths += valid and n % 5**4 == 0
    assert failures and fourths
    checks = 0
    for table in (ordinary, paired):
        density = sum(c/d for d, c in table.items())
        for step in (96, -96, 192, -192):
            for start in (31, 127):
                for size in (1, 19, 91, 702):
                    for a, b in ((1, 1), (1, 2)):
                        restrictions = [(7, 0), (7, 3), (13, a), (13, b)]
                        values = [majorant(table, 200000+start+step*i) for i in range(size)]
                        for k in range(5):
                            for bad in combinations(restrictions, k):
                                hits = [i for i in range(size) if all(i % p == r for p, r in bad)]
                                if len(dict(bad)) < len(set(bad)):
                                    assert not hits
                                    continue
                                expected = size*density/prod(dict(bad))
                                error = abs(sum(values[i] for i in hits)-expected)
                                assert error <= sum(map(abs, table.values()))
                                checks += 1
                        accepted = sum(v for i, v in enumerate(values)
                                       if all(i % p != r for p, r in restrictions))
                        allowed = prod(F(p-len({r for q, r in restrictions if p == q}), p)
                                       for p in (7, 13))
                        assert abs(accepted-size*allowed*density) <= 16*sum(map(abs, table.values()))
    print("sieve denominator, missed with no squares, fourth powers, CRT checks",
          scale, failures, fourths, checks)


def grouped(values, stride):
    buckets = defaultdict(list)
    for exponent in values:
        turn, residue = divmod(exponent, stride)
        buckets[residue].append(turn)
    return buckets


@lru_cache(maxsize=1)
def clips(length, step):
    """Index the two unary forms once per step, before selecting the anchor."""
    stride = step//96
    left, right = operands(stride, length)
    full = length*step
    first = [(u*u-1)//24 for u in range(1, isqrt(full)+1, 2) if u % 3]
    second = [(v*v-1)//4 for v in range(1, isqrt(full//6)+1, 2)]
    return ((grouped(left, stride), grouped(right, stride)),
            (grouped(first, step//24), grouped(second, step//24)))


def matches(buckets, stride, address):
    left, right = buckets
    for c, xs in left.items():
        ys = right.get((address-c) % stride)
        if ys:
            yield xs, ys, int(c > address)


def slots(groups, low, high, *, first_two=False):
    """Walk the sorted quotient lists along the lower edge of the interval."""
    for xs, ys, carry in groups:
        pos = len(ys)
        for x in xs:
            base = x+carry
            while pos and base+ys[pos-1] >= low:
                pos -= 1
            stop = min(pos+2, len(ys)) if first_two else len(ys)
            for j in range(pos, stop):
                slot = base+ys[j]
                if slot >= high:
                    break
                yield slot


def capped(ordinary, other, low, high):
    if other is None:
        total = 0
        for _ in slots(ordinary, low, high, first_two=True):
            total += 1
            if total == 2:
                break
        return total
    # A third ordinary witness at another slot might be the first joint one.
    multiplicity = Counter(slots(ordinary, low, high))
    total = 0
    for i in slots(other, low, high):
        total += multiplicity[i]
        if total >= 2:
            return 2
    return total


def traverse(length, width, query, skip, cap):
    """Return the first singleton, number of requests and cap exhaustion."""
    count = 0
    pending = [(a, min(length, a+width)) for a in range(0, length, width)]
    pending.reverse()
    while pending:
        low, high = pending.pop()
        if count >= cap:
            return None, count, True
        value = query(low, high)
        count += 1
        if not value:
            continue
        if skip:
            if value > 1:
                continue
            while high-low > 1:
                if count >= cap:
                    return None, count, True
                mid = (low+high)//2
                left = query(low, mid)
                count += 1
                assert left <= 1
                if left:
                    high = mid
                else:
                    low = mid
            return low, count, False
        if high-low == 1:
            if value == 1:
                return low, count, False
        else:
            mid = (low+high)//2
            pending.extend(((mid, high), (low, mid)))
    return None, count, False


def examples():
    yield from panels()
    for wheel, anchor, step, guards, _ in designs():
        if wheel > 440:
            continue
        allowed = permitted(anchor, step, wheel, guards, wheel, Counter())
        yield len(guards), step, anchor+96*wheel*allowed.index(True)


def positive_six(n):
    total = 0
    for v in range(1, isqrt(n//6)+1):
        rest = n-6*v*v
        total += rest > 0 and isqrt(rest)**2 == rest
    return total


def reader_tests(counts, prime, ordinary, other, stats):
    length = len(counts)
    checked = {}

    def query(a, b):
        if (a, b) not in checked:
            value = capped(ordinary, other, a, b)
            assert value == min(2, sum(counts[a:b]))
            checked[a, b] = value
        return checked[a, b]

    first = next((i for i, r in enumerate(counts) if r == 1), None)
    for width in (1, 2, 3, 4, 7, 8):
        target = None
        lost = collisions = 0
        for a in range(0, length, width):
            b = min(length, a+width)
            value = query(a, b)
            stats["short"] += b-a < width
            if value == 1 and target is None:
                target = a+counts[a:b].index(1)
            for i in range(a, b):
                if prime[i]:
                    neighbors = sum(counts[j] > 0 for j in range(a, b) if j != i)
                    assert (value == 2) == bool(neighbors)
                    collisions += neighbors
                    lost += value == 2
        assert lost <= collisions
        stats["lost prime occurrences"] += lost
        stats["ordered collisions"] += collisions
        n = sum(prime)
        assert (n > lost) >= n-n*(n-1)//2-collisions
        for skip in (False, True):
            expected = target if skip else first
            result, cost, exhausted = traverse(length, width, query, skip, 2*length+4)
            assert result == expected and not exhausted
            assert traverse(length, width, query, skip, cost) == (expected, cost, False)
            assert traverse(length, width, query, skip, cost-1) == (None, cost-1, True)
            if skip:
                assert cost <= ceil(length/width)+(width-1).bit_length()
            stats["stops and caps"] += 1
            stats["wrong stop"] += result is not None and not prime[result]
    stats["intervals"] += len(checked)


def physical_panels():
    totals = Counter()
    by_band = defaultdict(Counter)
    stats = [Counter(), Counter()]
    masks = Counter()
    for length, step, anchor in examples():
        assert 0 < anchor < step and anchor % 96 == 31 and step % 96 == 0
        labels = [anchor+i*step for i in range(length)]
        band = 0 if labels[-1] < 2**16 else 1 if labels[-1] < 2**22 else 2
        points = actual_points(labels)
        ordinary = Counter(i for i, x, y in points)
        counts = [ordinary[i] for i in range(length)]
        if gcd(anchor, step) == 1:
            reference = progression(anchor, step, length)
        else:
            reference = [sum(1 if d % 3 == 1 else -1 for d in range(1, isqrt(n)+1)
                             if n % d == 0) for n in labels]
        assert counts == reference
        bitmap = sum((r % 2) << i for i, r in enumerate(counts))
        assert read_tree(points, 64, True, masks) == bitmap
        # Distinct x have distinct exponent addresses at this toy size.
        by_x = Counter(x for i, x, y in points)
        totals["repeated x terminals"] += sum(n > 2 for n in by_x.values())
        prime = [bool(fmpz(n).is_prime()) for n in labels]
        six = [positive_six(n) for n in labels]
        paired = [a*b for a, b in zip(counts, six)]
        assert all(paired[i] == 1 for i in range(length) if prime[i])
        first, second = clips(length, step)
        left = tuple(matches(first, step//96, (anchor-31)//96))
        right = tuple(matches(second, step//24, (anchor-7)//24))
        assert Counter(slots(left, 0, length)) == ordinary
        assert Counter(slots(right, 0, length)) == Counter(dict(enumerate(six)))
        for i, n in enumerate(labels):
            for p in (5, 11, 17):
                if n % p:
                    continue
                if n % (p*p):
                    assert counts[i] == 0
                    totals["inert first"] += 1
                elif counts[i]:
                    totals["inert square"] += 1
            if paired[i]:
                for p in (5, 11, 13, 17, 19, 23):
                    reduced = n
                    while reduced % (p*p) == 0:
                        reduced //= p*p
                    assert reduced % p != 0
            for j in range(length):
                if i != j and prime[i] and paired[j]:
                    assert labels[j] == n+(j-i)*step
                    totals["positive gap" if j > i else "negative gap"] += 1
        totals["cross terms"] += min(2, sum(counts)*sum(six)) != min(2, sum(paired))
        for arm, row in enumerate((counts, paired)):
            stats[arm]["multiple slot"] += sum(r > 1 for r in row)
            stats[arm]["composite singleton"] += sum(r == 1 and not p for r, p in zip(row, prime))
            reader_tests(row, prime, left, right if arm else None, stats[arm])
        by_band[band].update(rows=1, labels=length, primes=sum(prime),
                             ordinary=sum(counts), joint=sum(paired))
    assert all(totals[key] for key in ("inert square", "inert first", "positive gap",
                                       "negative gap", "cross terms"))
    assert masks["unresolved terminal"] == totals["repeated x terminals"]
    for band, values in sorted(by_band.items()):
        print("band", band, dict(values))
    for arm, result in enumerate(stats):
        assert all(result[k] for k in ("lost prime occurrences", "multiple slot", "short"))
        print("joint" if arm else "ordinary", dict(result))
    print("panel controls", dict(totals), "old tree queries", masks["queries"])



if __name__ == "__main__":
    constants()
    calendars()
    harmonic()
    sieve_checks()
    physical_panels()
