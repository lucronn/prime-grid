"""Cost and tail of two-site jumps on the widest accepted progression."""

from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, gcd, isqrt, prod

getcontext().prec = 65
Y_BITS = 221_461_820
LEVEL = 110_728_000
WHEEL = 105_250_000
H = 332_192_809
P_LOW = D(14_288_242_377) / 10**17
P_HIGH = D(14_288_242_912) / 10**17
MU_LOW = D(".00042652323")
MU_HIGH = D(".000426523282")
SITE_HIGH = D(".9999920221636")
DEGREE = 16
YEAR = 31_557_600
POWERS = 2 * (1 + (H - 2) * D(".0066899224")) + 110_880_932 * D(".005")
CUSHION = D("1e-38")


def bounds():
    """Round common joint upper outwards before taking powers."""
    log_two = D(2).ln()
    max_log = LEVEL * log_two
    assert 1 + max_log < 2**27
    assert 4 + 2944 + 2*LEVEL + (4*DEGREE-2)*27 - Y_BITS < -450
    assert 12 * 3**128 * 2**410 < factorial(128)
    raw = H * log_two * P_HIGH * SITE_HIGH * (D(4)/(WHEEL-1)).exp()
    value = raw / (max_log - 3 * (DEGREE//2))
    margin = D("1e-23")
    upper = value + margin
    assert upper < D("1e-6")
    assert margin * value**7 > D(2)**-405
    print("joint constant, elementary marginal", upper, upper.sqrt())
    return upper


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 8 in (1, 3) else -1)


def test_dirichlet(stats):
    """Check h*chi and the harmonic and counting inequalities at every endpoint."""
    limit = 1000
    coef = [0] + [1]*limit
    conv = [0]*(limit+1)
    for p in range(3, limit+1, 2):
        if any(p % d == 0 for d in range(3, isqrt(p)+1, 2)):
            continue
        for n in range(p, limit+1, p):
            coef[n] *= 1-chi(p)
    harmonic = 0.0
    for n in range(1, limit+1):
        for k in range(n, limit+1, n):
            conv[k] += coef[n]*chi(k//n)
        harmonic += coef[n]/n
        assert conv[n] == 1
        assert sum(coef[n//3+1:n+1]) <= n
        assert 2*sum(coef[:n+1]) <= 3*n
        assert 1.111*harmonic + 3 >= float(D(n).ln())
        stats["convolution endpoints"] += 1


def subsets(primes, cutoff):
    return {prod(ps): ps for k in range(len(primes)+1) for ps in combinations(primes, k)
            if prod(ps) <= cutoff}


def sieve_checks(stats):
    """Compute exact Selberg squares, CRT counts and grouped local masses."""
    pool = (5, 7, 13)
    for order in (1, 2, 3, 4):
        for cutoff in (7, 35, 455):
            divisors = subsets(pool, cutoff)
            density = {p: F(order*(p-1), p*p) for p in pool}
            g = {d: prod((density[p] for p in ps), start=F(1))
                 for d, ps in subsets(pool, prod(pool)).items()}
            h = {d: prod((density[p]/(1-density[p]) for p in ps), start=F(1))
                 for d, ps in divisors.items()}
            total = sum(h.values())
            weights = {d: (-1)**len(ps)*sum(v for j, v in h.items() if j % d == 0)
                       / (g[d]*total) for d, ps in divisors.items()}
            assert weights[1] == 1 and all(abs(v) <= 1 for v in weights.values())
            form = sum(a*b*g[d*e//gcd(d, e)] for d, a in weights.items()
                       for e, b in weights.items())
            assert form == 1/total
            actual = F(0)
            size = 411
            for u in range(size):
                bad = prod(p for p in pool if any((u+6*i) % p == 0 and
                                                   (u+6*i) % (p*p) for i in range(order)))
                square = sum(v for d, v in weights.items() if bad % d == 0)**2
                assert square >= int(bad == 1)
                actual += square
                stats["pointwise squares"] += 1
            assert abs(actual-size*form) <= sum((2*order)**len(v) for v in divisors.values())**2
            stats["Selberg forms"] += 1
            for p in pool:
                found = sum(any((u+6*i) % p == 0 and (u+6*i) % (p*p)
                                for i in range(order)) for u in range(p*p))
                assert found == p*p*density[p]
                stats["wrong independent roots"] += (1-density[p] != (1-F(p-1, p*p))**order)
    for count in (2, 3, 4):
        for cutoff in (35, 91, 455):
            divs = subsets(pool, cutoff)
            def weights(order):
                return {d: prod((F(order*(p-1), p*p-order*(p-1)) for p in ps),
                                start=F(1)) for d, ps in divs.items()}
            base = weights(2)
            grouped = Counter()
            box = F(0)
            for group in product(divs, repeat=count):
                if prod(group) > cutoff:
                    continue
                common = prod(p for p in pool if any(d % p == 0 for d in group))
                grouped[common] += prod(base[d] for d in group)
                if max(group)**count <= cutoff:
                    box += prod(base[d] for d in group)
                stats["repeated divisors"] += prod(group) > common
            # At the small primes the union of 2*count roots can exceed p.
            # Compare the grouped inequality only on admissible support.
            allowed = {p for p in pool if p > 2*count}
            for d, value in grouped.items():
                if set(divs[d]) <= allowed:
                    local = prod(F(2*count*(p-1), p*p-2*count*(p-1)) for p in divs[d])
                    assert value <= local
            assert sum(grouped.values()) >= box
            stats["strict simplex"] += sum(grouped.values()) > box
    assert all(stats[k] for k in ("repeated divisors", "strict simplex", "wrong independent roots"))


def divisor_sites(label):
    """Count signed sites from the local Euler coefficients."""
    v = label
    rho = 1
    p = 5
    while p*p <= v:
        power = 0
        while v % p == 0:
            power += 1
            v //= p
        if power:
            rho *= power+1 if chi(p) == 1 else int(power % 2 == 0)
        p += 2
    if v > 1:
        rho *= 1+chi(v)
    assert rho % 2 == 0
    return rho//2


def jump_checks(stats):
    """Independent integer site counts, suffix jumps and interval traversal."""
    for step, width, b, stride in ((35, 5, 17, 4), (175, 6, 3, 2), (385, 9, 13, 1)):
        stop = b+width*stride*step
        radius = isqrt(stop)+2
        points = {}
        for x, z in product(range(-radius, radius+1), repeat=2):
            t = 2*x*x+x+9*z*z-2*z
            if b <= t < stop and (t-b) % stride == 0:
                rank, start = divmod((t-b)//stride, step)
                points.setdefault((start, rank), []).append((x, z))
        for u in range(step):
            if gcd(72*(b+u*stride)+17, step) > 1:
                continue
            stream = []
            actual = []
            for i in range(width):
                label = 72*(b+stride*(u+i*step))+17
                sites = sorted(points.get((u, i), ()))
                assert len(sites) == divisor_sites(label)
                assert len(set(z for x, z in sites)) == len(sites)
                prime = all(label % p for p in range(5, isqrt(label)+1, 2))
                if prime:
                    assert len(sites) == 1
                    stats["prime singletons"] += 1
                elif len(sites) == 1:
                    stats["composite singletons"] += 1
                if sites:
                    stream.append((i, min(2, len(sites))))
                    if any(label % (p*p) == 0 and chi(p) < 0
                           for p in range(5, isqrt(label)+1, 2)):
                        stats["inert square exceptions"] += 1
                actual.append(len(sites))
                stats["lost negative site"] += bool(sites) and not any(
                    x >= 0 and z >= 0 for x, z in sites)
                stats["missing second site"] += len(sites) >= 2
                stats["occupied"] += bool(sites)
                stats["all sites"] += len(sites)
                stats["ranks"] += 1
            jumps = []
            lo = calls = 0
            while lo < width:
                calls += 1
                first = next((j for j in range(lo, width) if actual[j]), None)
                if first is None:
                    break
                calls += 1
                jumps.append((first, 1+int(actual[first] > 1)))
                lo = first+1
            assert jumps == stream and calls <= 2*len(stream)+1
            todo = [(0, width)]
            leaves = []
            calls = 0
            while todo:
                left, right = todo.pop()
                calls += 1
                if not any(actual[left:right]):
                    continue
                if right-left == 1:
                    leaves.append((left, min(2, actual[left])))
                else:
                    mid = (left+right)//2
                    todo.extend(((mid, right), (left, mid)))
            assert leaves == stream
            assert calls + len(stream) <= tree([width], len(stream))
            stats["streams"] += 1
    assert all(stats[k] for k in ("inert square exceptions", "lost negative site",
                                  "composite singletons", "missing second site"))


def tree(lengths, cap):
    """One root per start, two children per positive internal node and a leaf test."""
    return len(lengths) + cap + 2*sum(min(cap, (1 << depth)*sum(n > 1 << depth for n in lengths))
                                      for depth in range((max(lengths)-1).bit_length()))


def centered(n, joint, rate, floor):
    """Upper bounds through order 16 for one centered start divided by k!."""
    falling = [D(1), n*rate]
    for k in range(2, DEGREE+1, 2):
        j = k//2
        even = comb(n, k) * factorial(k) * factorial(j) * joint**j
        if k > 2:
            a = falling[-1]
            falling.append((a+(a*a+4*a*even).sqrt())/2)
        falling.append(even)
    stirling = [1]
    moments = [D(1), D(0)]
    for k in range(1, DEGREE+1):
        stirling = [0]+[j*stirling[j]+stirling[j-1] for j in range(1, k)]+[1]
        if k % 2:
            continue
        raw = sum(v*f for v, f in zip(stirling, falling))
        if k == 2:
            raw -= (n*floor)**2
        else:
            moments.append((moments[-1]*raw).sqrt()+CUSHION)
        moments.append(raw+CUSHION)
    return [value / factorial(j) for j, value in enumerate(moments)]


def convolve(left, right):
    return [sum(left[i]*right[k-i] for i in range(k+1)) for k in range(DEGREE+1)]


def tail_controls(stats):
    """Enumerate dependent group costs and compare exact convolution and shifted tails."""
    laws = ((0, 0, 1, 7), (3, 0, 1, 1))
    for count in range(1, 5):
        for schedule in product(laws, repeat=count):
            truth = [sum(draw) for draw in product(*schedule)]
            size = len(truth)
            mean = F(sum(truth), size)
            coeff = [1]+[0]*DEGREE
            for law in schedule:
                mu = F(sum(law), len(law))
                series = [sum((x-mu)**k for x in law)/(len(law)*factorial(k))
                          for k in range(DEGREE+1)]
                coeff = convolve(coeff, series)
            for k in (2, 4, 8, 16):
                for offset in (0, 2):
                    left = [F(offset**j, factorial(j)) for j in range(DEGREE+1)]
                    bound = convolve(left, coeff)[k]*factorial(k)
                    assert bound == sum((x-mean+offset)**k for x in truth)/size
                    cap = int(mean)+3
                    assert sum(x >= cap for x in truth)*(cap-mean+offset)**k <= size*bound
                    stats["exact shifted tails"] += 1


def prime_hit(n):
    return n*(1-D("1e-6"))*P_LOW-D("12.000099")*comb(n, 2)*P_HIGH**2


def gross(slots, starts, failure):
    net = 1-failure-D(".002002")-slots*P_HIGH/2**23-D(2)**-59-D(2)**-259-CUSHION
    fixed = 75*86400+1+POWERS+4700*starts+D(".0010003")*slots
    return net, fixed


def cap_proposals(mean, room, coeff):
    """Float search only. The reported offers are checked with Decimal below."""
    variance = 2*coeff[2]
    sd = variance**0.5
    caps = {"first": (int(mean/room), 1, 0),
            "second": (int(((mean**2+variance)/room)**0.5), 2, -1),
            "Cantelli": (int(mean+sd*((1-room)/room)**0.5), 2, -2)}
    best = caps["Cantelli"]
    scale = [coeff[k]*factorial(k)/sd**k for k in range(DEGREE+1)]
    for degree in range(4, DEGREE+1, 2):
        for half_steps in range(9):
            shifted = sum(term*v for term, v in zip(TAYLOR[degree, half_steps], scale))
            bound = mean + sd*((shifted/room)**(1/degree)-half_steps/2)
            best = min(best, (int(bound), degree, half_steps))
    caps["shift"] = best
    return caps


TAYLOR = {(k, a): [comb(k, j)*(a/2)**(k-j) for j in range(k+1)]
          for k in range(4, DEGREE+1, 2) for a in range(9)}


def check_cap(mean, coeff, room, proposal):
    cap, degree, steps = proposal
    var = 2*coeff[2]
    if degree == 1:
        tail = lambda t: mean/t
    elif steps == -1:
        tail = lambda t: (var+mean**2)/t**2
    elif steps == -2:
        tail = lambda t: var/(var+(t-mean)**2)
    else:
        shift = var.sqrt()*steps/2
        poly = sum(coeff[j]*factorial(j)*comb(degree, j)*
                   (shift**(degree-j) if j < degree else 1) for j in range(degree+1))
        tail = lambda t: poly/(t-mean+shift)**degree
    assert tail(cap+1) <= room < tail(cap)
    return tail(cap+1)


def quote(label, lengths, joint, rate, floor):
    coeff = [D(1)]+[D(0)]*DEGREE
    failure = D(1)
    reached = D(0)
    for n in lengths:
        reached += failure*n
        failure *= 1-prime_hit(n)
    for n, count in Counter(lengths).items():
        elem = centered(n, joint, rate, floor)
        while count:
            if count % 2:
                coeff = convolve(coeff, elem)
            elem = convolve(elem, elem)
            count //= 2
    net, fixed = gross(sum(lengths), len(lengths), failure)
    room = net-D(".5")
    mean = sum(lengths)*rate
    caps = cap_proposals(float(mean), float(room), list(map(float, coeff)))
    for proposal in caps.values():
        spent = check_cap(mean, coeff, room, proposal)
    cap, degree, steps = caps["shift"]
    starts = len(lengths)
    slots = sum(lengths)
    calls = 2*cap+starts
    nodes = tree(lengths, cap)
    left = YEAR-fixed
    old = int(reached*SITE_HIGH/room)+1
    new_time = fixed+calls
    old_time = fixed+old
    print(label, "starts, first width, slots, bytes", starts, lengths[0], slots,
          starts*27_682_739, "net", round(net, 12), "mean", round(mean, 6))
    print("caps and shifts", caps, "net less overflow", round(net-spent, 12),
          "stopped full site cap", old)
    print("calls, nodes", calls, nodes, "seconds left", round(left, 3),
          "per jump, per tree, per scanned rank",
          *(round(left/price, 6) for price in (calls, nodes, slots)))
    print("unit prices: years old/jumps/tree, percent and ratio saved on jumps",
          *(round(x, 8) for x in (old_time/YEAR, new_time/YEAR, (fixed+nodes)/YEAR,
                                  100*(1-new_time/old_time), old_time/new_time)))


def sweep(joint, rate, floor):
    best = {}
    for n in range(32_768, 262_145, 8192):
        elem = list(map(float, centered(n, joint, rate, floor)))
        coeff = [1.0]+[0.0]*DEGREE
        miss = 1-float(prime_hit(n))
        for starts in range(1, min(256, 2**24//n)+1):
            coeff = convolve(coeff, elem)
            slots = n*starts
            net, fixed = gross(slots, starts, D(miss**starts))
            if net <= D(".50"):
                continue
            caps = cap_proposals(float(rate)*slots, float(net)-.5, coeff)
            for name, proposal in caps.items():
                price = (YEAR-float(fixed))/(starts+2*proposal[0])
                if name not in best or best[name][0] < price:
                    best[name] = (price, n, starts)
    print("jump price grid", best)
    return best["shift"][1:]


if __name__ == "__main__":
    stats = Counter()
    test_dirichlet(stats)
    sieve_checks(stats)
    jump_checks(stats)
    tail_controls(stats)
    print(dict(stats))
    joint = bounds()
    for mode, rate, floor in (("elementary", joint.sqrt(), D(0)),
                              ("GRH", MU_HIGH, MU_LOW)):
        n, count = sweep(joint, rate, floor)
        for name, lengths in (("original", [65536]*2+[131072]+[262144]*32),
                              ("previous", [65536]*256), ("grid", [n]*count)):
            quote(mode+" "+name, lengths, joint, rate, floor)
