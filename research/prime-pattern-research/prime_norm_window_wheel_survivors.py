"""Shifted prime witnesses on the original enlarged wheel and stopped readers."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt


MIN_RATE = Q(14288242377, 10**17)
MAX_RATE = Q(14288242912, 10**17)
LOW = Q(".999999")*MIN_RATE
HIGH = Q("1.000001")*MAX_RATE
TRAFFIC = 8*320_000_000_000*31_557_600
LARGE, MEDIUM, SMALL = 2**18, 2**17, 2**16
EPS = Q(1, 2**100)


def prime(n):
    return n > 1 and all(n % p for p in range(2, isqrt(n)+1))


def f(x):
    return 2*x*x+x


def c(z):
    return 9*z*z-2*z


def miniatures():
    stats = Counter()
    for wheel, a, base, length in ((5, 2, 10, 19), (7, 4, 6, 31), (35, 8, 4, 121)):
        assert length < wheel**2
        ranks = 4
        limit = base+a*(length+wheel*ranks)+8*wheel**2
        bound = isqrt(limit)+1
        points = defaultdict(list)
        for x in range(-bound, bound+1):
            for z in range(-bound, bound+1):
                total = f(x)+c(z)
                if total < limit:
                    points[total].append((x, z))
        for extra in (1, 2, 3, 5):
            span = extra*wheel**2
            for u in range(length):
                target = base+a*u
                if gcd(72*target+17, wheel) != 1:
                    continue
                groups = defaultdict(list)
                for i in range(ranks):
                    t = target+a*wheel*i
                    for level in range(t % span, limit, span):
                        h = (level-t)//span
                        label = 72*level+17
                        if h and prime(label):
                            assert len(points[level]) == 1
                            stats["prime shifts"] += 1
                            stats["negative prime shifts"] += h < 0
                        for x, z in points[level]:
                            x0, z0 = x % wheel, z % wheel
                            j, k = x//wheel, z//wheel
                            carry = (f(x0)+c(z0)-target)//wheel
                            derivative = (4*x0+1)*j+(18*z0-2)*k-a*i
                            assert (carry+derivative) % wheel == 0
                            assert (carry+derivative)//wheel+2*j*j+9*k*k == h*extra
                            recovered = (f(x)+c(z)-base)*pow(a, -1, wheel**2)
                            assert (recovered-i*wheel) % wheel**2 == u
                            stats["missing rank"] += recovered % wheel**2 != u
                            groups[x0, z0].append((j, k, i))
                            stats["lifts"] += 1
                            stats["lost carry"] += derivative % wheel != 0
                            stats["wrong sign"] += (carry+derivative+2*a*i) % wheel != 0
                            stats["singular axis"] += gcd(4*x0+1, wheel) > 1
                            if h:
                                stats["composite shift"] += not prime(label)
                                for width in (64, 512, 4096, 32768):
                                    exact = label//width == (72*t+17)//width
                                    r = (72*t+17) % width
                                    assert exact == (0 <= r+72*h*span < width)
                                    stats["same bin" if exact else "edge"] += 1
                for (x0, z0), triples in groups.items():
                    for (j, k, i), (jj, kk, ii) in product(triples, repeat=2):
                        dx, dz, di = j-jj, k-kk, i-ii
                        if not (dx or dz or di):
                            continue
                        assert ((4*x0+1)*dx+(18*z0-2)*dz-a*di) % wheel == 0
                        stats["collisions"] += 1
    assert all(stats[key] for key in ("negative prime shifts", "same bin", "edge",
                                      "wrong sign", "lost carry", "singular axis",
                                      "collisions", "composite shift"))
    print("signed", dict(stats))


def lines():
    stats = Counter()
    for wheel in (5, 7, 35):
        for d, e in product(range(-5, 6), repeat=2):
            if not (d or e):
                continue
            residues = Counter(((4*x+1)*d+(18*z-2)*e) % wheel
                               for x, z in product(range(wheel), repeat=2))
            g = gcd(d, e, wheel)
            for r in range(wheel):
                assert residues[r] == (wheel*g if not r % g else 0)
                stats["residues"] += 1
                stats["nonunit"] += g > 1 and residues[r] > 0
    print("lines", dict(stats))


def boundaries():
    tests = 0
    for width in (16, 32, 128):
        for u in range(1, 4*width+1):
            for shift in (1, width//4, width//2):
                whole, tail = divmod(u, width)
                right = sum(x//width != (x+shift)//width for x in range(u))
                left = sum(x//width != (x-shift)//width for x in range(u))
                assert right == whole*shift+max(0, tail+shift-width)
                assert left == whole*shift+min(tail, shift)
                assert right*width <= shift*u
                if 2*u >= width:
                    assert left*width <= 2*shift*u
                tests += 1
    print("boundary tests", tests)


def stopping():
    tests = 0
    # H is an expensive start, P a cheap start containing a prime, E a cheap blank.
    for length in range(1, 7):
        laws = [dict(H=Q(i+2, 20), P=Q(1, 20), E=Q(17-i, 20)) for i in range(length)]
        total = Q(0)
        for states in product("HPE", repeat=length):
            mass = Q(1)
            for law, state in zip(laws, states):
                mass *= law[state]
            first = next((s for s in states if s != "E"), "E")
            if first == "P":
                total += mass
            tests += 1
        folded = Q(0)
        for law in reversed(laws):
            folded = law["P"]+law["E"]*folded
        assert total == folded
    print("stopped words", tests)


def cover():
    r = 166096404
    lower_wheel = 48397931+25*3982565
    log_collision = 13+36+4*r-3*lower_wheel-221461823
    assert 2*lower_wheel > 221461824
    assert log_collision < -900000
    print("log collision upper", log_collision)
    # Use the sharper independently counted lower log for the bound on M.
    assert 2*r-2*151816294 < 28560400
    assert 28560400+104+151846106+1 < 181000000
    assert 110730963+18 < lower_wheel
    # Absolute and mean log gap, then the chord for exp on [0,.067].
    peak = Q(181000000, 26*105250000)
    tail = Q(181000000, 40*(2**40-1))
    mean = Q(10, SMALL-1)+tail
    assert 2**40 < 2**14*105250000 and 14*Q(".694") < 10
    assert peak < Q(".067")
    assert 1+peak/(2*(1-peak/3)) < Q("1.04")
    assert Q("12.00009761")*(1+Q("1.04")*mean) < Q("12.003")
    single = Q(28560400+104, 26*105250000)
    assert Q("12.00009761")/(1-single) < Q("12.14")
    print("gap logs", float(peak), float(mean), "rates", float(LOW), float(HIGH))


def tail_bound(size, limit, retained, coefficient, whole_loss=0):
    """One-sided Chebyshev lower bound for exceeding a fixed traffic threshold."""
    lower = size*LOW*retained
    if lower <= limit:
        return Q(0)
    second = size*HIGH+size*(size-1)*coefficient*MAX_RATE**2
    return max(Q(0), (lower-limit)**2/(second-2*limit*lower+limit**2)-whole_loss-EPS)


def fixed():
    for n, h_bits, margin, threshold in ((1, 104, 132, 70), (SMALL, 88, 116, 70),
                                         (SMALL, 80, 108, 68), (SMALL, 80, 100, 68),
                                         (SMALL, 80, 96, 68)):
        ratio = Q(72*2**h_bits, 2**margin)
        coefficient = Q("12.14") if n == 1 else Q("12.003")
        lower = tail_bound(n*2**h_bits, 2**threshold, Q(1), coefficient, ratio+EPS)
        print("simple", n, h_bits, margin, threshold, float(lower))
        assert lower > Q(".075")

def signed_credit(n, margin, threshold):
    # For small b all positive shifts through .43 of a bin are safe.
    h_low = (43 << margin)//7200
    safe = tail_bound(n*h_low, threshold, Q(1), Q("12.003"))
    best = Q(0)
    geometry = None
    for power in range(90, 97):
        for mantissa in range(16, 32):
            h = (mantissa << (power-4))//n
            for negative in (0, h//3, h//2):
                positive = h-negative
                if 144*positive > 2**margin:
                    continue
                bad = Q(72*(positive*(positive+1)//2+negative*(negative+1)),
                        h*(1 << margin))
                prob = tail_bound(n*h, threshold, 1-bad-EPS, Q("12.003"))
                if prob > best:
                    best = prob
                    geometry = (power, mantissa, round(negative/h, 3))
    return min(best, safe), geometry


def stopped_ceiling(heavy):
    # Give free choice of any prime on a cheap start. The final unqueried start is free.
    credit = SMALL*HIGH
    for n in (SMALL, MEDIUM, *([LARGE]*32)):
        positive = n*HIGH
        credit = positive+(1-heavy[n]-positive)*credit
    return credit


def little_weights():
    """Exact norms, multiplicities and compatible progressions on small rough parts."""
    split = [11, 17, 19, 41, 43]
    assert all(p % 8 in (1, 3) and prime(p) for p in split)
    weights = {1: 1}
    for p in split:
        weights.update({p*m: 2*w for m, w in weights.items() if p*m <= 1500})
    mass = sum(Q(w, m) for m, w in weights.items())
    diagonal = sum(Q(w*w, m) for m, w in weights.items())
    assert diagonal <= mass*mass
    stats = Counter()
    for m, weight in weights.items():
        assert sum(weights[d]*weights[m//d] for d in weights if m % d == 0) == weight**2
        for p in range(1511, 3000):
            label = m*p
            if label % 72 != 17 or not prime(p):
                continue
            t = (label-17)//72
            indices = range(-isqrt(t)-1, isqrt(t)+2)
            left = {f(x) for x in indices}
            sites = sum(t-c(z) in left for z in indices)
            assert sites == weight
            stats["labels"] += 1
            stats["signed sites"] += sites
        for d in weights:
            if m % d == 0:
                assert sum(Q(w, j) for j, w in weights.items() if j % d == 0) <= weights[d]*mass/d
    for gap in (1, 11, 17, 19, 121, 187, 323, 11*17*19*41*43):
        joint = Q(0)
        for (m, w), (other, v) in product(weights.items(), repeat=2):
            d = gcd(m, other)
            if gap % d:
                stats["incompatible"] += 1
                continue
            joint += Q(w*v*d, m*other)
            # First cofactor modulo other/d, with m/d a unit.
            modulus = other//d
            p0 = -(gap//d)*pow(m//d, -1, modulus) % modulus
            j0 = m*p0
            assert j0 % m == (j0+gap) % other == 0
            stats["shared"] += d > 1
            stats["nonunit"] += gcd(p0, modulus) > 1
        bound = mass**2
        for p in split:
            if gap % p == 0:
                bound *= 1+Q(4, p)
        assert joint <= bound
        cells = {1: list(weights)}
        for prime_factor in split:
            if gap % prime_factor:
                continue
            finer = {}
            for code, values in cells.items():
                no = [m for m in values if m % prime_factor]
                yes = [m for m in values if not m % prime_factor]
                a = sum(Q(weights[m], m) for m in no)
                b = sum(Q(weights[m], m) for m in yes)
                assert prime_factor*b <= 2*a
                assert a*a+prime_factor*b*b <= (a+b)**2
                stats["splits"] += bool(yes)
                if no:
                    finer[code] = no
                if yes:
                    finer[code*prime_factor] = yes
            cells = finer
        compatible = sum(code*sum(Q(weights[m], m) for m in values)**2
                         for code, values in cells.items())
        assert compatible <= mass**2
    cap = 4096
    root = isqrt(cap)
    norms = Counter(x*x+2*y*y for x in range(-root, root+1) for y in range(-root, root+1))
    total = Q(0)
    for n in range(1, cap+1):
        total += Q(norms[n], 2)
        if n >= 16:
            assert total >= Q(n, 4)
        for p in (2, 3, 5, 7, 11):
            if n*p*p <= cap:
                assert norms[n*p*p] <= 3*norms[n]
                stats["square bounds"] += 1
    assert all(stats.values())
    print("weighted witnesses", dict(stats))


def weight_bounds(cutoff, refined):
    r = 166096404
    h = 2*r+1
    x = Q(cutoff, 26*105250000)
    z = 27682000-(3*cutoff//4 if refined else cutoff)
    assert 110730965+5+cutoff+2*z < r
    assert r+32+2*z+3*cutoff//2-221461823 < -1000
    assert r+36+28560400+cutoff-221461823 < -1000
    assert Q("1.3504")*Q(".936") > Q("1.26")
    assert MAX_RATE*h*Q(".693148") < 33
    assert Q(314159, 100000)*Q(100000, 282843)*(1-Q(1, 2**15))**2 > Q("1.11")
    assert Q(4602886202985299+3982565, 2**56) < Q(".064")
    mass = (1-Q(3, 105250000))*Q(2*126, 100*99)*Q("1.11")*(cutoff-32)*Q(".693")
    diagonal = HIGH*Q(h, 2*r-1-cutoff)/(1-x)
    pair = Q(h*h, (2*r-1-cutoff)*z)/(1-3*x)*(1+Q("1.04")*Q(".000157"))+EPS
    return mass, diagonal, MAX_RATE**2*pair


def geometries(n, margin):
    """Positive shifts in a wide bin or two directions in a narrow one."""
    h_low = (43 << margin)//7200
    narrow = []
    for power in range(69, 86):
        for mantissa in range(16, 32):
            h = (mantissa << (power-4))//n
            for negative in (0, h//3, h//2):
                positive = h-negative
                if 144*positive > 2**margin:
                    continue
                bad = Q(72*(positive*(positive+1)//2+negative*(negative+1)),
                        h*(1 << margin))
                narrow.append((n*h, bad, (power, mantissa, negative)))
    return (n*h_low, Q(0), (0, 0, 0)), narrow


def weighted_test(entry, constants, traffic):
    size, loss, _ = entry
    mass, diagonal, joint = constants
    threshold = traffic/(mass*size)
    mean = LOW*(1-loss-EPS)
    if threshold >= mean:
        return Q(0)
    moment = diagonal/size+joint+EPS
    return (mean-threshold)**2/(moment-2*threshold*mean+threshold**2)-EPS


def grid():
    # Screen the finite choices cheaply, then verify selected lower bounds exactly.
    for traffic in (TRAFFIC, 2**67, 8*320_000_000_000*19_905_350):
        for refined in (False, True):
            for margin in range(60, 82):
                if (1 << margin)*LARGE < 72*2**69:
                    continue
                chosen = {}
                for n in (LARGE, MEDIUM, SMALL):
                    wide, narrow = geometries(n, margin)
                    best = Q(0)
                    selected = None
                    # Exact lower moments factor through the loss and inverse size.
                    candidates = [(float(LOW)*(1-float(bad)), 1/count, entry)
                                  for entry in narrow for count, bad, _ in (entry,)]
                    for c in range(1000000, 11000001, 500000):
                        if not candidates:
                            continue
                        constants = weight_bounds(c, refined)
                        unit = float(traffic/constants[0])
                        d, g = map(float, constants[1:])
                        peak = 0
                        pick = None
                        for mean, inv, entry in candidates:
                            cost = unit*inv
                            if cost >= mean:
                                continue
                            value = (mean-cost)**2/(d*inv+g-2*cost*mean+cost*cost)
                            if value > peak:
                                peak = value
                                pick = entry
                        if pick:
                            p = min(weighted_test(pick, constants, traffic),
                                    weighted_test(wide, constants, traffic))
                            if p > best:
                                best = p
                                selected = (c, pick[2])
                    chosen[n] = best, selected
                ceiling = stopped_ceiling({n: pair[0] for n, pair in chosen.items()})
                if margin == 63 and refined:
                    print("margin 63 control", traffic, float(ceiling))
                if ceiling < Q(1, 2):
                    print("weighted", traffic, refined, margin, float(ceiling),
                          [(float(prob), params) for prob, params in chosen.values()])
                    break


def physical():
    cover()
    fixed()
    assert 2**66 < TRAFFIC < 2**67
    for threshold in (TRAFFIC, 2**67):
        for margin in range(77, 89):
            results = {n: signed_credit(n, margin, threshold) for n in (LARGE, MEDIUM, SMALL)}
            heavy = {n: answer[0] for n, answer in results.items()}
            ceiling = stopped_ceiling(heavy)
            print("margin", margin, "bits", threshold, "heavy",
                  [round(float(p), 8) for p in heavy.values()], "ceiling", float(ceiling))
            if ceiling < Q(1, 2):
                print("passing offsets", [pair[1] for pair in results.values()])
                break


if __name__ == "__main__":
    miniatures()
    lines()
    boundaries()
    stopping()
    physical()
    little_weights()
    grid()
