"""Four real starts, guarded cyclic products and a conditional prime-pair sieve."""

from array import array
from collections import Counter
from decimal import Decimal as D, ROUND_CEILING, getcontext
from fractions import Fraction
from math import comb, factorial, gcd, isqrt, lcm, prod

from flint import fmpz

from prime_norm_window_bilateral import (
    ALPHA, ELL, LN2, LOSS, PI_UPPER, R, SMALL, WHEEL, YEAR,
    prime_sieve_constant, shift_code,
)
from prime_norm_window_quartets import A, N, select

getcontext().prec = 58
EPS = D("1e-6")
ORDER = 2**18-1
POLY = 0x40081


def primes_through(limit):
    flags = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            flags[p*p::p] = bytes((limit-p*p)//p+1)
    return [p for p in range(5, limit+1) if flags[p]]


def product_tree(factors):
    layer = [fmpz(prod(factors[i:i+64])) for i in range(0, len(factors), 64)]
    while len(layer) > 1:
        if len(layer) % 2:
            layer.append(fmpz(1))
        layer = [x*y for x, y in zip(layer[::2], layer[1::2])]
    return layer[0]


def old_height():
    theta = D(WHEEL)/2**ELL
    q = 3*theta/2**11
    m = q*(2*N-1)
    assert 96*N*q*q-D(2)**-80 > D("12.36")
    lower = (1+12*(m*m-q*q))*32/72
    upper = lower+theta/4+D(2)**-80
    assert int(lower) == int(upper) == 180201
    # The first four guards kill old levels 4,5,6,7 even before subdividing.
    assert all((16*h-s) % p == 0 and (16*h-s) % (p*p)
               for h, (p, s) in enumerate(((5, 9), (7, 3), (13, 135), (23, 365)), 4))
    # A separated nearest-neighbor stencil has a private last column per row.
    for top in (0, 1, 8, 19):
        for indices in ((0, 1), (0, 2), (2, 3), (0, 1, 2, 3)):
            for row, c in enumerate(range(-max(indices), top+1)):
                assert max(c+i for i in indices if c+i >= 0) == row
    print("old top/P", float(lower), float(upper))


def field():
    powers = array("I", [0])*ORDER
    logs = array("i", [-1])*(ORDER+1)
    value = 1
    for i in range(ORDER):
        assert value and logs[value] == -1
        powers[i], logs[value] = value, i
        value = shift_code(value, 1, POLY)
    assert value == 1 and ORDER-4*N == 3
    for i in range(N):
        for d in range(4):
            assert divmod(logs[powers[4*i+d]], 4) == (i, d)
    return powers, logs


def unary_terms(limit):
    radius = isqrt(limit)+1
    return ([f for x in range(-radius, radius+1) if (f := 2*x*x+x) < limit],
            [g for v in range(-radius, radius+1) if (g := 9*v*v-2*v) < limit])


def cyclic_product(left, right, period, powers, logs, wrap=True):
    def fold(values):
        row = [0]*period
        for value in values:
            high, low = divmod(value, period)
            row[low] ^= powers[high]
        return [(i, logs[x]) for i, x in enumerate(row) if x]

    out = [0]*period
    a, b = fold(left), fold(right)
    for i, u in a:
        for j, v in b:
            carry, index = divmod(i+j, period)
            out[index] ^= powers[u+v+carry*wrap]
    return out


def has_guard(number, inert):
    return any(number % p == 0 and number % (p*p) for p in inert)


def toy_products():
    powers, logs = field()
    stats = Counter()
    inert = [p for p in SMALL if p % 8 in (5, 7)]
    for period in (32, 64, 128, 256, 512, 1024):
        for top in range(3):
            clip = (top+4)*period
            left, right = unary_terms(clip)
            hits = Counter(x+y for x in left for y in right)
            twisted = cyclic_product(left, right, period, powers, logs)
            wrong = cyclic_product(left, right, period, powers, logs, False)
            direct = sum(1 << s for s, count in hits.items() if count % 2)
            cubic = direct
            for stride in (period, 2*period):
                cubic ^= cubic << stride
            folded = []
            for factor in range(1, 4):
                row = Counter()
                for u, count in hits.items():
                    row[u % (factor*period)] ^= count % 2
                folded.append(row)
            valid = []
            for t in range(top*period, (top+1)*period):
                all_levels = list(range(-top, top+8))
                live = [hits[t+d*period] % 2 for d in range(4)]
                raw = sum(live) % 2
                assert (cubic >> (t+3*period)) & 1 == raw
                bad = [d for d in all_levels if d not in range(4)
                       and not has_guard(72*(t+d*period)+17, inert)]
                stats["all"] += 1
                if bad:
                    stats["one missing error"] += len(bad) == 1 and folded[0][t % period] != raw
                    continue
                assert all(hits[t+d*period] == 0 for d in all_levels if d not in range(4))
                assert folded[0][t % period] == raw
                for factor in (2, 3):
                    assert folded[factor-1][t % (factor*period)] == live[0] ^ live[factor]
                valid.append((t, live))
                stats["guarded"] += 1
                stats["negative ranges"] += top > 0
                stats["wrong wrap"] += twisted[t % period] != wrong[t % period]
                stats["wrong sign"] += folded[0][-t % period] != raw
                for d in range(4):
                    label = 72*(t+d*period)+17
                    if fmpz(label).is_prime():
                        assert live[d]
                        stats["toy primes"] += 1
            # Compare the contracted word to the direct sum over marked sites.
            for width in (1, 3, 7):
                for start in range(0, len(valid)-width+1, width):
                    word = expected = total = 0
                    for i, (t, live) in enumerate(valid[start:start+width]):
                        carry, address = divmod(-t, period)
                        x = twisted[-address % period]
                        if x:
                            word ^= powers[(logs[x]+4*i+carry+int(address != 0)) % ORDER]
                        for d, marked in enumerate(live):
                            if marked:
                                expected ^= powers[4*i+d]
                                total += 1
                    assert expected == word
                    if total == 1:
                        i, d = divmod(logs[word], 4)
                        assert valid[start+i][1][d]
                    stats["empty" if not total else "singleton" if total == 1 else "multiple"] += 1
    assert all(stats[x] for x in ("empty", "singleton", "multiple", "wrong sign",
                                   "negative ranges", "wrong wrap", "one missing error"))
    print("toy products and errors", dict(stats), "codes", 4*N)


def selberg_control():
    cutoff, stride, gap = 177, 30, 210
    allowed = {}
    primes = primes_through(cutoff)
    for d in range(1, cutoff+1):
        if gcd(d, stride*gap) != 1:
            continue
        factors = [p for p in primes if d % p == 0]
        if prod(factors) == d:
            allowed[d] = factors
    w = {d: prod(p-2 for p in factors) for d, factors in allowed.items()}
    density = {d: Fraction(1, prod(p-1 for p in factors)) for d, factors in allowed.items()}
    normalizer = sum(Fraction(1, v) for v in w.values())
    weights = {}
    for d, factors in allowed.items():
        partial = sum(Fraction(1, w[m]) for m in allowed if m*d <= cutoff and gcd(m, d) == 1)
        weights[d] = (-1)**len(factors)*partial/(density[d]*w[d]*normalizer)
    assert weights[1] == 1 and all(abs(x) <= 1 for x in weights.values())
    for d, factors in allowed.items():
        row = sum(weights[m]*density[m] for m in weights if m % d == 0)
        assert row == Fraction((-1)**len(factors), w[d])/normalizer
    main = wrong = Fraction()
    for d, left in weights.items():
        for e, right in weights.items():
            main += left*right*density[d]*density[e]/density[gcd(d, e)]
            wrong += left*right/lcm(d, e)
    assert main == 1/normalizer and wrong != main
    labels = [17+stride*y for y in range(10, 1010) if fmpz(17+stride*y).is_prime()]
    seconds = [x+gap for x in labels]
    pair_count = sum(int(fmpz(x).is_prime()) for x in seconds)
    score = sum(sum(wt for d, wt in weights.items() if x % d == 0)**2 for x in seconds)
    counts = Counter(lcm(d, e) for d in weights for e in weights)
    for k in counts:
        counts[k] = sum(x % k == 0 for x in seconds)
    expanded = sum(u*v*counts[lcm(d, e)] for d, u in weights.items() for e, v in weights.items())
    assert expanded == score >= pair_count > 0 and any(len(f) > 1 for f in allowed.values())
    print("Selberg divisors, primes, pairs, upper", len(weights), len(labels), pair_count, float(score))


def original_guards():
    # For M=16 the old four prime assignments are exactly s=9,3,135,365.
    assigned = [(5, 9), (7, 3), (13, 135), (23, 365), (29, 59),
                (31, 133), (37, 39), (47, 144), (53, 171), (61, 128)]
    live = {0, 16, 32, 48}
    left = set(range(-15, 128))-live
    inert = [p for p in SMALL if p % 8 in (5, 7)]
    for p, s in assigned:
        assert all((s-i) % p for i in live)
        left = {h for h in left if (h-s) % p or (h-s) % (p*p) == 0}
    assert len(left) == 71
    extra = [p for p in inert if p > 128]
    assert len(extra) >= len(left)
    for p, h in zip(extra, sorted(left)):
        assert all((h-i) % p for i in live)
    ceiling = sum((256+p-1)//p-256//(p*p) for p in inert)
    assert ceiling == 250
    print("original guards, unused, 256-window max", len(assigned)+len(left),
          len(extra)-len(left), ceiling)


def broad_guards(primes):
    levels = [h for h in range(-3640, 3648) if h not in range(4)]
    inert = [p for p in primes if p > 4096 and p % 8 in (5, 7)]
    guards = inert[:len(levels)]
    assert len(guards) == len(levels) == 7284
    for p, h in zip(guards, levels):
        square = p*p
        step = 72*pow(2, 2*R-18, square)
        base = (p-h*step) % square
        c = (base-pow(2, 2*R, square)-1-3*pow(2, A, square))
        c = c*pow(18*pow(2, A, square), -1, square) % square
        actual = (pow(2, 2*R, square)+1+pow(2, A, square)*(3+18*c)) % square
        assert (actual+h*step) % square == p
        assert all((actual+d*step) % p for d in range(4))
        assert pow(p-2, (p-1)//2, p) == p-1
    print("physical inert assignments", len(guards), guards[0], guards[-1])
    return guards


def obstruction():
    # At most 2^24 distinct primes in a guard product below 2^(2r+4).
    maximum = 2*(2**22//6+1)+2+(2*R+4)//22
    assert maximum < 2**24
    log_cut = 31*LN2
    upper = D("1.782")*(log_cut+D(".5")/log_cut)/3
    upper *= (D(2**24)/(2**31-1)).exp()
    assert upper < 13
    remainder = D(13).ln()**8/factorial(8)
    error = sum(comb(2**24, i) for i in range(8))
    assert error < 2**156 and D(1)/13-remainder > D(1)/34
    assert 2**162//34-error > 4
    print("guard limit", maximum, float(upper), float(remainder), error.bit_length())

def balanced(size, decisions):
    capacities = [1]+[2**i for i in range(decisions)]
    assert len(capacities) <= size <= sum(capacities)
    groups = []
    for i, bound in enumerate(capacities):
        take = min(bound, size//(len(capacities)-i))
        groups.append(take)
        size -= take
    assert not size
    return tuple(reversed(groups))


def selection(mu, pair, count, decisions, false_ratio=ALPHA):
    groups = balanced(count, decisions)
    for i in range(4*count):
        assert select(1 << i, groups, 4) == i//4

    def credit(q):
        return 1-prod((1+(1-2*q)**m)/2 for m in groups)

    second = pair*mu**2
    good = (1-EPS)*mu-second
    upper = good+4*second/6
    assert 0 < good < upper < D(".5")
    s = 1-2*upper
    slope = sum(m*s**(m-1)*prod((1+s**n)/2 for j, n in enumerate(groups) if i != j)
                for i, m in enumerate(groups))
    margin = 4*slope-credit(good)/good
    assert margin > 0
    net = credit(good)-LOSS-false_ratio*count*mu-D(2)**-60-D(2)**-260
    return net, margin


def price(count, g, width, height):
    h = g-width
    slots = 4*N*count
    assert count*N*D(2)**(height-3*A) < D(2)**-60
    assert height-2*A < A and h > A
    low_excess = 147500
    upper_excess = isqrt(106*width)+1
    risk = count*N*((-D(2)*low_excess**2/h).exp()+5*(-D(2)*upper_excess**2/width).exp())
    assert risk < D(2)**-260
    small = h//2+low_excess+width//2+upper_excess+(height-1-A-g)
    squares = height-2
    primary = 1+squares*D(".0066899224")+small*D(".002")
    replay = primary+small*D(".001")
    time = YEAR-75*86400-4700*4*count-D(".0010003")*slots-1-primary-replay
    return (slots, count*((h+7)//8), small, float(primary), float(replay), float(time))


def gap_factor(endpoint, boost, height):
    delta = D(2)/endpoint**2+1/D(3*endpoint)
    limit = 40*LN2
    vmax = (D("1.782")*(limit+D(".5")/limit)/(3*boost)).ln()
    tail = D(height)/(40*(2**40-1))
    assert 0 < vmax+tail < D(4).ln()
    log_gap = 8*(N*delta+vmax)/(4*N-1)+tail
    return 1+3*log_gap/D(4).ln()


def constants(endpoint, boost, height, h):
    rho = 3/(height*LN2)
    correction = gap_factor(endpoint, boost, height)
    log_z = (h-R)//2-200
    assert R+32+2*log_z-h <= -368
    assert A+(2*R-A-5-h)+5+2*log_z < R
    assert D(2)**-368/(boost*rho)**2 < D(2)**-300
    conditional = D(height)**2/(2*R*log_z)*correction+D(2)**-300
    root = prime_sieve_constant(h, rho)*correction
    return 4*N*boost*rho, root, conditional


def mixed_control():
    small = (5, 7, 11)
    modulus = prod(small)
    step = 72*32
    residues = [[y for y in range(p) if all((17+18*y+d*step) % p for d in range(4))]
                for p in small]
    assert [len(row) for row in residues] == [p-4 for p in small]
    classes = prod(map(len, residues))
    sampled = set()
    for i in range(classes):
        y = 0
        for p, row in zip(small, residues):
            i, digit = divmod(i, p-4)
            base = modulus//p
            y += row[digit]*base*pow(base, -1, p)
        sampled.add(y % modulus)
    exact = {y for y in range(modulus)
             if all(gcd(17+18*y+d*step, modulus) == 1 for d in range(4))}
    assert sampled == exact and len(exact) == classes
    word_size = 2**(modulus.bit_length()+2)
    reduced = Counter(x % classes for x in range(word_size-word_size % classes))
    assert len(set(reduced.values())) == 1
    # Select the first form among units, then multiply an even majorant by
    # the squared divisor weight (3-2[13 divides the other form])^2.
    upper = actual = raw = 0
    for y in range(modulus*13):
        first = 17+18*y
        if gcd(first, modulus*13) != 1:
            continue
        violations = sum(any((first+d*step) % p == 0 for d in range(1, 4)) for p in small)
        square = (3-2*int((first+step) % 13 == 0))**2
        raw += square
        upper += (1-violations+comb(violations, 2))*square
        actual += (y % modulus in exact)*square
    factors = [Fraction(3, p-1) for p in small]
    second = 1-sum(factors)+sum(a*b for i, a in enumerate(factors) for b in factors[:i])
    assert upper == raw*second > actual == raw*prod(1-x for x in factors)
    assert raw == prod(p-1 for p in small)*(11*9+1)
    print("restricted starts, exact and majorized square", classes, actual, upper)


def mixed_wheel(guard_bits):
    mixed_control()
    g, height = 2*R-A-20, 2*R+1
    width = 2*guard_bits+1
    w = g-width
    assert guard_bits < 120000 and w-49_000_000 > R+6_000_000
    assert 2*(A+49_000_000+guard_bits+19)+5 < 2*R-100
    boost_low = 1/(3*D(".03240017180909"))
    boost_high = 1/(3*D(".03240017066179"))
    assert boost_high < 11 and D(11)**-8 > D(2)**-28
    assert D(15)/4*D(11).ln() < 9 and D(9)**128/factorial(128) < D(2)**-270
    assert (1+3*2**25)**128 < 2**3456
    log_z = (w-R)//2-2000
    assert A+5+2*guard_bits+2*log_z+3200 < R
    assert R+32+3456+2*log_z-w <= -512
    mu = 4*N*boost_high*3/(height*LN2)
    assert (1-EPS/2)*boost_high < boost_low and (1-EPS)*mu/(4*N) > D(2)**-23
    correction = gap_factor(2**25, boost_low, height)
    raw_pair = D(height)**2/(2*R*log_z)*correction+D(2)**-200
    pair = raw_pair.quantize(D(".001"), rounding=ROUND_CEILING)
    residual_false = D(height)/(2*R-120)/2**25+(D(2)**-60+D(2)**-128)*2**23
    assert residual_false < D(2)**-23
    print("TF25 guard bits, w, level, supply", guard_bits, w, log_z, w-51)
    print("TF25 mean, pair, false", float(mu), float(raw_pair), float(residual_false))
    low, high = 155000, 5700
    tail = 38*N*2**28*(2*(-D(2)*low**2/w).exp()+9*(-D(2)*high**2/width).exp())
    assert tail < D(2)**-260 and 38*N*D(2)**(height-3*A)+38*D(2)**-86 < D(2)**-60
    products = w//2+low+width//2+high+20
    primary = 1+(height-2)*D(".0066899224")+products*D(".002")
    replay = primary+products*D(".001")
    print("TF25 products, powers, digit log loss", products, float(primary), float(replay),
          float(tail.ln()/LN2))
    for depth, count in ((6, 37), (7, 36)):
        for size in (count-1, count):
            net, margin = selection(mu, pair, size, depth, D(2)**-23)
            assert (net > D(".5")) == (size == count)
            print("TF25", pair, size, balanced(size, depth), float(net), float(margin))
        slots = 4*count*N
        available = YEAR-75*86400-4*count*4700-D(".0010003")*slots-1-primary-replay
        print("TF25 slots, input bytes, seconds", slots, count*((w+1+86+7)//8), float(available))


def physical():
    primes = primes_through(2**21)
    assert [p for p in primes if p <= 1024] == SMALL
    guards = broad_guards(primes)
    guard_product = product_tree(guards)
    mixed_wheel(guard_product.bit_length())
    alpha = PI_UPPER**2/9*prod(1-1/D(p*p) for p in SMALL)-1
    false = alpha*3/((2*R-120)*LN2)+D(2)**-128*(1+60*LN2)+D(2)**-60+D(2)**-159
    assert false*(2*R+4)*LN2/3 < ALPHA
    assert A % 6 == 5 and (pow(2, 2*R, 72)+3*pow(2, A, 72)+1) % 72 == 17
    assert D(2**18)/72+D(1)/16+D(2)**-80 < 3641
    for power in (10, 18, 19, 20, 21):
        endpoint = 2**power
        small = [p for p in primes if p <= endpoint]
        wheel = product_tree(small)
        ell = wheel.bit_length()
        boost = prod(D(p)/(p-1) for p in small)
        narrow = power > 10
        g = 2*R-A-(20 if narrow else 5)
        height = 2*R+(1 if narrow else 4)
        assert 2*(A+2*ell+19)+5 < 2*R-100
        print("wheel", power, ell, "boost", float(boost))
        widths = [2*ell]
        if narrow:
            widths.append((wheel*guard_product).bit_length())
        for width in widths:
            h = g-width
            assert h-R > 2**25 and 2*R+4 < 2*R*(1+EPS/2)
            mu, root, conditional = constants(endpoint, boost, height, h)
            supply = h+int(((1-EPS)*mu/(4*N)).ln()//LN2)-1
            print("  width, h, supply, mean, pair factors", width, h, supply,
                  float(mu), float(root), float(conditional))
            if not narrow:
                assert root < D("18.05")
                for count in (71, 72):
                    net, margin = selection(mu, D("18.05"), count, 7)
                    assert (net > D(".5")) == (count == 72)
                    print("  old", count, balanced(count, 7), float(net), float(margin))
                print("  old price", price(72, g, width, height))
                continue
            for method, actual in (("two-root", root), ("prime-first", conditional)):
                pair = actual.quantize(D(".001"), rounding=ROUND_CEILING)
                for decisions in ((6,) if method == "two-root" else (6, 7)):
                    for count in range(35, 65):
                        net, margin = selection(mu, pair, count, decisions)
                        if net > D(".5"):
                            break
                    assert 35 < count <= 64 and net > D(".5")
                    previous, _ = selection(mu, pair, count-1, decisions)
                    assert previous < D(".5")
                    print(" ", method, pair, count, balanced(count, decisions),
                          float(previous), float(net), float(margin))
                    if power in (18, 20, 21) and decisions == 6:
                        print("  price", price(count, g, width, height))


if __name__ == "__main__":
    old_height()
    toy_products()
    selberg_control()
    original_guards()
    obstruction()
    physical()

