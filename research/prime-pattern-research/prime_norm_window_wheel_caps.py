"""Short-interval occupancy and output caps for the unwrapped two-band draw."""

from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, isqrt, log, sin


getcontext().prec = 65
R = 166096404
LENGTH = 2**19
N = 16*LENGTH
YEAR = D(31557600)
BASE = 75*86400+1+2*(1+332192807*D(".0066899224"))+107427787*D(".005")
CHARGED = BASE+9400+N*D(".0010003")
P0 = D(13404079617)/10**17
P1 = D(13404080092)/10**17
PL, PU = P0*(1-D("1e-6")), P1*(1+D("1e-6"))
OL, OU = D(".00041311427"), D(".00041311433")
DELTA1, DELTA2 = D("1.402e-10"), D(".000016741")
ERRORS = D(".002002")+N*P1/2**23+D(2)**-59+D(2)**-259
PAD = D("1e-32")


def contour():
    assert 2*R < 2**30
    assert 110730965+4+48402916+R+127-2*R > -7000000
    assert 110730965+4+48402916-6 > 159000000
    assert 7100000+1 < 2**23
    assert 2**15+32*(1+7100004)**.5+1024 < 2**18
    assert 2**-126*2**15*2**45 < 2**-60
    assert 2063689+7100000+20 < 159000000
    lo = D("3.1415926535897932384626433832795028")
    hi = lo+D("1e-33")
    scale = (2*R+1)*D(2).ln()
    logx = 2*R*D(2).ln()
    lower = 2*(P0*scale*D(".9999847023903")/(hi*(logx+34))).sqrt()-D(2)**-59
    upper = 2*(P1*scale*D(".9999847024339")*(D(1)/2**25).exp()/(lo*logx)).sqrt()+D(2)**-59
    assert OL < lower < upper < OU
    print("occupancy", lower, upper)
    q = D(2)**61
    primes = 2*q/(2*q).ln()-D("1.25506")*q/q.ln()
    weight = D("1.00001")*((R+128+62)//61)/primes
    assert 2*weight+5/q < DELTA1 and 2*weight.sqrt()+5/q < DELTA2


def sensitivity(low, high):
    enlarged = high*(1+D(2)**-91)
    return high-low+DELTA2*enlarged.sqrt(), enlarged*(high+DELTA1)


PRIME_DEV, PRIME_PAIR = sensitivity(PL, PU)
OCC_DEV, OCC_PAIR = sensitivity(OL, OU)


def tangent(g, length):
    x = length*PL
    y = 1-(1-x)**g
    slope = g*(1-x)**(g-1)
    variance = (length*PRIME_DEV)**2
    pair = length*(length-1)*PRIME_PAIR
    best = None
    for alpha in range(max(2, comb(g, 2)), 513):
        constant = alpha*x*x-y+slope*x
        if constant <= 0:
            continue
        beta = (slope+2*alpha*x)/2-(alpha*constant).sqrt()+D("1e-35")
        score = y-alpha*variance-beta*pair
        if best is None or score > best[0]:
            best = score, alpha, beta
    score, alpha, beta = best
    assert beta > 0
    assert (slope+2*alpha*x-2*beta)**2 < 4*alpha*(alpha*x*x-y+slope*x)
    assert y+slope*(1-x)-alpha*(1-x)**2 < 0 and slope-2*alpha*(1-x) < 0
    return score, alpha, beta


def extra(g, prefix):
    x = LENGTH*PL
    mixed = prefix*PL*LENGTH*(PU-PL)+LENGTH*prefix*PRIME_DEV**2
    return ((1-x)**g*prefix*PL - g*(1-x)**(g-1)*mixed
            - prefix*(prefix-1)*PRIME_PAIR/2)


def moments(lengths):
    n = sum(lengths)
    within = sum(z*(z-1) for z in lengths)
    cross = n*(n-1)-within
    variance = n*OU + within*(OCC_PAIR-OL**2)+cross*(OU**2+OCC_DEV**2-OL**2)
    return n*OU, variance


def risk(cap, mean, var, keys):
    if not keys:
        return var/(var+(cap+1-mean)**2)
    lo, hi = D(0), 2*(mean+cap)
    for _ in range(95):
        t = (lo+hi)/2
        if 2*(mean+t)**2 < cap*(2*mean+3*t+var/t):
            lo = t
        else:
            hi = t
    return var/(3*lo**2+2*mean*lo+var)


def price(lengths, gross, keys):
    n = sum(lengths)
    mean, var = moments(lengths)
    net = gross-ERRORS-PAD-keys*D(comb(n, 2))/2**128
    room = net-D(".50")
    if room <= 0:
        return None
    shock = var*(1/room-1)
    if keys:
        t = shock/((mean**2+3*shock).sqrt()+mean)
        a, b = mean-var/t, mean+t
        cap = int(2*b*b/(3*b-a))+1
    else:
        cap = int(mean+shock.sqrt())
    calls = 2*cap+len(lengths)
    return dict(n=n, g=len(lengths), sizes=(lengths[0], lengths[-1]),
                mean=mean, variance=var, net=net, cap=cap, sites=2*cap,
                calls=calls, time=(YEAR-CHARGED)/calls,
                tape=20793859+keys*16*n, priority=keys)


def verify(name, result):
    m, v, cap, keys = (result[key] for key in ("mean", "variance", "cap", "priority"))
    assert result["net"]-risk(cap-1, m, v, keys) < D(".5")
    result["post"] = result["net"]-risk(cap, m, v, keys)
    assert result["post"] >= D(".5")
    print(name, {k: round(x, 12) if isinstance(x, D) else x for k, x in result.items()})


def calendar():
    print("charged, remaining, per rank", CHARGED, YEAR-CHARGED, (YEAR-CHARGED)/N)
    room = D(".51069252")-D(".50")
    print("Markov caps, two-return vs full", int((2*OU-PL)*N/room)+1,
          int(D("8388479.67472")/room)+1)
    for keys in (False, True):
        verify("two-arm control", price([LENGTH]*16, D(".51069252")+ERRORS, keys))
    best = {}

    def consider(name, lengths, gross, params):
        for keys in (False, True):
            row = price(lengths, gross, keys)
            if not row:
                continue
            row["alpha"], row["beta"] = params
            if len(lengths) == 16 and sum(lengths) == N:
                verify("full", row)
            for label in (name, "integer" if min(lengths) == LENGTH else None):
                if label and ((label, keys) not in best or row["calls"] < best[label, keys]["calls"]):
                    best[label, keys] = row

    for g in range(1, 17):
        gross, *params = tangent(g, LENGTH)
        for prefix in range(0, LENGTH if g < 16 else 1, 8192):
            lengths = [LENGTH]*g+([prefix] if prefix else [])
            consider("partial", lengths, gross+extra(g, prefix), params)
    for length in range(4096, LENGTH, 4096):
        gross, *params = tangent(16, length)
        consider("balanced", [length]*16, gross, params)
    for (name, _), row in best.items():
        verify(name, row)
    for keys in (False, True):
        winner = min((row for row in best.values() if row["priority"] == keys),
                     key=lambda row: row["calls"])
        old = CHARGED+784518493
        new = CHARGED+winner["calls"]
        print("one-second sensitivity", keys, old/YEAR, new/YEAR, old/new, 100*(1-new/old))
        c, n, g = (winner[k] for k in ("cap", "n", "g"))
        if not keys:
            depth = (winner["sizes"][0]-1).bit_length()
            tree = g+c+2*sum(min(c, g*2**j) for j in range(depth))
            print("direct, tree calls and allowances", n+c, (YEAR-CHARGED)/(n+c),
                  tree, (YEAR-CHARGED)/tree)
        print("Markov on matched prefix", int(n*D(".9999847024340")/
                                                 (winner["net"]-D(".5")))+1)


def character_controls(stats):
    for modulus in (8, 12, 24):
        units = [a for a in range(1, modulus) if gcd(a, modulus) == 1]
        rows = []
        for values in product((-1, 1), repeat=len(units)):
            row = dict(zip(units, values))
            if all(row[i*j % modulus] == row[i]*row[j] for i, j in product(units, repeat=2)):
                rows.append(row)
        assert len(rows) == len(units)
        for height in (1, 4, 16):
            s = .51+1.5j*height
            k = 8*height
            terms = {a: sum((a+modulus*j)**(-s) for j in range(k+1)) for a in units}
            squares = [abs(sum(row[a]*terms[a] for a in units))**2 for row in rows]
            assert abs(sum(squares)/len(rows)-sum(abs(x)**2 for x in terms.values())) < 1e-10
            for a in units:
                u = a/modulus
                tail = sum((j+u)**(-s)-j**(-s) for j in range(k+1, 16*k+1))
                assert abs(tail) < 1024/k**.5
                values = [j+u for j in range(1, k+1)]
                total = sum(x**-1.02 for x in values)
                for j, x in enumerate(values):
                    for y in values[:j]:
                        z = height*log(x/y)
                        total += 2*(x*y)**(-.51)*(sin(2*z)-sin(z))/z
                assert 0 < total < 1024*(1+log(k))
                stats["height blocks"] += 1


def signed_controls(stats):
    counts = Counter(2*x*x+x+9*z*z-2*z for x, z in product(range(-101, 102), repeat=2))
    positive = Counter(2*x*x+x+9*z*z-2*z for x, z in product(range(102), repeat=2))
    chi = (0, 1, 0, 1, 0, -1, 0, -1)
    for t in range(12000):
        label = 72*t+17
        rho = sum(chi[d % 8]+chi[label//d % 8] for d in range(1, isqrt(label)+1)
                  if label % d == 0)
        assert 2*counts[t] == rho
        stats["wrong sign"] += positive[t] != counts[t]
        stats["additional sites"] += max(0, counts[t]-2)
        stats["false first"] += counts[t] > 1
    for v, w, off in product(range(16), (3, 5, 13), range(8)):
        tape = [counts[v+off+i*w] for i in range(16)]
        truth = next((i for i, count in enumerate(tape) if count == 1), None)
        cursor = calls = 0
        found = None
        while cursor < len(tape):
            first = next((i for i in range(cursor, len(tape)) if tape[i]), None)
            calls += 1
            if first is None:
                break
            calls += 1
            if tape[first] == 1:
                found = first
                break
            cursor = first+1
        assert found == truth and calls <= 2*sum(bool(a) for a in tape)+1
        stats["scans"] += 1


def law_controls(stats):
    anchors = {}
    for g, length in ((2, LENGTH), (7, LENGTH), (10, LENGTH),
                      (16, LENGTH), (16, 335872), (16, 352256)):
        _, alpha, beta = tangent(g, length)
        x = length*PL
        anchors[g, length] = (x, 1-(1-x)**g, g*(1-x)**(g-1), alpha, beta)
    for length in range(1, 10):
        for one, two in product(range(length+1), repeat=2):
            if one+two > length:
                continue
            p0 = F(length-one-two, length)
            m, u = F(one+2*two, length), F(2*two, length)
            for (g, _), (x, y, slope, alpha, beta) in anchors.items():
                assert 1-p0**g >= 1-(1-min(1, max(0, m-u/2)))**g
                delta = D(one+2*two)/length-x
                bound = y+slope*delta-alpha*delta**2-beta*(D(2*two)/length)
                actual = 1-(D(length-one-two)/length)**g
                assert actual >= bound
                stats["panel laws"] += 1
    for a, b in product(((0, 1), (1, 3), (0, 4), (2, 2)), repeat=2):
        totals = [x+y for row in (a, b) for x, y in product(row, repeat=2)]
        mean = F(sum(totals), len(totals))
        variance = sum((x-mean)**2 for x in totals)/len(totals)
        panel = [F(sum(row), 2) for row in (a, b)]
        cross = (panel[0]**2+panel[1]**2)/2
        second = F(sum(x*(x-1) for row in (a, b) for x in row), 4)
        assert variance == mean+2*second+2*cross-mean**2
        stats["lost dependence"] += cross > (mean/2)**2
        good = [n for n in totals if n % 2]
        stats["conditional cost"] += bool(good and F(sum(good), len(good)) != mean)
        stats["mixtures"] += 1
    for mu, offset, var in product((5, 10), (1, 3, 4), (1, 3, 10)):
        a, b = mu-F(var, offset), F(mu+offset)
        cap = 2*b*b/(3*b-a)
        coeff = (1-cap/b)/(b-a)**2
        for count in range(1, 64):
            assert max(0, 1-cap/count) <= coeff*max(0, count-a)**2
            stats["priority bounds"] += 1


if __name__ == "__main__":
    stats = Counter()
    character_controls(stats)
    signed_controls(stats)
    law_controls(stats)
    print(dict(stats))
    assert all(stats[key] for key in ("wrong sign", "additional sites",
                                      "lost dependence", "conditional cost"))
    contour()
    calendar()
