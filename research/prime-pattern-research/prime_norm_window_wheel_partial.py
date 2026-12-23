"""Upper bounds on success before a partial norm reader touches a live hit."""

from collections import Counter, defaultdict
from decimal import Decimal as D
from fractions import Fraction as Q
from itertools import product
from math import ceil, gcd, isqrt, prod

import prime_norm_window_wheel_buchstab as draw
import prime_norm_window_wheel_concurrent as joint
import prime_norm_window_wheel_disclosure as disclosure
import prime_norm_window_wheel_offsetmask as offset
import prime_norm_window_wheel_repack as repack


HALF = D(".5")
LOG2 = D(2).ln()
ROWS = ((35, 34, 115372), (32, 36, 115728))
DEPTHS = (1, 2, 3, 7, 8)


def calendar(g, b):
    """Charge the matched independent control, including all raw positions."""
    n = g*(draw.caps.N//g)
    if g == 35:
        free, tape = repack.price(g, 1, True)
        sieve = repack.early(g, b)
    else:
        free, tape = draw.calendar(g, 1, False)
        tape += 16*n
        packed = 8*n+(n+7)//8+3*g
        free -= D(tape)/10**9 + D(tape+packed)/repack.TRANSPORT
        free -= 2*n*repack.PER_RANK
        jobs = (repack.visits(b)[1]+65535)//65536
        step = (2*g+1)*D(".000009622")+g*D(".000001")
        sieve = g + jobs*(D("8.015529")+65536*step+D(tape)/repack.TRANSPORT)
    print("cash", g, "tape", tape, "sieve", f"{sieve:.6f}", "remaining", f"{free-sieve:.6f}")
    return free-sieve


def history_error(length, b):
    # Seven valuation digits suffice even for the original, unanchored box.
    terms = (12*length+4)//5
    mass = length*((D(b)/25).ln()+D(".02"))
    relative_bits = 7*b*terms + 2-draw.SLOPE_BITS
    assert relative_bits + 2*mass/LOG2 < -50010
    assert 2 + terms*(2*D(1).exp()*mass/terms).ln()/LOG2 < -50010
    assert 2*length <= 2**19 and 23-7*25-2 < -150
    assert draw.V_BITS-draw.caps.R > 6_000_000
    print("CRT", length, terms, 7*b*terms, "relative log2", relative_bits)


def upper_rate(k):
    if k == 0:
        return draw.caps.PU
    if k == 1:
        return draw.caps.OU
    return joint.density(joint.FORMS[:k])[1]


def packed_chance(visits, cap, rate):
    whole, rest = divmod(visits, cap)
    if cap*rate >= 1 and whole:
        return 1
    return 1-(1-cap*rate)**whole*max(0, 1-rest*rate)


def crossing(maximum, ceiling):
    lo, hi = 0, maximum
    assert ceiling(lo) < HALF <= ceiling(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if ceiling(mid) >= HALF:
            hi = mid
        else:
            lo = mid
    assert ceiling(lo) < HALF <= ceiling(hi)
    return hi, ceiling(lo), ceiling(hi)


def history_only(g, b, cap, cash):
    length = draw.caps.N//g
    history_error(length, b)
    survival = repack.survival(b)[0]
    print("survival", f"{survival:.12f}", "per full rank", f"{cash/(g*cap):.9f}")
    for k in (*DEPTHS, 0):
        rate = (1+D(2)**-61)*upper_rate(k)/survival
        error = D(2)**-145
        if k == 0:
            error += D(2)**(23-b)+D(2)**-1024

        def ceiling(n):
            # One proof guess can be outside the addressed supports.
            return packed_chance(n, cap, rate)+rate+error

        count, prior, after = crossing(g*cap, ceiling)
        union = ceil((HALF-error)/rate)-1
        assert count >= union
        if k in (7, 8):
            assert 2*count > g*cap
        if k == 0:
            assert 10*count > 9*g*cap
        print("history", g, k, "union", union, "packed", count,
              f"{prior:.12f}", f"{after:.12f}", "fraction", f"{D(count)/(g*cap):.8f}",
              "sec", f"{cash/count:.6f}", "rate", f"{rate:.14g}")


def split_penalty(k, degree):
    """Lower bound on the product over completely split primes in the later band."""
    y = 68*LOG2
    alpha = D(1)/2**k
    rho = joint.density(joint.FORMS[:k])[2]
    a = (1+alpha)/(8*joint.PI)
    b = (1+alpha)*(1/(4*joint.PI)+6/y)+(1/(2*joint.PI)+3/y)*rho
    tail = (3*(a*y+b)+4*a)/2**34
    assert 2*tail+D(2)**-67 < D("1e-6")
    inverse = D("1.782")*degree*(1+1/(2*(degree*LOG2)**2))
    lower = D("1.781")*68*(1-1/(2*y*y))
    return (-alpha*(inverse/lower).ln()-D("1e-6")).exp()


def disclosed(g, cap, cash):
    for exposed in (0, 100_000_000, 130_000_000):
        degree = (draw.V_BITS-disclosure.support(g, 68)-exposed)//2
        if degree < 68:
            print("outside support", g, exposed)
            continue
        assert 68 <= degree <= 2**27
        keep = 1-D(draw.V_BITS)/(68*2**68)
        denominator = D("1.782")*68*(1+1/(2*(68*LOG2)**2))
        base = degree*keep/denominator
        allowed, check = disclosure.price(g, 68, degree)
        assert 0 <= allowed-exposed <= 1 and check == 8/base+D(2)**-52
        for k in DEPTHS:
            diagonal = base*split_penalty(k, degree)
            assert diagonal > 1
            count, prior, after = crossing(g*cap, lambda n: (n+1)/diagonal+D(2)**-43)
            if k == 7 and g == 32 and not exposed:
                assert count > 100_000
            print("disclosure", g, exposed, degree, k, count,
                  f"{prior:.12f}", f"{after:.12f}", f"{cash/count:.6f}")


def stream(g, b, cap, cash, shared=False):
    length = draw.caps.N//g
    if g == 35:
        pair = length*(length-1)*draw.PADDING*draw.caps.PU**2/2
        loss = draw.caps.ERRORS+draw.caps.PAD+draw.EXTRA+D(2)**-105
        loss += length*g*repack.repeat(b, "norm")

        def net(k):
            mu = length*(draw.caps.PL-D(2)**-60)*repack.inclusion(length, k, b)
            return 1-(1-max(0, mu-pair))**g-loss

        assert repack.least_cap(g, b) == cap
    else:
        _, pad, rate = offset.geometry(g, b)[4]
        assert pad == 182495
        a, d, x, y, loss, extra = offset.coefficients(g, b, pad, rate, False, False)
        assert not extra and offset.net(g, cap, (a, d, x, y, loss, 0)) > HALF
        if shared:
            cash = offset.cost(g, b, False, False)[0]
        else:
            y = D(0)

        def net(k):
            if not k:
                return -loss
            return offset.net(g, k, (a, d/2, x, y, loss, 0))

    new_cap, prior, after = crossing(cap, net)
    total = g*new_cap
    service = total*D(".000001")+D(g*((new_cap+7)//8))/repack.TRANSPORT
    control_rate = cash/(g*cap)
    saving = cash-total*control_rate-service
    assert new_cap < cap and saving > 0
    year = draw.caps.YEAR
    print("stream", g, "shared" if shared else "independent", new_cap, total,
          f"{prior:.12f}", f"{after:.12f}", "s", f"{service:.8f}",
          "allow", f"{(cash-service)/total:.9f}", "saved", f"{saving:.6f}",
          f"{100*saving/year:.6f}%", f"{year/(year-saving):.9f}x")


def primes_through(limit):
    table = bytearray([1])*(limit+1)
    table[:2] = bytes(2)
    for p in range(2, isqrt(limit)+1):
        if table[p]:
            table[p*p::p] = bytes((limit-p*p)//p+1)
    return table


def represented(d, n):
    # Test a square after fixing the second coordinate in the actual form.
    for y in range(isqrt(4*n//d)+1):
        unscaled = 4*n-d*y*y
        x = isqrt(unscaled)
        if x*x == unscaled and (x-d*y) % 2 == 0:
            return True
    return False


def anchor_controls():
    period, size = 55, 4
    prime = primes_through(449+504*2*period)
    controls = Counter()
    for start in (0, period):
        labels = [449+504*(start+i) for i in range(period)]
        live = [gcd(n, period) == 1 for n in labels]
        types = [[represented(d, n) for d in joint.FORMS[:3]] for n in labels]
        for n, marks in zip(labels, types):
            assert not prime[n] or all(marks)
            sites = sum(isqrt(n-2*y*y)**2 == n-2*y*y for y in range(1, isqrt(n//2)+1))
            assert bool(sites) == marks[0]
            if sites % 2 != prime[n]:
                assert any(n % (p*p) == 0 for p in range(2, isqrt(n)+1) if prime[p])
                controls["odd composite"] += 1
            controls["stream bits"] += 1
        supports = [[all(marks[:k]) for marks in types] for k in (1, 2, 3)]
        supports.append([prime[n] for n in labels])
        controls["live labels"] += sum(live)
        controls["live primes"] += sum(p and s for p, s in zip(supports[-1], live))
        # Histories include all simultaneous hits at 5 and 11 on each rank.
        for disclose_slope in (False, True):
            hist = defaultdict(Counter)
            for v, t in product(range(period), repeat=2):
                line = [(v+i*(1+2*t)) % period for i in range(size)]
                record = tuple(gcd(labels[y], period) for y in line)
                key = (record, t if disclose_slope else None)
                hist[key].update(enumerate(line))
            for (record, _), counts in hist.items():
                for i, value in enumerate(record):
                    if value != 1:
                        continue
                    total = sum(counts[i, y] for y in range(period))
                    for support in supports:
                        hits = sum(counts[i, y] for y in range(period) if support[y])
                        mass = sum(h and s for h, s in zip(support, live))
                        equal = hits*sum(live) == mass*total
                        if disclose_slope:
                            controls["slope failures"] += not equal
                        else:
                            assert equal
                            controls["posterior identities"] += 1
    assert controls["slope failures"] > 0
    print("anchor controls", dict(controls))


def adaptive_controls():
    # Each panel has at most one hit, at each of three ranks with probability 1/5.
    scenarios = []
    for i, j in product(range(5), repeat=2):
        scenarios.append((1 << i if i < 3 else 0) | (8 << j if j < 3 else 0))
    controls = Counter()
    for first, second in product(range(1, 64), repeat=2):
        last = (first+second) % 6
        blank = first | second | (1 << last)
        sizes = [(blank & side).bit_count() for side in (7, 56)]
        success = touched = 0
        for sites in scenarios:
            parity = (sites & first).bit_count() % 2
            more = (first ^ 63) if parity else second
            answer = bool(more & sites)
            guess = (last+parity+int(answer)) % 6
            win = bool(sites & (1 << guess))
            assert not win or sites & blank
            success += win
            touched += bool(sites & blank)
            controls["cancellations"] += bool(first & sites) and not parity
        assert success <= touched == 25-prod(5-size for size in sizes)
        assert Q(touched, 25) <= packed_chance(sum(sizes), 3, Q(1, 5))
        controls["trees"] += 1
    for sizes in product(range(4), repeat=4):
        chance = 1-prod(1-Q(n, 5) for n in sizes)
        assert chance <= packed_chance(sum(sizes), 3, Q(1, 5))
        controls["allocations"] += 1
    # A miss that reveals the hidden hit can use one query and one guess.
    leaky = sum(i == 0 or i in (1, 2) for i in range(5))
    assert Q(leaky, 5) > packed_chance(2, 3, Q(1, 5))
    # Disjoint hits between panels break the product at equal marginals.
    assert Q(2, 5) > 1-(1-Q(1, 5))**2 and controls["cancellations"]
    for flags in product((0, 1), repeat=8):
        first = next((j for j, bit in enumerate(flags) if bit), None)
        assert (first is None) == (sum(flags) == 0)
        if first is not None:
            assert flags[first] and not any(flags[:first])
        total = sum(flags)
        assert bool(total) >= total-total*(total-1)//2
        controls["even nonempty"] += sum(flags) > 0 and sum(flags) % 2 == 0
    for a, b, g in product(range(5), range(5), (2, 4, 8)):
        if a+b == 0:
            continue
        left, right = Q(a, 4), Q(b, 4)
        mean = (left+right)/2
        t = (left**2+right**2)/(2*mean)
        exact = 1-((1-left)**g+(1-right)**g)/2
        assert mean*sum((1-t)**j for j in range(g)) <= exact
        controls["false independence"] += 1-(1-mean)**g > exact
        controls["mixtures"] += 1
    assert controls["even nonempty"] and controls["false independence"]
    print("adaptive controls", dict(controls))


def harmonic_controls():
    controls = Counter()
    primes = [p for p, flag in enumerate(primes_through(128)) if flag]
    for limit in (8, 16, 32, 64, 128):
        for k in (1, 2):
            later = [p for p in primes if 3 < p <= limit]
            bad = [p for p in later if any(joint.chi(d, p) < 0 for d in joint.FORMS[:k])]
            terms = {1: Q(1)}
            for p in bad:
                terms.update({d*p: value/(p-1) for d, value in terms.items() if d*p <= limit})
            harmonic = sum(Q(1, n) for n in range(1, limit+1))
            excluded = prod(1-Q(1, p) for p in primes if p <= limit and p not in bad)
            assert sum(terms.values()) >= harmonic*excluded
            controls["harmonic"] += 1
    # At discriminant -19 all primes in (3,11] split, so the diagonal
    # is one. Dropping their Euler factors gives a false lower bound.
    assert all(joint.chi(19, p) == 1 for p in (5, 7, 11))
    assert sum(Q(1, n) for n in range(1, 12))*Q(1, 3) > 1
    assert represented(8, 25) and joint.chi(8, 5) == -1
    local = (5, 7, 11)
    for limit in (8, 16, 32, 64, 128):
        sets = [tuple(p for p, use in zip(local, bits) if use)
                for bits in product((0, 1), repeat=3)]
        sets = [s for s in sets if prod(s) <= limit]
        diagonal = sum(prod(Q(1, p-1) for p in group) for group in sets)
        total = 0
        for n in range(prod(local)):
            values = {p: Q(1, p-1) if n % p else -1 for p in local}
            kernel = sum(prod(values[p] for p in group) for group in sets)
            if gcd(n, prod(local)) == 1:
                assert kernel == diagonal
            total += kernel**2
            controls["local squares"] += 1
        assert total == diagonal*prod(local)
    print("harmonic controls", dict(controls))


if __name__ == "__main__":
    anchor_controls()
    adaptive_controls()
    harmonic_controls()
    for panels, bits, cap in ROWS:
        money = calendar(panels, bits)
        history_only(panels, bits, cap, money)
        disclosed(panels, cap, money)
        stream(panels, bits, cap, money)
        if panels == 32:
            stream(panels, bits, cap, money, shared=True)
