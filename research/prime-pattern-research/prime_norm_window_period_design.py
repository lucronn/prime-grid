"""Shorter dyadic periods for a one-level, prime-first conditional sampler."""

from array import array
from collections import Counter
from fractions import Fraction as F
from itertools import islice
from math import isqrt, prod


R, A_EXP = 166096404, 110730965
HEIGHT = 2*R+1
LOW, HIGH = F(134040800, 10**15), F(134040802, 10**15)
NOMINAL_LOW = F(134040796, 10**15)


def inert_primes(limit):
    # Odd index j means 2j+1. The upper endpoint is even.
    sieve = bytearray([1])*(limit//2)
    for p in range(3, isqrt(limit)+1, 2):
        if sieve[p//2]:
            begin = p*p//2
            sieve[begin::p] = bytes((len(sieve)-1-begin)//p+1)
    return array("I", (2*j+1 for j in range(2, len(sieve))
                       if sieve[j] and j % 4 >= 2))


def larger_guards():
    small = bytearray([1])*8192
    for p in range(2, isqrt(len(small))+1):
        if small[p]:
            small[p*p::p] = bytes(len(small[p*p::p]))
    primes = [p for p in range(3, len(small)) if small[p]]
    for start in range(2**25, 2**26, 2**20):
        flags = bytearray([1])*2**19
        for p in primes:
            begin = (-(start+1)*(p+1)//2) % p
            flags[begin::p] = bytes((len(flags)-1-begin)//p+1)
        for j in range(2, len(flags), 4):
            if flags[j]:
                yield start+2*j+1
            if flags[j+1]:
                yield start+2*j+3


def guard_cover(bits, primes, power):
    top = 2**bits//72
    alive = bytearray([1])*(2*top+2)
    alive[top] = 0
    cost = 0
    for count, p in enumerate(primes):
        if p > top+1:
            break
        begin = (top+1) % p
        if power == 2:
            exception = (top+1) % (p*p)
            survivors = alive[exception::p*p]
        alive[begin::p] = bytes(len(alive[begin::p]))
        if power == 2:
            alive[exception::p*p] = survivors
        cost += p.bit_length()
    remain = alive.count(1)
    print("cover", bits, power, "short", count, "remaining", remain, "available", len(primes)-count)
    if remain > len(primes)-count:
        return None
    lifts = array("i", (index-top for index, mark in enumerate(alive) if mark))
    assigned = count
    extra = 0
    for p in primes[count:]:
        if not lifts:
            break
        if power == 1 and p % 8 == 7:
            for j in range(1, min(len(lifts), 32)+1):
                if pow(lifts[-j], (p-1)//2, p) == 1:
                    lifts[-1], lifts[-j] = lifts[-j], lifts[-1]
                    break
            else:
                continue
        h = lifts.pop()
        assert 0 < abs(h) < p and alive[top+h]
        alive[top+h] = 0
        assigned += 1
        extra += p > 2**25
        cost += p.bit_length()
    assert not any(alive)
    print("assigned", assigned, "upper bits", cost, "extra", extra)
    return assigned, cost, extra


def paired_cover(bits, primes, choices=0):
    top = 2**bits//72
    remain = 0
    width = 2**23 if bits == 32 else top+2
    for start in range(0, top+2, width):
        alive = bytearray([1])*min(width, top+2-start)
        if start == 0:
            alive[0] = 0
        cost = 0
        for count, p in enumerate(primes):
            if p > 2**17:
                break
            for begin in ((1-start) % p, (-1-start) % p):
                alive[begin::p] = bytes((len(alive)-1-begin)//p+1)
            cost += p.bit_length()
        remain += alive.count(1)
    print("paired", bits, "short", count, "remaining", remain, "available", len(primes)-count)
    if choices:
        assert width == top+2
        return shared_cover(alive, primes, count, cost, choices)
    if remain > len(primes)-count:
        return None
    # rfind moves monotonically down the byte array. Skip p if it divides the next lift.
    h = alive.rfind(1)
    extra = skipped = 0
    for p in islice(primes, count, None):
        if h < 0:
            break
        if h % p == 0:
            skipped += 1
            continue
        cost += p.bit_length()
        extra += p > 2**25
        alive[h] = 0
        h = alive.rfind(1, 0, h)
    assert h == -1 and not any(alive)
    print("paired assigned", count+remain, "upper bits", cost, "extra", extra, "skipped", skipped)
    return count+remain, cost, extra


def shared_cover(alive, primes, count, cost, choices):
    low = alive.find(1)
    last = len(alive)-1
    extra = 0
    for p in islice(primes, count, None):
        if low < 0:
            break
        h = low
        if choices > 1:
            trial = low
            for _ in range(choices):
                if trial < 0:
                    break
                if ((abs(p-trial) <= last and alive[abs(p-trial)])
                        or (p+trial <= last and alive[p+trial])):
                    h = trial
                    break
                trial = alive.find(1, trial+1)
        if not h % p:
            continue
        count += 1
        cost += p.bit_length()
        extra += p > 2**25
        for begin in (h % p, -h % p):
            if begin <= last:
                alive[begin::p] = bytes((last-begin)//p+1)
        low = alive.find(1, low)
    print("shared", choices, count, cost, extra, "left", alive.count(1))
    if low < 0:
        assert not any(alive)
        return count, cost, extra
    return None


def balanced(count, decisions):
    caps = [1]+[2**j for j in range(decisions)]
    pieces = []
    for j, cap in enumerate(caps):
        take = min(cap, count//(len(caps)-j))
        pieces.append(take)
        count -= take
    assert not count
    return tuple(reversed(pieces))


def calendar(bits, n_guards, prime_bits, extra, power):
    g = 2*R-A_EXP-bits-3
    w = g-power*prime_bits-1
    k = g-w
    free_low = w+1-49000000+prime_bits-n_guards-25*extra
    assert 49000000+26*extra+(power-1)*prime_bits < 73000000
    assert free_low > A_EXP and w > R+5000000
    z = (w-R)//2-200
    assert A_EXP+5+power*prime_bits+2*z < R
    assert R+32+2*z-w <= -368
    pair = F(F(HEIGHT**2, 2*R*z)*10**8//1+1, 10**8)
    assert pair > F(HEIGHT**2, 2*R*z)+F(1, 2**200)
    assert (2**23+1024)*F(1, 2**86) < F(1, 2**60)
    assert 2**23*16*22 < 2**(340-260)
    products = w//2+k//2+isqrt(120*w)+isqrt(120*k)+2+bits+3
    primary = 1+(HEIGHT-2)*F(66899224, 10**10)+F(2*products, 1000)
    replay = primary+F(products, 1000)
    print("bits, power, w, free_low, z, K", bits, power, w, free_low, z, float(pair))
    print("products, primary, replay", products, float(primary), float(replay))
    for rank_bits in range(13, 19):
        ranks = 2**rank_bits
        decisions = 23-rank_bits
        mu = HIGH*ranks/(1-F(extra, 2**25))
        odd = LOW*ranks*(1-F(1, 10**6))-pair*mu**2
        if odd <= 0:
            print("nonpositive odd bound", rank_bits)
            continue

        def net(count):
            failure = prod((1+(1-2*odd)**m)/2 for m in balanced(count, decisions))
            return 1-failure-F(2002, 10**6)-count*mu/2**23-F(1, 2**60)-F(1, 2**260)

        maximum = 2**decisions
        if net(maximum) < F(1, 2):
            print("miss", rank_bits, net(maximum)*10**12//1)
            continue
        lo, hi = decisions+1, maximum
        while lo+1 < hi:
            mid = (lo+hi)//2
            if net(mid) >= F(1, 2):
                hi = mid
            else:
                lo = mid
        assert net(lo) < F(1, 2) <= net(hi)
        slots = hi*ranks
        left = 31557600-75*86400-1-primary-replay-4700*hi-slots*F(10003, 10**7)
        print("pass", rank_bits, hi, slots, net(hi)*10**12//1, net(lo)*10**12//1,
              hi*((w+1+86+7)//8), float(left), float(left/23), float(left*2**(bits-18)/23))
        if extra:
            print("double setup", float(left-4700*hi))


def consistent_rate(extra_primes):
    additions = 702999
    total = sum(2**50//p for p in islice(extra_primes, additions))
    assert F(total, 2**50) > F(15, 1000)
    lower = NOMINAL_LOW*F(1015, 1000)
    upper = HIGH/(1-F(additions, 2**25))
    pair = F(5347940999, 10**8)
    ranks = 32768
    assert 2*pair*ranks*upper < F(48, 100)
    odd = (1-F(1, 10**6))*ranks*lower-pair*(ranks*lower)**2
    print("reciprocal floors", total, "over", 2**50)
    for count in (231, 232, 239):
        failure = prod((1+(1-2*odd)**m)/2 for m in balanced(count, 8))
        net = 1-failure-F(2002, 10**6)-count*ranks*upper/2**23-F(1, 2**60)-F(1, 2**260)
        assert (net > F(1, 2)) == (count >= 232)
        print("consistent", count, net*10**12//1)


def physical():
    assert NOMINAL_LOW < 1/(F(3240017180909, 10**14)*HEIGHT*F(693147180559946, 10**15))
    assert NOMINAL_LOW > LOW*(1-F(3, 10**8))
    assert LOW < 1/(F(3240017066179, 10**14)*HEIGHT*F(693147180559946, 10**15))
    assert HIGH > 1/(F(3240017066179, 10**14)*HEIGHT*F(693147180559945, 10**15))
    primes = inert_primes(2**25)
    print("inert primes", len(primes))
    for bits in (18, 26, 27, 28):
        if bits == 18:
            top = 2**bits//72
            guards = list(islice((p for p in primes if p > top+1), 2*top+1))
            assert len(guards) == 2*top+1
            calendar(bits, len(guards), sum(p.bit_length() for p in guards), 0, 2)
        for power in ((1, 2) if bits in (26, 27) else (1,)):
            result = guard_cover(bits, primes, power)
            if result:
                calendar(bits, *result, power)
    original_count = len(primes)
    primes.extend(larger_guards())
    consistent_rate(islice(primes, original_count, None))
    print("through 2^26", len(primes))
    result = guard_cover(28, primes, 1)
    assert result
    calendar(28, *result, 1)
    assert guard_cover(29, primes, 1) is None
    for bits in (29, 30, 31, 32):
        result = paired_cover(bits, primes)
        if result:
            calendar(bits, *result, 1)
    for choices in (1, 16):
        result = paired_cover(31, primes, choices)
        if result:
            calendar(31, *result, 1)


def deletion_axis(p, h, period):
    norm = -72*h*period % p
    if pow(norm, (p-1)//2, p) == p-1:
        return 1
    assert pow(8*norm, (p-1)//2, p) == p-1
    return 0


def local_tables():
    tables = failures = 0
    for p in inert_primes(128):
        squares = {x*x % p for x in range(1, p)}
        assert all((x*x+8*y*y) % p or x == y == 0 for x in range(p) for y in range(p))
        for h in range(1, p):
            for period in (16, 32):
                norm = -72*h*period % p
                legal = [norm not in {(8*s) % p for s in squares}, norm not in squares]
                assert any(legal) == (p % 8 == 5 or h in squares)
                if any(legal):
                    assert legal[deletion_axis(p, h, period)]
                    tables += 1
                else:
                    failures += 1
    assert tables and failures
    print("usable local guards, incompatible class-7 assignments", tables, failures)


def paired_tables():
    checked = bad = 0
    for p in inert_primes(128):
        squares = {x*x % p for x in range(p)}
        scaled = {8*x % p for x in squares}
        for norm in range(1, p):
            left = {x for x in squares if (norm-x) % p in scaled}
            right = {y for y in scaled if (norm-y) % p in squares}
            sums = {(x+y) % p for x in left for y in right}
            assert norm in sums
            allowed = p % 8 == 5 or norm not in squares
            assert (0 not in sums) == (2*norm % p not in sums) == allowed
            checked += allowed
            bad += not allowed
    stats = Counter()
    for period in (32, 64, 128, 256, 512, 1024, 2048, 4096):
        clip = 2*period
        coords = range(-isqrt(clip)-1, isqrt(clip)+2)
        left = [(2*x*x+x, 9*(4*x+1)**2) for x in coords if 2*x*x+x < clip]
        right = [(9*v*v-2*v, 8*(9*v-1)**2) for v in coords if 9*v*v-2*v < clip]
        direct = Counter(x+y for x, _ in left for y, _ in right)
        for s in (1, -1):
            guards = [(5, s), (7, 2)]
            xs, ys = left, right
            for p, h in guards:
                norm = -72*h*period % p
                squares = {x*x % p for x in range(p)}
                scaled = {8*x % p for x in squares}
                xs = [(f, x) for f, x in xs if (norm-x) % p in scaled]
                ys = [(b, y) for b, y in ys if (norm-y) % p in squares]
            guarded = Counter((x+y) % period for x, _ in xs for y, _ in ys)
            one_side = Counter((x+y) % period for x, _ in xs for y, _ in right)
            for t in range(period, clip):
                if any((72*(t+h*period)+17) % p for p, h in guards):
                    continue
                assert guarded[t % period] == direct[t]
                stats["matched"] += 1
                stats["opposite lift present"] += direct[t-s*period] > 0
                stats["one projection missing"] += one_side[t % period] != direct[t]
    assert all(stats.values()) and bad and checked
    print("paired local", checked, bad, "products", dict(stats))


def toy_rows():
    stats = Counter()
    for period in (32, 64, 128, 256, 512, 1024, 2048, 4096):
        for guards in ([(5, 1)], [(7, 1)], [(13, 1)], [(5, 1), (13, -1), (7, 2)]):
            top = len(guards)//2
            clip = (top+1)*period
            radius = isqrt(clip)+1
            coords = range(-radius, radius+1)
            left = [(2*x*x+x, 4*x+1) for x in coords if 2*x*x+x < clip]
            right = [(9*v*v-2*v, 9*v-1) for v in coords if 9*v*v-2*v < clip]
            direct = Counter(f+b for f, _ in left for b, _ in right)
            axes = [(p, deletion_axis(p, h, period)) for p, h in guards]

            def folded(swap):
                xs = [f for f, x in left if all(x % p for p, side in axes if side == swap)]
                vs = [b for b, v in right if all(v % p for p, side in axes if side != swap)]
                return Counter((f+b) % period for f in xs for b in vs)

            guarded, wrong = folded(0), folded(1)
            for target in range(top*period, clip):
                levels = [(p, 72*(target+h*period)+17) for p, h in guards]
                if any(value % p for p, value in levels):
                    continue
                live = direct[target]
                raw = sum(direct[target+h*period] for h in range(-top, top+2))
                assert guarded[target % period] == live
                stats["exact"] += 1
                stats["alias"] += raw != live
                stats["wrong side"] += wrong[target % period] != live
                stats["wrong sign"] += guarded[-target % period] != live
                if all(value % (p*p) for p, value in levels):
                    assert raw == live
                    stats["valuation one"] += 1
                if top:
                    stats["signed range"] += 1
            for start in (0, 3, period-1):
                for stride in (3, 5):
                    inv = pow(stride, -1, period)
                    for length in (1, 2, 4, 8):
                        for rank in range(0, 8, length):
                            mask = period-1-2*(length-1)
                            expected = sum(guarded[(start+2*stride*i) % period]
                                           for i in range(rank, rank+length))
                            got = sum(value for f, value in guarded.items()
                                      if (period-1-((f-start)*inv-2*rank) % period) & mask == mask)
                            assert got == expected
                            stats["masks"] += 1
    assert all(stats[name] for name in ("alias", "wrong side", "wrong sign", "signed range"))
    print("small products", dict(stats))


if __name__ == "__main__":
    local_tables()
    paired_tables()
    toy_rows()
    physical()
