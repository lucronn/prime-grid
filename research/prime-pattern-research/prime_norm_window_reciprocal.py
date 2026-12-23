"""Exact cuts, sparse reciprocal proof, public-prime timing and release model."""

from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from math import ceil, exp, factorial, fsum, gcd, isqrt, log, log1p, prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz

from prime_near_precision import DAY, GAMMA_EXP, LN2, Stage, TICKS, YEAR
from prime_norm_window_jacobi import E, LIMIT, LOSS, WHEEL_HIGH, address, gross


getcontext().prec = 46
R = 166_096_404
HEIGHT = 2*R+1
SIZE = 2**27
ORIGINS = 2**2040
WORD = 2**64
LAST = isqrt(2**135)
CAP = 2_200_000
MEAN = D(4_828_308)
VARIANCE = D(10_700_000)


def public_primes(top, n=512):
    p = top-1 if top % 2 == 0 else top-2
    result = []
    while len(result) < n:
        if fmpz(p).is_prime():
            result.append(p)
        p -= 2
    return result


def benchmark(variant=0):
    compare = variant == 1
    transposed = variant == 2
    stride = 2**2048 if transposed else 1
    rng = Random((247, 24701, 24702)[variant])
    cases = []
    for hold in (False, True):
        origin = rng.randrange(stride if transposed else ORIGINS)
        if compare:
            for limit in (2**65, 2**66, 2**67, LAST):
                cases.append((hold, origin, public_primes(limit-(2**34 if hold else 2**32), 1024)))
            continue
        for limit in [2**j for j in (43, 52, 60, 64, 65, 66, 67)]+[LAST]:
            offset = (2**36 if hold else 2**35) if transposed else (2**30 if hold else 0)
            cases.append((hold, origin, public_primes(limit-offset, 1024 if transposed else 512)))
    for p in (5, 7, 13, 31, 373, 65537, 2**64-59, 2**65-49):
        if compare or not fmpz(p).is_prime():
            continue
        for index in (0, SIZE-1):
            scale = pow(2, R, p)
            start = (-(scale+pow(scale, -1, p)+3)*pow(6, -1, p)-index*stride) % p
            cases.append((None, start, [p]))
    if transposed:
        for origin in (0, stride-1):
            cases.append((None, origin, [5, 7, 11, 13, 2**64-59, 2**65-49]))
    data = []
    for hold, origin, primes in cases:
        value = 3+6*origin
        assert value < (6 if transposed else 1)*WORD**32
        data.append(f"{len(primes)} {variant}")
        if transposed:
            data.append(str(value >> 2048))
        data.append(" ".join(str(value >> (j*64) & (WORD-1)) for j in reversed(range(32))))
        data.extend(f"{p//WORD} {p%WORD}" for p in primes)
    source = Path(__file__).with_suffix(".c")
    with TemporaryDirectory() as temp:
        exe = str(Path(temp)/"timing")
        run(["clang", "-O3", "-std=c11", "-Wall", "-Wextra", "-Werror",
             str(source), "-o", exe], check=True)
        timed = run([exe], input="\n".join(data)+"\n", text=True, capture_output=True, check=True)
    lines = iter(timed.stdout.splitlines())
    results = {(hold, wide): [] for hold in (False, True) for wide in (False, True)}
    stats = Counter()
    for hold, origin, primes in cases:
        timings = list(map(D, next(lines).split()))
        assert len(timings) == (5, 14, 7)[variant]
        if compare:
            print("baseline and deferred", hold, primes[0].bit_length(),
                  median(timings[0::2]), median(timings[1::2]))
            timings = timings[1::2]
        if hold is not None:
            results[hold, primes[0] > WORD].append(median(timings))
        for p in primes:
            values = [int(x, 16) for x in next(lines).split()]
            index = values[-1]
            if transposed:
                assert values[0] == (3+6*origin)*pow(stride, -1, p) % p
            scale = pow(2, R, p)
            assert 0 <= index < p
            multiple = 3+6*(origin+index*stride)
            assert (scale**2+multiple*scale+1) % p == 0
            rhs = -(3+6*origin+scale+pow(scale, p-2, p))
            assert index == rhs*pow(6*stride, -1, p) % p
            if hold is None and len(primes) == 1:
                assert index in (0, (SIZE-1) % p)
            stats["sign"] += (scale**2+multiple*scale-1) % p != 0
            stats["zero"] += index == 0
            stats["last"] += index == SIZE-1
            stats["strikes"] += 1
    assert next(lines, None) is None
    assert compare or stats["last"] and stats["zero"]
    assert stats["sign"] == stats["strikes"]
    print("pilot arithmetic", dict(stats))
    for wide in (False, True):
        train, validation = results[False, wide], results[True, wide]
        if not train:
            continue
        def price(rates):
            return (ceil(20*max(rates))+1)*D(".05")
        print("wide", wide, "pilot", list(map(float, train)), "frozen", price(train),
              "validation", list(map(float, validation)), "final", price(train+validation))


def supply():
    lo = 43*LN2
    hi = D("67.5")*LN2
    minimum = 3/(D("1.782")*(hi+1/(2*hi)))
    maximum = 3/(D("1.781")*(lo-1/(2*lo)))
    assert -minimum.ln() < D("3.33")
    assert D("1.256")*LAST/hi < 2**63
    rounding = D(33)*2**8/factorial(32)
    single = D("3.33")**32/factorial(32)+rounding
    pair = D("6.66")**33/factorial(33)+rounding
    assert single < D("2e-19") and pair+2*single < D("1.73e-10")
    assert 2*single/minimum < D("1.2e-17")
    assert minimum-single > D(1)/32
    assert SIZE*(minimum-single) > MEAN
    assert SIZE*maximum+SIZE**2*(pair+2*single) < VARIANCE
    assert 99999999*D(10).ln() < (HEIGHT-1)*LN2 < HEIGHT*LN2 < 100000000*D(10).ln()
    assert 3+6*(ORIGINS+SIZE) < 2**2043 and 2*2043 < R
    assert 3+6*(2**2048*SIZE-1) < 2**2078 and 2*2078 < R
    print("supply, min, max, mean, variance", float(minimum), float(maximum),
          float(SIZE*(minimum-single)), float(SIZE*maximum+SIZE**2*(pair+2*single)))
    cases = 0
    for h in (4, 6, 8, 16):
        length = 2**h
        for top in (7, 11, 13):
            primes = [p for p in (5, 7, 11, 13) if p <= top]
            period = prod(primes)
            indicator = [int(gcd(length**2+(3+6*i)*length+1, period) == 1)
                         for i in range(period)]
            mixture = {1: Q(1)}
            for p in primes:
                mixture = {d*f: mass*weight for d, mass in mixture.items()
                           for f, weight in [(1, Q(p-2, p)), (p, Q(1, p))]}
            rate = prod(Q(p-1, p) for p in primes)
            for width in (8, 16, 33):
                variance = sum(q*(width % d)*(1-Q(width % d, d)) for d, q in mixture.items())
                mean = width*rate
                for stride in (1, 2**(h+1)):
                    rows = [indicator[i*stride % period] for i in range(period+width)]
                    counts = [sum(rows[i:i+width]) for i in range(period)]
                    assert Q(sum(counts), period) == mean
                    assert Q(sum(x*x for x in counts), period)-mean**2 == variance
                    cases += 1
    print("full period checks", cases)


def memory():
    count = 657_140_754
    flags = 2**23
    direct = ceil(flags*(1+1.5/log(flags))/log(flags))
    queue = 512*((count+83)//84+2**18+2)
    peak = queue+112*2**20+384*2**10+flags+8*direct
    assert peak < 2**32
    assert 14446490412//30*8+7 < 2**32
    assert (14446490412+65535)//65536 < 2**18
    assert 14446490412*5e-8+count*1e-6 < 1800
    for narrow in (True, False):
        top = 28 if narrow else 33.75
        span = 2**36 if narrow else 2**49
        limit = 2**28 if narrow else count
        t, s = top*log(2), log(flags)
        direct_visits = log(1.782*(s+.5/s)/2)+direct/span
        queued = log(1.782*(t+.5/t)/(1.781*(s-.5/s)))+limit/span
        emitted = 4/log(span)
        total = 3+5*emitted+1.5*direct_visits+8*direct/flags+10000/65536+40*queued
        assert total < 25
        print("top, direct visits, queue visits, ns/odd, peak", top, direct_visits,
              queued, total, peak)


def path(ms, transposed=False):
    fixed = (2*R-1)*66_899_224+TICKS
    unit = ms*(TICKS//1000)
    length = 2078 if transposed else 2043
    primary = fixed+2*length*unit
    replay = fixed+3*length*unit
    return primary, replay+75*DAY


def calendar(multiplier, switch=None, transposed=False):
    stages = []
    previous = 0
    fixed = D(CAP+1000)+D(SIZE)/1000
    discount = D(0)
    for power in range(43, 68):
        divisions = 64 if power < 64 else 256
        for part in range(divisions):
            cutoff = (2**power//divisions)*(divisions+part)
            if cutoff > LAST:
                break
            width = cutoff-previous
            assert width >= 2**37 and width % 2**24 == 0
            if cutoff > 2**56:
                assert width >= 2**50
            extra = (width-1)//8_000_000_000_000+5
            assert D("2.1e-7")*width+8100+2*extra < (extra-1)*2_200_000
            if switch and cutoff > 2**switch:
                assert width >= 2**52
                fixed += 5760*3600+width*D("4.8e-9")
                extra += 25
            else:
                fixed += 3600+width*D("12.5e-9")
            fixed += 60+6*SIZE*D("5e-8")+extra
            t = D(cutoff).ln()
            # Rosser-Schoenfeld Thm. 1 and the lower bound pi(x)>x/log x.
            count = D(cutoff)/t*(1+D("1.5")/t)
            narrow_price = D("4e-7") if transposed else D("6e-7")
            wide_price = D("8e-7") if switch else D("1.05e-6")
            if transposed:
                wide_price = D("6.5e-7")
            price = narrow_price if cutoff <= WORD else wide_price
            time = multiplier*(fixed+price*count-discount)
            stage = Stage(cutoff, t, (ceil(time)+1)*TICKS)
            assert not stages or stage.ticks > stages[-1].ticks
            stages.append(stage)
            if cutoff == WORD:
                discount = (wide_price-narrow_price)*WORD/t
            previous = cutoff
    return stages


def ideal(stage):
    p = GAMMA_EXP*stage.log_b/(HEIGHT*LN2)
    return ceil(D(".497998").ln()/(1-p).ln())


def find_endpoint(stages):
    step, _ = path(0)
    good = [stage.ticks <= step*ideal(stage) for stage in stages]
    end = good.index(False) if False in good else len(stages)
    assert all(good[:end]) and not any(good[end:])
    assert stages[end-1].cutoff >= WORD
    for s in stages[end-1:end+1]:
        print("endpoint, publication years, ideal years", s.cutoff, s.ticks/YEAR, step*ideal(s)/YEAR)
    return stages[:end]


def ratio(t, stage):
    s = stage.log_b
    error = (1/s-1/t+D("1.5")/s**2+D(".5")/t**2)/80+1/D(stage.cutoff-1)
    lower = s/t*(1-error)-D("1.2e-17")
    assert D(".63") < lower < 1
    return lower


def score_exact(stages, ms, day, transposed):
    step, reserve = path(ms, transposed)
    deadline = day*DAY-reserve
    total, slack = divmod(deadline-stages[0].ticks, step)
    start = stages[0].ticks+slack
    launches = [(s.ticks-start+step-1)//step for s in stages]
    early = launches[-1]
    late = total-early
    assert launches[0] == 0 and 0 < early < total <= CAP
    t = stages[-1].log_b
    p = GAMMA_EXP*t/(HEIGHT*LN2)
    miss = D(1)
    for stage, left, right in zip(stages, launches, launches[1:]):
        if left < right:
            miss *= (1-p*ratio(t, stage))**(right-left)
    linear = 1+p*early*VARIANCE/(MEAN**2*(1-p))
    curve = 2*VARIANCE*(p*early/MEAN)**2
    short = p*VARIANCE/(4*(MEAN-total))
    net = 1-(1-p)**late*(miss*linear+curve)-short-D(".002002")-D(total)/2**128
    return net, total, late


def crossing(stages, ms, transposed):
    step, reserve = path(ms, transposed)
    s_final = log(stages[-1].cutoff)
    p = 1.781072417990198*s_final/(HEIGHT*log(2))
    logs = []
    for stage in stages[:-1]:
        s = log(stage.cutoff)
        adjustment = (1/s-1/s_final+1.5/s**2+.5/s_final**2)/80+1/(stage.cutoff-1)
        logs.append(log1p(-p*(s/s_final*(1-adjustment)-1.2e-17)))
    v = float(VARIANCE)
    u = float(MEAN)

    def score(day):
        available = day*DAY-reserve
        counts = [max(0, (available-stage.ticks)//step) for stage in stages]
        total, late = counts[0], counts[-1]
        early = total-late
        main = fsum(w*(a-b) for w, a, b in zip(logs, counts, counts[1:]))
        miss = exp(main)*(1+p*early*v/((1-p)*u*u))+2*v*(p*early/u)**2
        return 1-exp(late*log1p(-p))*miss-p*v/(4*(u-total))-.002002-total/2**128

    low = (stages[-1].ticks+reserve)//DAY
    high = (stages[0].ticks+CAP*step+reserve)//DAY
    assert low < high and score(low) < .50 < score(high)
    while low+1 < high:
        mid = (low+high)//2
        if score(mid) < .50:
            low = mid
        else:
            high = mid
    before, after = (score_exact(stages, ms, d, transposed) for d in (low, high))
    assert before[0] < D(".5") <= after[0]
    for day, result in ((low, before), (high, after)):
        assert abs(float(result[0])-score(day)) < 2e-14
    print("linear ms, day, years, final log2, total, late", ms, high,
          round(high/365.25, 6), s_final/log(2), after[1], after[2])
    print("net before/at", float(before[0]), float(after[0]))
    return high


def schedules(switch=None, transposed=False):
    for multiplier in (1, 2):
        stages = calendar(multiplier, switch, transposed)
        chosen = find_endpoint(stages)
        print("CPU multiplier, stages", multiplier, len(chosen))
        for ms in (0, 1):
            crossing(chosen, ms, transposed)
        final = next(s for s in stages if s.cutoff == 2**67)
        print("TF67 CPU years", final.ticks/YEAR)
        if final.ticks < ideal(final)*path(0)[0]:
            for ms in (0, 1):
                crossing([s for s in stages if s.cutoff <= 2**67], ms, transposed)



def divisors(n):
    result = [1]
    for prime, multiplicity in fmpz(n).factor():
        result = [d*int(prime)**e for d in result for e in range(multiplicity+1)]
    return result


def inverse_shell():
    stats = Counter()
    for length, count, factor in ((16, 4, 4), (32, 8, 6), (64, 16, 6), (128, 32, 4)):
        step = length*factor
        base = count*step
        lo, hi = isqrt(base), isqrt(2*base-1)
        assert 2*(hi+1) <= step
        for c in range(3, step, 4):
            if gcd(c, step) > 1:
                continue
            shell = [0]*count
            loose = [0]*count
            for d in range(lo+1, hi+1):
                if gcd(d, step) != 1:
                    continue
                t = c*pow(d, -1, step) % step
                x = (d*t-c)//step-count
                if 0 <= x < count:
                    shell[x] += t > d
                    loose[x] += 1
            truth = []
            restored = []
            for x in range(count):
                n = base+c+step*x
                full = len(divisors(n))//2
                lower = sum(n//d-(n-1)//d for d in range(1, lo+1))
                assert full == lower+shell[x]
                truth.append(full % 2)
                restored.append((lower+shell[x]) % 2)
                stats["omit shell"] += (full-lower) % 2
                stats["whole shell"] += (full-lower-loose[x]) % 2
                for bins in (1, 2, 4):
                    midpoint = (2*(bins+x*bins//count)+1)*base//(2*bins)
                    cutoff = isqrt(midpoint)
                    initial = sum(d <= cutoff for d in divisors(n))
                    errors = sum(min(midpoint, n) < d*d < max(midpoint, n)
                                 for d in divisors(n))
                    assert errors == abs(initial-full)
                    stats["bin errors"] += errors
                stats["slots"] += 1
            for seed in range(2):
                positions = [address((seed, 2*seed+1, 2, 0, 0, 6), j, count) for j in range(count)]
                tags = []
                for bits in (truth, restored):
                    tag = 0
                    for j, x in enumerate(positions[:count//2]):
                        if bits[x]:
                            tag ^= 256 | j
                    tags.append(tag)
                assert tags[0] == tags[1]
                stats["tags"] += 1
    assert stats["omit shell"] and stats["whole shell"] and stats["bin errors"]
    print("quintic shell", dict(stats))
    wheel = 2**25
    debit = (Q(2, wheel**2)+Q(1, 3*wheel))/(Q(".03240017066179")*(E-289)*Q(".69314718"))
    for a, b, h in ((3_483_207, 3_751_495, 42), (LIMIT, LIMIT, 20)):
        bins = 2**h
        error = (a+b)*(WHEEL_HIGH*(Q(".693148")+Q(1, bins))/(8*bins)+Q(1, 2**437))
        net = gross(a, b)-LOSS-(a+b)*(debit+Q(1, 2**127))-error
        assert net > Q(1, 2)
        print("rounded cutoff bits, debit and floor", h, float(error), float(net))
    degree = 2**21
    assert (E//2-15) > 79*degree and 12*2**75 < 2**79


def proof_checks():
    stats = Counter()
    for r in range(4, 17, 2):
        length = 2**r
        for u in range(3, length, 6):
            n = length**2+u*length+1
            prime = bool(fmpz(n).is_prime())
            scalar = (n-1)//2
            assert scalar == (1 << (2*r-1))+(u << (r-1))
            assert scalar.bit_count() == 1+u.bit_count()
            primary = 3
            for bit in bin(scalar)[3:]:
                primary = primary**2 % n
                if bit == "1":
                    primary = (primary+2*primary) % n
            assert (primary == n-1) == prime
            assert (pow(6, scalar, n) == n-1) == prime
            if prime:
                assert pow(2, scalar, n) == 1
            terms = divisors(n)
            fixed = sum(d < length for d in terms)
            if u*u < 4*length:
                assert isqrt(n) == length+u//2
                assert fixed == len(terms)//2
                stats["exact cut"] += 1
            else:
                stats["wide failures"] += fixed != len(terms)//2
            stats["ordinary extras"] += fixed % 2 and not prime and u*u < 4*length
            stats["labels"] += 1
            stats["prime"] += prime
    assert stats["wide failures"] and stats["ordinary extras"]
    print("positive reciprocal", dict(stats))
    length = 2**128
    u = 394_996_588_649_066_787
    n = length**2+u*length+1
    divisor = 33_554_501
    p, remainder = divmod(n, divisor**2)
    assert u % 6 == 3 and u*u < 4*length and remainder == 0
    assert 2**25 < divisor < p and fmpz(p).is_prime() and fmpz(divisor).is_prime()
    assert divisor**2 < length < p and pow(3, (n-1)//2, n) != n-1
    assert pow(6, (n-1)//2, n) != n-1
    print("TF25 ordinary false mark at r=128", u, divisor, p)


def wheel_price():
    width = 2**52
    count = width//30030
    direct = ceil(2**23*(1+1.5/log(2**23))/log(2**23))
    s, t = 23*log(2), 33.75*log(2)
    d = log(1.782*(s+.5/s)*5760/30030)+direct/count
    q = log(1.782*(t+.5/t)/(1.781*(s-.5/s)))+657_140_754/count
    emit = 2*width/(count*5760*log(width/30030))
    price = (3+5*emit+1.5*d+40*q+8*direct*(1/2**23+1/count)
             +10000*(1/65536+1/count))
    assert d < 1.698 and q < .392 and emit < .406 and price < 25
    assert 25*5760*(count+1)*10 < 48*width
    print("wheel, positions, D, Q, emissions, ns", count, d, q, emit, price)


def wheel_checks():
    # Compare clipped progressions with an ordinary dense sieve.
    limit = 240240
    prime = bytearray([1])*(limit+1)
    prime[:2] = bytes(2)
    for p in range(2, isqrt(limit)+1):
        if prime[p]:
            prime[p*p::p] = bytes((limit-p*p)//p+1)
    stats = Counter()
    for wheel in (2, 30, 210, 30030):
        classes = [c for c in range(1, wheel) if gcd(c, wheel) == 1]
        base = [p for p in range(2, isqrt(limit)+1) if prime[p] and wheel % p]
        inverse = {p: (1+p*(-pow(p, -1, wheel) % wheel))//wheel for p in base}
        assert all(wheel*inverse[p] % p == 1 for p in base)
        for low, high in ((1, 65536), (65536, 180180), (180180, limit)):
            for c in classes:
                start = (low-c+wheel-1)//wheel
                stop = (high-c+wheel-1)//wheel
                flags = bytearray([1])*(stop-start)
                if start == 0 and c == 1:
                    flags[0] = 0
                for p in base:
                    if p*p >= high:
                        break
                    begin = max(start, (p*p-c+wheel-1)//wheel)
                    first = begin+(-c*inverse[p]-begin) % p
                    assert (first*wheel+c) % p == 0 and first-begin < p
                    stats["wrong inverse"] += (begin+(-c*wheel-begin) % p) != first
                    for index in range(first, stop, p):
                        flags[index-start] = 0
                assert flags == prime[c+wheel*start:high:wheel]
                stats["positions"] += len(flags)
                stats["streams"] += 1
    assert stats["wrong inverse"] and len(classes) == 5760
    print("stream controls", dict(stats))



if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true", help="also compile and time all three kernels")
    args = parser.parse_args()
    inverse_shell()
    proof_checks()
    supply()
    memory()
    wheel_price()
    wheel_checks()
    if args.pilot:
        for variant in range(3):
            benchmark(variant)
    print("Original consecutive line")
    schedules()
    print("Consecutive line with deferred reduction")
    schedules(64)
    for switch in (64, 60):
        print("Transposed line, wheel switch", switch)
        selected = find_endpoint(calendar(1, switch, True))
        for ms in (0, 1):
            crossing(selected, ms, True)
    print("Transposed line, wheel switch 58")
    schedules(58, True)

