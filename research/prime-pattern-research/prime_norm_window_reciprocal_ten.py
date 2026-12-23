"""Interval sieve, random progressions and a conditional price for ten 36-bit taps."""

from decimal import Decimal as D
from fractions import Fraction as F
from functools import cache
from math import ceil, factorial, gcd, isqrt, prod

from prime_norm_window_queueprice import PLANS, direct, releases


P = 1 << 357
S = 1 << 27
M = 1 << 325
H = 1 << 318
ORIGINS = P - S*M - 2*H
BITS = 300
UNIT = 1 << 80
LOW = D(".03553")
SIGMA = D(".00080")
FINAL_SIGMA = D(".00064")
FOURIER = F(1055, 10**8)
FEJER = F(645, 10**9)
LOG2 = F(6931471805599453, 10**16)
LOG2_HI = LOG2 + F(1, 10**16)


def primes_up_to(limit):
    flags = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            flags[p*p::p] = bytes((limit-p*p)//p+1)
    return [p for p in range(2, limit+1) if flags[p]]


def upward(n, d):
    return (n+d-1)//d


def inverse_lower(log_x):
    return log_x - 1/(2*log_x)


def inverse_upper(log_x):
    return log_x + 1/(2*log_x)


def buckets():
    """Upper bounds on prime mass and inverse survival relative to each lower endpoint."""
    small = primes_up_to(2**16)[2:]
    assert len(small) == 6540
    masses = [0]*69
    ratios = [0]*69
    for p in small:
        masses[p.bit_length()] += upward(UNIT, p)

    top = inverse_upper(F(135, 2)*LOG2_HI)
    for j in range(17, 69):
        lo = inverse_lower((j-1)*LOG2)
        hi = inverse_upper(min(j, F(135, 2))*LOG2_HI)
        z = hi/lo - 1
        assert 0 < z < 1
        # log(1+z) <= z - z^2/2 + z^3/3.
        masses[j] = ceil(UNIT*(z-z*z/2+z**3/3))
        ratios[j] = ceil(UNIT*top/lo)
    ratio = ratios[17]
    for j in range(16, 2, -1):
        while small and small[-1].bit_length() == j:
            p = small.pop()
            ratio = upward(ratio*p, p-1)
        ratios[j] = ratio
    assert not small
    return [(j, masses[j], ratios[j]) for j in range(68, 2, -1)]


def dropped(rows, budget, parity):
    """Bound the first omitted Buchstab subtrees. All scaled arithmetic rounds upward."""
    active = {(0, 0): UNIT}
    total = 0
    for width, mass, ratio in rows:
        if not mass:
            continue
        advanced = active.copy()
        for (weight, sign), prefix in active.items():
            # Descending primes in this bucket contribute at most mass^t/t!.
            count = 0
            while True:
                count += 1
                weight += width
                sign ^= 1
                assert weight <= budget
                prefix = upward(prefix*mass, count*UNIT)
                if sign == parity and weight+2*width > budget:
                    total += upward(prefix*ratio, UNIT)
                    break
                key = weight, sign
                advanced[key] = advanced.get(key, 0) + prefix
        active = advanced
    return F(total, UNIT)


def shared_drops(rows, budget):
    """Partition the upper mass of even cuts by the largest prime's bucket."""
    @cache
    def tail(i, weight, parity):
        if i == len(rows):
            return 0
        width, mass, ratio = rows[i]
        # Keep this contribution intact. It is shared by all earlier
        # sieves ending at or above the preceding power of two.
        total = tail(i+1, weight, parity)
        multiplicity = 0
        prefix = UNIT
        while True:
            multiplicity += 1
            weight += width
            parity ^= 1
            assert weight <= budget
            prefix = upward(prefix*mass, multiplicity*UNIT)
            if parity == 0 and weight+2*width > budget:
                return total + upward(prefix*ratio, UNIT)
            total += upward(prefix*tail(i+1, weight, parity), UNIT)

    result = {width: tail(i, 0, 0) for i, (width, _, _) in enumerate(rows)}
    result[rows[-1][0]-1] = 0
    tail.cache_clear()
    assert all(result[j] >= result[j-1] for j, _, _ in rows)
    return result


def interval_bounds():
    log2_sum = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(20))
    assert LOG2 < log2_sum < log2_sum+F(3, 3**41) < LOG2_HI
    rows = buckets()
    lower, upper = (dropped(rows, BITS, sign) for sign in (0, 1))
    assert lower < F(1156, 10**5) and upper < F(1177, 10**5)
    assert 2**67 < 1448*2**57 <= direct.LAST
    minimum = 3/(F(1782, 1000)*inverse_upper(F(135, 2)*LOG2_HI))
    rounding = F(2**BITS, H)
    assert minimum > F(359737, 10**7) and minimum*(1-lower)-rounding > F(LOW)
    # Worst product ratio is at the first stage, worst additive error
    # relative to full-period survival at the last.
    ratio = F(1781, 1782)*inverse_lower(43*LOG2)/inverse_upper(43*LOG2)
    assert 1-lower-rounding/minimum > F(972, 1000)*(F(1012, 1000)/ratio+rounding/minimum)
    for bits, sigma in ((43, SIGMA), (67, FINAL_SIGMA)):
        maximum = 3/(F(1781, 1000)*inverse_lower(bits*LOG2))
        bound = maximum*F(1012, 1000)+rounding
        assert F(P, ORIGINS)*bound*FOURIER < F(sigma)**2
        assert F(P, ORIGINS)*bound*FEJER < (F(sigma)/4)**2
    shared = shared_drops(rows, BITS)
    assert F(shared[68], UNIT) < F(1156, 10**5)
    print("relative sieve errors", float(lower), float(upper),
          "minimum local survival", float(minimum*(1-lower)-rounding))
    print("even cut budgets through buckets 43, 60, 65, 66, 67, 68",
          *(shared[j]/UNIT for j in (43, 60, 65, 66, 67, 68)))
    return shared


def stride_bounds():
    assert direct.SIZE == S and (6*(P-1)+3).bit_length() == 360
    assert 0 < H < P-S*M-H and P < F(1034, 1000)*ORIGINS
    assert F(H, ORIGINS) < F(1, 2**38)
    assert F(1256, 1000)*S/(27*LOG2) < 2**24
    full = 1/(F(1782, 1000)*inverse_upper(27*LOG2_HI))
    mass = F(351, 100)
    assert full*sum(mass**j/factorial(j) for j in range(20)) > 1
    rounding = F(sum(2**(24*j) for j in range(14)), M)
    rough = full - mass**14/factorial(14) - rounding
    assert rough > F(1, 35)
    assert F(34, 35)**4096+F(P-ORIGINS, P)**256 < F(1, 2**128)

    ordinary = 35*((3+54*LOG2_HI)/S+F(2*S, M))
    tiny = 25*F(H, M)**4
    rational = 35*F(22, 7)**2*(1+F(S, M))/(4*S)
    assert max(ordinary, tiny, rational) < FOURIER
    signed = 35*(F(2, S)+F(2*S, M))
    assert max(signed, tiny, rational) < FEJER
    assert S*LOW > 4_768_000 and ORIGINS*F(LOW) > 2**352 and ORIGINS % H == 0
    outage = FINAL_SIGMA**2/(LOW-D(direct.CAP)/S)**2
    assert outage < D(".00112")
    print("rough fraction lower", float(rough), "Fourier bounds",
          float(ordinary), float(tiny), float(rational), "shortage probability", float(outage))
    print("signed ordinary branch, new shortage probability", float(signed), float(outage/16))


def subtree_controls():
    """Compare truncated integer polynomials on every strike vector to direct survival."""
    primes = list(reversed(primes_up_to(41)[2:]))
    width = len(primes)
    exact = prod(F(p-1, p) for p in primes)
    rows = []
    for j in range(6, 2, -1):
        mass = sum(upward(UNIT, p) for p in primes if p.bit_length() == j)
        ratio = prod(F(p, p-1) for p in primes if p.bit_length() >= j)
        rows.append((j, mass, ceil(UNIT*ratio)))
    losses = []
    for parity in (0, 1):
        poly = [0]*(1 << width)

        def visit(start, mask, weight, value):
            assert weight <= 15
            poly[mask] = (-1)**mask.bit_count()
            expected = F(poly[mask], value)
            for j in range(start, width):
                p = primes[j]
                bits = p.bit_length()
                if (mask.bit_count()+1) % 2 == parity and weight+3*bits > 15:
                    continue
                expected += visit(j+1, mask | (1 << j), weight+bits, value*p)
            return expected

        error = (exact-visit(0, 0, 0, 1))*(-1)**parity
        assert 0 < error <= exact*dropped(rows, 15, parity)
        losses.append(float(error))
        for j in range(width):
            for mask in range(len(poly)):
                if mask & (1 << j):
                    poly[mask] += poly[mask ^ (1 << j)]
        assert all((v-int(mask == 0))*(-1)**parity <= 0 for mask, v in enumerate(poly))
        if parity == 0:
            # Enumerate complete-period strike masks with exact integer probabilities.
            shared = shared_drops(rows, 15)
            bad = [int(mask == 0)-v for mask, v in enumerate(poly)]
            frequencies = [prod(p-1 for j, p in enumerate(primes) if not mask & (1 << j))
                           for mask in range(len(poly))]
            period = prod(primes)
            assert sum(frequencies) == period
            assert sum(x*y for x, y in zip(frequencies, bad)) == period*error
            for bits, bound in shared.items():
                early = sum(1 << j for j, p in enumerate(primes) if p.bit_length() <= bits)
                common = [bad[mask & early] for mask in range(len(poly))]
                assert all(0 <= y <= x for x, y in zip(bad, common))
                loss = F(sum(x*y for x, y in zip(frequencies, common)), period)
                assert loss <= exact*F(bound, UNIT)
                assert 0 <= error-loss <= exact*F(shared[6]-bound, UNIT)
            print("joint sieve nested masks", len(shared)*len(poly))
    print("pointwise comparisons", 2 << width, "absolute toy losses", *losses)


def progression_controls():
    """Check exact strikes, including zero slope, then the smoothing identity on a small circle."""
    from cmath import exp, pi

    cases = empty = full = 0
    for p in primes_up_to(83)[2:]:
        scale = pow(2, direct.R, p)
        for a in (1, 17, p, M-1):
            root = -(scale+pow(scale, -1, p)+3)*pow(6, -1, p) % p
            for o in (H, P-S*M-H-1, root, root+1):
                predicted = []
                if a % p:
                    i = (root-o)*pow(a, -1, p) % p
                    predicted = list(range(i, 95, p))
                elif o % p == root:
                    predicted = list(range(95))
                    full += 1
                else:
                    empty += 1
                observed = [i for i in range(95) if
                            (scale**2+(3+6*(o+a*i))*scale+1) % p == 0]
                assert observed == predicted
                cases += 1
    assert empty and full
    n, span, h = 128, 8, 4
    strides = [a for a in range(1, 129) if gcd(a, 210) == 1]
    roots = [exp(2j*pi*k/n) for k in range(n)]
    f = [int(gcd(2**26+(3+6*x)*2**13+1, 5*7*11*13) == 1) for x in range(n)]
    diff = [f[x]*h*h-sum(f[(x+y-z) % n] for y in range(h) for z in range(h)) for x in range(n)]
    observed = sum(sum(diff[(x+a*i) % n] for i in range(span))**2
                   for x in range(n) for a in strides)/(n*len(strides)*h**4*span**2)

    def kernel(k, length):
        return abs(sum(roots[(k*i) % n] for i in range(length))/length)**2

    spectral = 0
    for k in range(n):
        coeff = abs(sum(v*roots[k*i % n] for i, v in enumerate(f))/n)**2
        spectral += coeff*(1-kernel(k, h))**2*sum(kernel(a*k, span) for a in strides)/len(strides)
    assert observed > 0 and abs(observed-spectral) < 1e-14
    print("strike cases, zero-slope none and all", cases, empty, full,
          "toy time and spectral mean squares", observed, spectral)


def frequency_controls():
    """Exercise all frequency branches, including rational resonances and tiny frequencies."""
    from cmath import exp
    from math import pi, sin

    period, size, limit = 4096, 8, 128
    counts = [0]*4
    rough = [a for a in range(1, limit+1) if gcd(a, 210) == 1]
    roots = [exp(2j*pi*k/period) for k in range(period)]

    def kernel(k, length):
        return abs(sum(roots[(k*i) % period] for i in range(length))/length)**2

    response = [kernel(k, size) for k in range(period)]
    noninteger = 0

    def distance(x):
        return min(x % period, -x % period)

    for k in range(period):
        # Direct complex sums, independent of the sine representation.
        average = sum(response[k*a % period] for a in range(1, limit+1))/limit
        selected = sum(response[k*a % period] for a in rough)/len(rough)
        assert selected <= average*limit/len(rough)+1e-12
        exceptional = [h for h in range(1, size) if 2*size*distance(h*k) < period]
        if not exceptional:
            assert average <= 1/size+2*size/limit+1e-12
            counts[0] += 1
            continue
        q = exceptional[0]
        b = (q*k+period//2)//period
        gap = distance(q*k)
        assert gcd(b, q) == 1
        assert all(h % q == 0 and distance(h*k) == (h//q)*gap for h in exceptional)
        if 2*limit*gap >= period:
            beta = gap/period
            theta = (2*limit+1)*pi*beta
            terms = range(1, (size-1)//q+1)
            series = sum((1-h*q/size)*sin(theta*h)/h for h in terms)
            direct_sum = sum((1-h*q/size)*sum(roots[(k*q*h*a) % period].real
                             for a in range(1, limit+1))/limit for h in terms)
            assert series <= pi/2+1e-12
            assert direct_sum <= series/(2*pi*limit*beta)+1e-12
            assert average <= 2/size+2*size/limit+1e-12
            noninteger += size % q != 0
            counts[1] += 1
        elif q == 1:
            assert (1-kernel(k, 4))**2*selected <= 25*(4/limit)**4+1e-12
            counts[2] += 1
        else:
            counts[3] += 1
            assert selected <= limit/len(rough)*pi**2*(1+size/limit)/(4*size)+1e-12
            for a in rough:
                r = min(a*b % q, -a*b % q)
                assert r and 2*q*distance(a*k) >= (2*r-1)*period
    assert min(counts) > 0 and noninteger
    assert distance(2*(period//2)) == 0  # unrestricted stride 2 at frequency 1/2
    print("ordinary, exceptional, tiny, rational frequencies", counts, "noninteger", noninteger)


def nested_controls():
    """Try empty lists, clipped numerators and all five-rank nested populations."""
    from math import comb, sqrt

    rho = F(2, 3)
    p = F(1, 10)
    samples = []
    for j in range(6):
        for final in range(j+1):
            # Two early draws and one late draw. Enumerate the possible overlaps.
            draws = min(j, 2)
            miss = sum(F(comb(final, h)*comb(j-final, draws-h), comb(j, draws)) *
                       (1-p)**(h+int(final > h)) for h in range(draws+1))
            for current in (F(3, 10), F(4, 10), F(5, 10)):
                for smoothed in (rho*current, current):
                    a = F(final, 5)-smoothed
                    b = F(j, 5)-current
                    r = max(0, rho*current+a)/(current+b) if j else F(0)
                    assert 0 <= r <= (F(final, j) if j else 0)
                    assert current*(r-rho) == max(-rho*current, a)-r*b
                    assert miss <= (1-p)*(1-p*r)**2+p*max(0, 3-final)
                    samples.append((float(a), float(b), float(r-rho)))

    def mean(values):
        return sum(values)/len(samples)

    x, y, delta = zip(*samples)
    sx, sy, sd = (sqrt(mean(v*v for v in values)) for values in (x, y, delta))
    bias = (abs(mean(x))+abs(mean(y))+sd*(sy+.1))/.4
    assert sd <= (sx+sy)/.3 and mean(delta) >= -bias
    print("nested surrogate and hypergeometric controls", len(samples))


def crossing(stages, price_ns, ticks, linear, *, fejer=False, shared=None):
    """Conditional schedule, keeping the old sieve times plus one setup day and a stride premium."""
    assert shared is None or fejer
    sigma = SIGMA/4 if fejer else SIGMA
    final_sigma = FINAL_SIGMA/4 if fejer else FINAL_SIGMA
    squares = direct.HEIGHT-2
    overhead = direct.TICKS+720*linear*(direct.TICKS//1000)
    primary = squares*ticks+overhead
    replay = (direct.HEIGHT-2)*148_664_943+direct.TICKS+1080*linear*(direct.TICKS//1000)
    reserve = 75*direct.DAY+replay
    p = direct.GAMMA_EXP*stages[-1].log_b/(direct.HEIGHT*direct.LN2)
    times = []
    miss = []
    for stage in stages:
        t = stage.log_b
        count = D(stage.cutoff)/t*(1+D("1.5")/t)
        times.append(stage.ticks+direct.DAY+ceil(10*price_ns*count))
        upper = D("1.012")*3/(D("1.781")*inverse_lower(t))+D(2**BITS)/H
        assert LOW < upper < D(".058")
        ratio = LOW/upper
        if shared is not None:
            q = direct.ratio(stages[-1].log_b, stage)
            common = D(shared[stage.cutoff.bit_length()-1])/UNIT
            loss = D(".01156")+D(2**BITS)/H/D(".03597370")
            ratio = q*(1-loss)/(1-q*common)
            assert LOW/upper < ratio < 1
        miss.append(1-p*ratio)
    assert all(x < y for x, y in zip(times, times[1:]))
    assert all(x >= y for x, y in zip(miss, miss[1:]))
    deviation = (sigma+final_sigma)/LOW
    bias = (D(2)/2**38+deviation*sigma)/LOW
    if shared is not None:
        bias += D(".015")*deviation
    # Worst loss in the bound from one extra launch, in units of p.
    headroom = LOW-D(direct.CAP)/S
    penalty = bias/(1-p)+p*direct.CAP*deviation**2+final_sigma**2/(4*headroom**2)
    assert penalty+D(1)/(2**128*p) < D(".003")
    assert (1-p)**direct.CAP*LOW/D(".058") > D(".26")

    def score(day, step=primary):
        counts = [(day*direct.DAY-reserve-time)//step for time in times]
        total, late = counts[0], counts[-1]
        early = total-late
        assert 0 <= late <= total <= direct.CAP
        product = D(1)
        for q, a, b in zip(miss, counts, counts[1:]):
            if a > b:
                product *= q**(a-b)
        errors = product*(1+p*early*bias/(1-p))+(p*early*deviation)**2/2
        shortage = p*S*final_sigma**2/(4*(LOW-D(total)/S))
        loss = shortage+D(".002002")+D(total+1)/2**128
        return 1-(1-p)**late*errors-loss, total, late

    lo = (times[-1]+reserve+direct.DAY-1)//direct.DAY
    hi = (times[0]+direct.CAP*primary+reserve)//direct.DAY
    assert lo < hi and score(lo)[0] < D(".5") < score(hi)[0]
    while lo+1 < hi:
        mid = (lo+hi)//2
        if score(mid)[0] < D(".5"):
            lo = mid
        else:
            hi = mid
    before = score(lo)[0]
    after, total, late = score(hi)
    assert before < D(".5") <= after
    print("extra ns, square ticks, linear ms, days, years, total, late, adjacent scores",
          price_ns, ticks, linear, hi, hi/365.25, total, late, float(before), float(after))
    if linear:
        return

    # Allow all slower launches to idle. The comparison holds proof and publication fixed.
    target = 99_897_176
    earliest = (target*direct.DAY-reserve-times[0])//(direct.CAP+1)+1
    fast = upward(earliest-overhead, squares)
    slow = ticks
    assert earliest > 2_200_000*direct.TICKS
    while fast+1 < slow:
        mid = (fast+slow)//2
        if score(target, squares*mid+overhead)[0] >= D(".5"):
            fast = mid
        else:
            slow = mid
    assert score(target, squares*fast+overhead)[0] >= D(".5")
    assert score(target, squares*slow+overhead)[0] < D(".5")
    print("dense 18M deadline, passing/failing ticks, required % saving",
          target, fast, slow, 100*(1-fast/ticks))

    target = 50_348_054
    if target*direct.DAY < times[-1]+reserve:
        print("9M deadline precedes final publication plus reserve")
    else:
        net, attempts, _ = score(target, 2_200_000*direct.TICKS)
        print("9M deadline at the launch floor, net and attempts", float(net), attempts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    shared = interval_bounds()
    stride_bounds()
    subtree_controls()
    progression_controls()
    frequency_controls()
    nested_controls()
    grid = releases(PLANS[0], 8, direct.LAST)
    assert len(grid) == 2219 and grid[-1].cutoff == 1448*2**57
    for premium in (0, 250, 300):
        for ms in (0, 1):
            crossing(grid, premium, 133_798_448, ms)
    print("Fejer only")
    crossing(grid, 300, 133_798_448, 0, fejer=True)
    print("Fejer plus joint sieve")
    for premium in (0, 300):
        for ms in (0, 1):
            crossing(grid, premium, 133_798_448, ms, fejer=True, shared=shared)
