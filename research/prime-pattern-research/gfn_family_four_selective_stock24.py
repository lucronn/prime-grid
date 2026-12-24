"""Independent timing ceiling and a necessary density for selective extensions."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, floor
from pathlib import Path


N = 2675
A, B = 4_442_222, 585_447
FRACTION = F(688760, 10**6)
W0, LAST = 372_254_930_210, 1 << 39
K = (1_547_383, 1_563_021)
RECEIPTS = (
    ("gfn_family_four_filter.txt", "e3af6f997727a02ecef75a246e408e9633a033a0312dd6992ce0ca140d8a5745"),
    ("gfn_family_four_filter_repeat.txt", "d4af42ba649c8f62b6a01bd4a266dff6a744fd5b7c169d81a4a20ae3c1615655"),
)
DEFERRED = (
    ("gfn_family_four_deferred.txt", "fe42e9d3fa0d1e741b0cc8c2bec9791d1308788e9a2925a087f385f0d234630b"),
    ("gfn_family_four_deferred_repeat.txt", "8ee88c047d8fe5fb1e2552c822bd5ce38168028bdaaa8d24faab168e5dc2469e"),
)


def density(k, fraction):
    # A concrete window using fewer than 2*N*FRACTION*m/k keys must exist.
    t0 = k/(N*N*fraction)
    required = k/(fraction*(A*fraction+B))
    low = floor(2*N*t0)+1
    high = ceil(2*N*fraction)-1
    minimum = F(1)
    for keys in range(1, 2*N+1):
        t = F(keys, 2*N)
        m = floor(k*t/fraction)+1
        if m > min(k, keys**2//4):
            continue
        assert low <= keys <= high
        addresses = floor(A*t*t+B*t)
        assert m > required*addresses
        minimum = min(minimum, F(m, addresses))
    print("Quota, necessary key range, continuous and integer density floors",
          k, low, high, float(required), float(minimum))
    # Under the stated joint inclusion condition, with probability >= 1-exp(-3750)
    # per rectangle, m <= rho*addresses + N*t*sqrt(3750/2).
    slack = 44
    assert 2*slack**2 >= 3750 and 2**(2*N)*D(-3750).exp() < D("1e-10")
    max_rate = (k/fraction-N*slack)/(A*fraction+B)
    assert max_rate < required
    print("Sufficient joint-probability base, slack, .55 passes",
          float(max_rate), slack, F(55, 100) < max_rate)


def timings(receipts):
    for name, expected in receipts:
        raw = Path(__file__).with_name(name).read_bytes()
        assert sha256(raw).hexdigest() == expected
        ns = {0: [], 2: []}
        for line in raw.decode("ascii").splitlines():
            if line.startswith("SETUP "):
                setup = max(D(".353919623"), D(line.split()[-1]))*1000
            if not line.startswith("TRIAL "):
                continue
            fields = line.split()
            start, size, arm = map(int, fields[2:5])
            if size == 1 << 22 and 5 << 58 <= start < 1 << 61 and arm in ns:
                ns[arm].append(int(fields[-1].replace(".", "")))
        assert len(ns[0]) == len(ns[2]) == 2
        rate = D("70.374079")*sum(ns[2])/sum(ns[0])
        yield rate, setup


def correction(w):
    degree = 1 << 23
    x = D(w << 46)
    pi = D("3.141592653589793238462643383279502884197169399375105820974944592")
    u = x.ln()
    disc = (2*degree*(degree.bit_length())+(159 << 21))*D(2).ln()
    intercept = (1/(2*pi)+2/u)*disc+2*degree
    slope = 2*degree*(1/(8*pi)+2/u**2)
    majorant = (3+2/u)*intercept+(3*u+6+4/u)*slope
    error = majorant/x.sqrt()+(intercept+256*D(2).ln()*slope)/(1 << 128)
    error += 2*degree/x+2*degree**2/(x-2*degree-1)
    return ceil(error*10**6)


def jumps():
    # Independently locate the first endpoint attaining each correction.
    starts = [W0]
    for ppm in range(92, 76, -1):
        a, b = W0, LAST
        while b > a+1:
            mid = (a+b)//2
            if correction(mid) > ppm:
                a = mid
            else:
                b = mid
        assert correction(a) == ppm+1 and correction(b) == ppm
        starts.append(b)
    return list(zip(starts, [w-1 for w in starts[1:]]+[LAST], range(93, 76, -1), strict=True))


def bound(k, tariff, setup, runs, *, base=W0, fraction=FRACTION):
    # The most optimistic possible marginal log-hazard gain is rounded
    # up again here. Use h0 >= p0 and 1/(1-p85) < 1.0000005.
    assert (W0-1)**16 < 1 << (1351-46*16) <= W0**16
    assert D("1.782")*85/332193014 < 1-1/D("1.0000005")
    primary = D("21.381572292")*86_400_000
    cost = tariff*25*fraction.numerator/(16*fraction.denominator)+setup/64
    b0 = 46+D(base).ln()/D(2).ln()
    original = correction(base)
    scale = k*primary*333190974*D("1.0000005")/(332193014*(10**6-original)*b0)
    best = 0
    for lo, hi, ppm in runs:
        if hi < base:
            continue
        lo = max(base, lo)
        # The concave bound's maximum over integers is by a stationary
        # neighbor or an endpoint. Assess both adjacent integers directly.
        optimum = scale*(10**6-ppm)/(D(2).ln()*cost)
        for w in (lo, hi, floor(optimum), ceil(optimum)):
            if lo <= w <= hi:
                b = 46+D(w).ln()/D(2).ln()
                value = scale*((10**6-ppm)*b-(10**6-original)*b0)
                best = max(best, value-cost*(w-base)+setup+1000)
    return best/31_557_600_000


def deferred(runs):
    fixed = 1-(1-F(412911+415469+412826+421805, 429338+431957+429377+439814))*N/227
    for panel, (rate, setup) in enumerate(timings(DEFERRED), 8):
        cases = [(1353, K[0]-2293, 91899)]
        cases.append((1354, K[1]-3472, 92810) if panel == 8 else (1353, K[1]-2316, 92815))
        for tick, k, quote in cases:
            base = ceil(D(2)**(D(tick)/16-46))
            assert (base-1)**16 < 1 << (tick-46*16) <= base**16
            width = ((D(B*B+4*A*k).sqrt()-B)/(2*A))
            fraction = F(floor(10**12*width), 10**12)
            assert A*fraction**2+B*fraction <= k
            times = [FRACTION, fraction, fixed+(1-fixed)*fraction, F(1)]
            limits = [bound(k, rate, setup, runs, base=base, fraction=f) for f in times]
            print("Deferred panel, bits, jobs, raw, setup, key share, four years bounds",
                  panel, tick/16, k, round(rate, 7), setup, float(fraction),
                  *(round(t, 7) for t in limits))
            lo, hi = 1, 10**6
            while lo+1 < hi:
                mid = (lo+hi)//2
                years = bound(k, rate, setup, runs, base=base, fraction=F(mid, 10**6))
                if years < D(quote)/1000:
                    hi = mid
                else:
                    lo = mid
            tick_share = F(hi, 10**6)
            assert bound(k, rate, setup, runs, base=base, fraction=tick_share) < D(quote)/1000
            print("Deferred sufficient fraction", float(tick_share))
            density(k, tick_share)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    with localcontext(prec=68):
        segments = jumps()
        for i, k in enumerate(K):
            density(k, FRACTION)
            for index, (rate, setup) in enumerate(timings(RECEIPTS)):
                years = bound(k, rate, setup, segments)
                print("Yield index, panel and independently bounded years", i, index+8, round(years, 8))
                assert years < (D("92.073243") if i == 0 else D("92.986794"))
        deferred(segments)
        # Same one-row rates, fully correlated survival, marginal bound fails jointly.
        assert F(1, 2) <= F(55, 100) and F(1, 2) > F(55, 100)**2
