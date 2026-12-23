"""Check pair local factors and moment-based search budgets at the TF45 wheel."""

from fractions import Fraction
from itertools import combinations
from math import ceil, isqrt, log, prod, sqrt

HEIGHT = 332_192_807
WIDTH = 2048
BOUND = 1 << 45
SLOTS = 1 << 26
P_LO, P_HI = .0665848, .0666197
RATE_LO = 3.6999/(HEIGHT*log(2))
RATE_HI = 3.7003/(HEIGHT*log(2)+log(31/32))
ROOT_DAYS = 5.83356e11*.85106e-6/86400


def local_controls():
    length = 11
    for width in (3, 5, 8):
        k = 3*width+7
        d = k-width
        checks = adverse = collisions = 0
        for p in range(length+1, 258):
            if any(p % v == 0 for v in range(2, isqrt(p)+1)):
                continue
            roots = {u for u in range(p)
                     if ((1+((9+18*u) << (d-1)))**2-(1 << (2*k+3))) % p == 0}
            assert len(roots) == (2 if p % 8 in (1, 7) else 0)
            for h in range(1, length):
                overlap = len(roots & {(u-h) % p for u in roots})
                assert overlap == (((18*h)**2-(1 << (2*width+7))) % p == 0)
                adverse += overlap != (((18*h)**2-(1 << (2*width+5))) % p == 0)
                ratio = Fraction(p*(p-2*len(roots)+overlap), (p-len(roots))**2)
                assert ratio <= 1+Fraction(overlap, p)
                assert ratio >= 1-Fraction(4, (p-2)**2)
                checks += 1
                collisions += overlap
        assert adverse and collisions
        print("Width, comparisons, collisions, dropped-four errors", width, checks,
              collisions, adverse)


def subsets():
    checks = 0
    for length in range(1, 12):
        for marked in range(length+1):
            pairs = marked*(marked-1)
            assert marked-pairs <= (marked % 2) <= (marked > 0)
            assert 4*marked-pairs <= 6*(marked > 0)
            for size in range(1, length+1):
                choices = list(combinations(range(length), size))
                odd = sum(sum(i < marked for i in selected) % 2 for selected in choices)
                hits = sum(selected[0] < marked for selected in choices)
                assert hits*length >= size*(marked > 0)*len(choices)
                assert odd*length >= (marked-pairs)*size*len(choices)
                if marked == 1:
                    assert odd*length == size*len(choices)
                checks += 1
    print("Subset and parity controls", checks)


def moments(length, tolerance):
    # Hypotheses are on aggregate first and second factorial moments only.
    first = (1-tolerance)*length*RATE_LO
    wheel = length**2+length/P_LO**2
    second = (1+tolerance)*RATE_HI**2*wheel*(1+3e-12)
    return first, second


def thinning(length, cap):
    # Account for both rounding directions on finite starts.
    mean_upper = length*(P_HI+1e-18)
    gap = cap-mean_upper
    assert gap >= 0
    variance = length+length**2*1e-18
    return (sqrt(variance+gap*gap)-gap)/(2*cap)


def proof(linear):
    return ((HEIGHT+7*WIDTH+4)*.0066899224+(HEIGHT+19*WIDTH+17)*linear)/86400


def full_scan():
    cap = ceil(SLOTS*(P_HI+1e-18))
    loss = thinning(SLOTS, cap)
    for tolerance in (0., .01):
        first, second = moments(SLOTS, tolerance)
        bound = (4*first-second)/6-loss
        print("Full scan tolerance, cap, moments, thinning, success floor",
              tolerance, cap, first, second, loss, bound)
    print("Full scan T4 years", [(75+9.235+(cap+1)*proof(f))/365.25
                                 for f in (0., .001)])


def schedule(blocks, adjusted=False):
    caps = [1 << (22-min(i+1, blocks-1)) for i in range(blocks)]
    lengths = [int(cap/P_HI) for cap in caps]
    if adjusted:
        lengths = [31_320_000, 15_660_000, 7_830_000, 7_830_000]
    costs = [thinning(t, m) for t, m in zip(lengths, caps)]
    depth = max(min(j+1, blocks-1)+m.bit_length()-1 for j, m in enumerate(caps))
    assert depth == 22 and sum(caps) == 1 << depth
    print("Blocks, lengths, losses", blocks, lengths, costs)
    for tolerance in (0., .01):
        chances = []
        for length, loss in zip(lengths, costs):
            first, second = moments(length, tolerance)
            chances.append(first-second-loss)
        floor = 1-prod(1-p for p in chances)
        print("Error, individual floors, total, after .002 total errors",
              tolerance, chances, floor, floor-.002)
    sieve = blocks*9.235
    print("Sieve days, days per answer", sieve,
          [(290-sieve-2*proof(f))/depth for f in (0., .001)])


if __name__ == "__main__":
    local_controls()
    subsets()
    exceptional = (2*WIDTH+7)//45
    assert (18*SLOTS)**2 < 1 << (2*WIDTH+7)
    assert (1+Fraction(1, BOUND))**exceptional < 1+Fraction(3, 10**12)
    print("Exceptional primes, one-scan root days", exceptional, ROOT_DAYS)
    full_scan()
    for count in (2, 3, 4):
        schedule(count)
    schedule(4, adjusted=True)
