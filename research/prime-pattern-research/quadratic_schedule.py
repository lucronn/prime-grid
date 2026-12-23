"""Exact hit-only bounds and arithmetic-progression parity schedules."""

from fractions import Fraction as F
from itertools import combinations
from math import comb

from quadratic_queries import LIVE, SIZE
from structure import primes_through

MEANS = (F(3, 2), F(11, 5))
FALSE = F(1, 3_000_000)
LOSS = F(1, 2**100)


def touch(n, k, h):
    return 1-F(comb(n-k, h), comb(n, h))


def envelope(n, k):
    return (21*touch(n, k, 2)+26*touch(n, k, 3))/80


def quadratic_bound(rates, collision=F(0)):
    c, d = rates[2:4]
    a, b = c-d/3, c/2-d/3
    assert a-6*b <= 0 and b > 0
    for h in range(1, 7):
        assert a*h-b*h*(h-1) <= rates[h]
    return [a*t-F(11, 10)*(b+collision/2)*t*t for t in MEANS]


def minimax(n):
    lo, hi = 0, n
    while hi-lo > 1:
        mid = (hi+lo)//2
        if envelope(n, mid) < F(1, 2):
            lo = mid
        else:
            hi = mid
    k = hi
    two, three = [touch(n, k, h) for h in (2, 3)]
    # If an all-zero root also has zero first answer, a half has at least four hits.
    rates = [0, F(k, n), two, three]
    for h in range(4, 7):
        rates.append(three-2*comb(h, 4)*F((k+1)//2, n)**3)
    low, high = quadratic_bound(rates)
    assert low == envelope(n, k) > F(1, 2)+LOSS and high >= low
    assert envelope(n, k-1) < F(1, 2)
    print("Anonymous pool, optimal k, preceding and achieved probability, seconds/position",
          n, k, float(envelope(n, k-1)), float(low), 26_935_000/(k-1))


def parity_bound(rho):
    a, b = (5-3*rho)/8, (1+rho)/8
    assert a-5*b <= 0
    for h in range(1, 6):
        chance = 1 if h % 2 else 1-(h-1)*rho
        assert a*h-b*h*(h-1) <= chance
    return [a*t-b*F(11, 10)*t*t-FALSE-LOSS for t in MEANS]


def moduli(limit):
    result = {}
    for p in primes_through(limit):
        q = p
        while q <= limit:
            result[q] = (p**1000).bit_length()-1
            q *= p
    return result


def weighted_schedule():
    choices = moduli(113)
    weight = sum(choices.values())
    rho = F((LIVE**1000).bit_length(), weight)
    bounds = parity_bound(rho)
    assert min(bounds) > F(1, 2)
    calls = max(q-1+((LIVE-1)//q).bit_length() for q in choices)
    average = sum(w*(q-1+((LIVE-1)//q).bit_length()) for q, w in choices.items())/weight
    print("Prime-power options, weight, maximum collision, calls worst/mean, endpoint bounds",
          len(choices), weight, float(rho), calls, average, *map(float, bounds))
    for delta in (1, 2, 360360, 12_252_240, LIVE-1):
        assert sum(w for q, w in choices.items() if delta % q == 0) <= weight*rho
    # Verify the sharp anonymous lower bound's extremal distribution.
    assert (2*21+3*26, 2*21+6*26) == (120, 198)
    counts = [(LIVE+j)//16 for j in range(16)]
    pair = F(sum(n*(n-1) for n in counts), LIVE*(LIVE-1))
    assert pair <= F(1, 15)
    print("Uniform 16-bucket pair rate and lower estimate",
          float(pair), float(min(parity_bound(F(1, 15)))))


def interval_count(left, right, r, modulus):
    return (right-1-r)//modulus-(left-1-r)//modulus


def exchangeable_bounds(false_risk=FALSE):
    # These residue classes are disjoint for any interval of signed indices.
    specs = [(2*r, 24) for r in range(10)]+[(3, 20), (7, 20), (1, 16)]
    assert all(sum((i-r) % m == 0 for r, m in specs) <= 1 for i in range(240))
    left, right = -(LIVE//2), (LIVE+1)//2
    lengths = [interval_count(left, right, r, m) for r, m in specs]
    assert sum(lengths) < LIVE and lengths[-1] <= 2**20
    # The first nonzero answer is located by halving. Split the implicit class
    # into the disjoint pieces that would be tested on its all-zero path.
    calls = max(j+1+(v-1).bit_length() for j, v in enumerate(lengths[:-1]))
    calls = max(calls, len(lengths)-1+(lengths[-1]-1).bit_length())
    total = sum(lengths)
    tail = lengths.pop()
    while tail > 1:
        lengths.append(tail//2)
        tail -= lengths[-1]
    lengths.append(1)
    empty = 1-F(total, LIVE)
    same = sum(F(n, LIVE)**2 for n in lengths)
    rates = [0, 1-empty, 1-empty**2-same, 1-empty**3-3*empty*same]
    rates.extend(1-empty**h-comb(h, 2)*same for h in (4, 5, 6))
    # Negative lower bounds can always be raised to zero.
    rates = [max(F(0), v) for v in rates]
    bounds = [v-false_risk-LOSS for v in quadratic_bound(rates, F(1, LIVE))]
    assert min(bounds) > F(1, 2) and calls == 32
    return total, calls, same, bounds


def exchangeable():
    total, calls, same, bounds = exchangeable_bounds()
    print("Exchangeable sample, calls, pair mass, endpoint bounds",
          total, calls, float(same), *map(float, bounds))
    return total, calls


def tiny_schedules():
    checked = 0
    for n in (7, 11, 15):
        choices = moduli(19)
        for h in range(1, 6):
            for hits in combinations(range(n), h):
                for q in choices:
                    classes = [list(range(r, n, q)) for r in range(min(n, q))]
                    classes.sort(key=len)
                    chosen = classes[-1]
                    visits = 0
                    for group in classes[:-1]:
                        visits += len(group)
                        if sum(i in hits for i in group) % 2:
                            chosen = group
                            break
                    odd = any(sum(i in hits for i in group) % 2 for group in classes)
                    while len(chosen) > 1:
                        first = chosen[1::2]
                        visits += len(first)
                        chosen = first if sum(i in hits for i in first) % 2 else chosen[::2]
                    assert visits <= n-1 and (not odd or chosen[0] in hits)
                    checked += 1
    print("Exhaustive reduced schedules", checked)


if __name__ == "__main__":
    minimax(SIZE)
    minimax(LIVE)
    weighted_schedule()
    exchangeable()
    tiny_schedules()
