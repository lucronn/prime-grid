"""A final-proposal bound for a message sent before the middle bits."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, gcd, isqrt, prod

from prime_norm_prefix import H, K_BITS, L, rates


SCALE = 10**6
SINGLE = 281_715


def excess():
    """Categorical maxima in exact units of SCALE**3, up to row symmetry."""
    v = SINGLE
    mass = [v, v, v, SCALE-3*v]
    unused = [SCALE-j*v for j in range(4)]+[0]
    two = SCALE*(SCALE**2-(SCALE-v)**2)
    best = (0, "")
    count = 0
    indices = [0, 0, 0]
    gains = [[], [], []]

    def visit(word):
        nonlocal best, count
        if len(word) == 12:
            count += 1
            extra = 0
            for first, second in product(gains[0], gains[1]):
                gap = two-first-second
                assert gap >= 0
                for third in gains[2]:
                    if third > gap:
                        extra += third-gap
            if extra > best[0]:
                best = extra, word
            return
        for j in range(3):
            if indices[j] == 4:
                continue
            score = mass[indices[j]]*unused[indices[j-1]]*unused[indices[j-2]]
            indices[j] += 1
            gains[j].append(score)
            visit(word+str(j))
            gains[j].pop()
            indices[j] -= 1
            if not indices[j]:
                break

    visit("")
    assert count == 5775
    numerator = 2*(SCALE-v)*(SCALE-2*v)*SCALE
    assert best[0] == numerator
    print("orders, maximizing witness, excess", count, best[1], float(F(numerator, SCALE**3)))
    return F(numerator, SCALE**3)


def physical():
    additive = excess()
    v = F(SINGLE, SCALE)
    assert rates()[1] < v
    log2 = F(".69314")
    # Extra wheel loss in the second harmonic variable.
    x = F(H//2+401, 25*(2**25-1))
    assert x < F(".2") and sum(x**i/factorial(i) for i in range(8))+2*x**8/factorial(8) < F("1.23")
    assert K_BITS-128-2*83_048_000 >= 690
    pair = F("7.15e-13")
    assert 2*31**2*F("1.23")*(1+F(1, 2**690))/(83_048_000*log2)**2 < pair
    assert F("1.782")*25*F(".69315")*(1+1/(2*(25*log2)**2)) < 31
    collision = v/L+L*pair
    small = 3*(v/2**28+collision)
    assert small < F(".002215")**2
    one = (1-(1-2*v)**3+3*L*pair)/2
    two = 1-(1-v)**2
    root = F(".002215")
    assert 3*collision < root**2
    cap = two+additive/64+root
    assert cap < F(".497") and two+additive/32 > F(".503")
    print("pair, row collision, 100 bits, one anchor bit omitted per row",
          float(pair), float(collision), float(small)**.5, float(one))
    print("two-row ceiling, 378-bit upper, five-bit comparison",
          float(two), float(cap), float(two+additive/32))


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def toy_sieve():
    stats = Counter()
    for cut, h in product((11, 17, 31, 61), (1, 7, 13, 35, 77, 105)):
        primes = [p for p in range(7, cut+1) if prime(p)]
        weights = {1: F(1)}
        for p in primes:
            roots = {x for x in range(p) if (127+480*x)*(127+480*(x+h)) % p == 0}
            assert len(roots) == 1+(h % p != 0)
            stats["single root"] += len(roots) == 1
            weights.update({d*p: w*F(len(roots), p-len(roots))
                            for d, w in weights.items() if d*p <= cut})
        grouped = defaultdict(F)
        for u in range(1, cut+1):
            if gcd(u, 30) != 1:
                continue
            for t in range(1, cut//u+1):
                if gcd(t, 30*h) == 1:
                    radical = prod(p for p in primes if u*t % p == 0)
                    grouped[radical] += F(1, u*t)
        assert all(amount <= weights[d] for d, amount in grouped.items())
        stats["radicals"] += len(grouped)
        length = 512
        survivors = paired = 0
        for a in range(length):
            n, other = 127+480*a, 127+480*(a+h)
            survives = all(n*other % p for p in primes)
            hit = prime(n) and prime(other)
            assert survives or not hit
            survivors += survives
            paired += hit
        assert survivors*sum(weights.values()) <= length+cut**2
        stats["simultaneous primes"] += paired
        stats["sieve comparisons"] += 1
    print("sieve", dict(stats))


def toy_contexts():
    # Two low bits of a, one of b. Each context has 8*4 middle completions.
    contexts = list(product(range(4), range(2)))
    middles = list(product(range(8), range(4)))
    labels = {(i, j): [127+480*(x+4*a+t*(33+y+2*b)) for t in range(4)]
              for i, (x, y) in enumerate(contexts) for j, (a, b) in enumerate(middles)}
    prime_values = {n: prime(n) for row in labels.values() for n in row}
    table = {key: [prime_values[n] for n in row] for key, row in labels.items()}
    coincident = cross = 0
    for i, j in combinations(range(8), 2):
        shifts = [y-x for x, y in zip(labels[i, 0], labels[j, 0])]
        assert shifts.count(0) <= 1
        coincident += shifts.count(0)
        for t in range(len(middles)):
            assert shifts == [y-x for x, y in zip(labels[i, t], labels[j, t])]
            cross += sum(x*y for x, y in zip(table[i, t], table[j, t]))
    assert coincident and cross

    def inspect(buckets):
        checks = 0
        for bucket in buckets.values():
            size = len(bucket)
            counts = [Counter(row[j] for row in bucket) for j in range(3)]
            for j, weights in enumerate(counts):
                for t in range(len(middles)):
                    for i in range(4):
                        live = [w for x, w in weights.items() if table[x, t][i]]
                        value = sum(live)
                        off = sum(a*b for a, b in combinations(live, 2))*2
                        maximum = max(live, default=0)
                        assert (value-maximum)**2 <= off
                        assert value**2 == off+sum(w*w for w in live)
                        assert value == sum(table[row[j], t][i] for row in bucket)
                        checks += 1
            assert all(sum(w.values()) == size for w in counts)
        return checks

    tuples = list(product(range(8), repeat=3))
    buckets = defaultdict(list)
    for i, row in enumerate(tuples):
        buckets[(i*i+3*i) % 19].append(row)
    assert len({len(cell) for cell in buckets.values()}) > 1
    for j in range(3):
        assert sum(sum(w*w for w in Counter(row[j] for row in cell).values())/F(len(cell))
                   for cell in buckets.values()) <= len(buckets)*8**2
    checks = inspect(buckets)
    # A middle-dependent encoder can use a single bit to reveal a row event.
    for x in range(8):
        events = [any(table[x, t]) for t in range(len(middles))]
        if 0 < sum(events) < len(middles):
            assert all(any(table[x, t]) for t in range(len(middles)) if events[t])
            break
    else:
        raise AssertionError("the middle-dependent control must change the event")
    print("outer pairs, coincident slots, paired hits, bucket sizes, weighted tests",
          comb(len(contexts), 2), coincident, cross, sorted(map(len, buckets.values())), checks)


if __name__ == "__main__":
    physical()
    toy_sieve()
    toy_contexts()
