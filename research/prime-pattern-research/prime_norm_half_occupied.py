"""Signed secant occupancy, collisions within a label and finite workload bounds."""

from array import array
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, compress, product
from math import gcd, isqrt

from prime_cache_edges import mean
from prime_norm_half_jump import positive
from prime_norm_half_mix import price
from structure import primes_through


K = 166_096_420
WIDTHS = 4_194_303, 1_896_083, 1_896_083
TOTAL = sum(WIDTHS)


def packed_primes(limit):
    """Stream blocks of odd integers into the existing directed mean calculation."""
    primes = array("I", [2])
    base = primes_through(isqrt(limit))[1:]
    for start in range(3, limit+1, 2**19):
        block = range(start, min(start+2**19, limit+1), 2)
        flags = bytearray([1])*len(block)
        for p in base:
            if p*p > block[-1]:
                break
            j = max((p*p-start)//2, (-start*((p+1)//2)) % p)
            flags[j::p] = bytes(len(range(j, len(block), p)))
        primes.extend(compress(block, flags))
    return primes


def cost():
    assert list(packed_primes(530_000)) == primes_through(530_000)
    wheel = packed_primes(2**25)
    lo, hi = mean(wheel)
    assert len(wheel) < 2**22 and hi < F("1.01")
    print("wheel count, mean bracket times 10^18", len(wheel),
          int(lo*10**18), int(hi*10**18)+1)
    print("records times 10^8", int(lo*TOTAL*10**8), int(hi*TOTAL*10**8)+1)
    base = price(WIDTHS[0], WIDTHS[1])-F(1, 2**80)
    for t in (224, 256, 320):
        # Same-label ordered pairs plus all pairs of distinct slots.
        risk = F(1, 2**(t//2-97))+F(1, 2**(t-49))
        print("key bits, risk below, two-key net above", t, float(risk),
              int((base-risk)*10**12)/10**12)
        if t == 320:
            assert risk < F(1, 2**60)
    for cap in (2**32, 2**33, 2*TOTAL):
        net = base-risk
        if cap != 2*TOTAL:
            net -= TOTAL*hi/cap
        print("cap, packed bytes, net floor, ms/record", cap, (cap*343+7)//8,
              int(net*10**12)/10**12, *(round(1000*x/cap, 4) for x in (16_192_834, 17_719_388)))
    print("expected tagged bytes below", int(TOTAL*hi*343/8)+1)


def margins():
    # Complete norm intervals and the two second moments.
    assert (1 << 29) > 2*K+1
    assert 16+2*6*16*2**56 < 2**64
    assert 2*(2*(320+2)+1)*2 < 2**12
    assert 2**12*2**56 < 2**224
    assert 2*2**34*2*2**29*2**8*TOTAL < 2**97
    assert 4*TOTAL**2 < 2**49
    assert F(969, 1000)*F(".03240017066179")/8 > F(1, 256)
    # Error from the largest allowed even coefficient in the incomplete conic count.
    dmax = K-48_000_000
    assert 2*K-dmax-320-dmax > (dmax+1)//2+1400
    assert 18+2*644+2*28+8 < 1400
    assert 256*2**11 < 2**(224//2)
    assert 2**20*2**90 < 2**200 and 434-200 > 90
    assert TOTAL < 2**23 and 2*TOTAL*343 < 2**33


def signed(limit):
    records = defaultdict(list)
    for x in range(1, isqrt(limit//4)+1, 2):
        x = x if x % 4 == 1 else -x
        for y in range(1, isqrt((limit-4*x*x)//3)+1, 2):
            n = 4*x*x+3*y*y
            if n % 96 == 31:
                y = y if y % 16 == 3 else -y
                assert y % 16 == 3
                records[n].append(((x-1)//4, (y-3)//16))
    return records


def check_pair(n, left, right, scale, stats):
    r, s = left
    u, v = right
    assert (u-r) % scale == (v-s) % scale == 0
    g = gcd(u-r, v-s)//scale
    a, b = (u-r)//(scale*g), (v-s)//(scale*g)
    c = gcd(a, 3*b)
    x, y = 1+4*r+2*scale*g*a, 3+16*s+8*scale*g*b
    assert a*x+3*b*y == 0 and c in (1, 3)
    h = -c*y//a
    assert (x, y) == (3*b*h//c, -a*h//c) and h % 2
    first = (a*a+12*b*b)//c
    second = 16*c*scale**2*g*g+3*h*h//c
    assert n == first*second
    stats["content "+str(c)] += 1
    stats["ignoring content fails"] += n != (a*a+12*b*b)*(16*scale**2*g*g+3*h*h)


def points():
    limit = 2**19
    rows = signed(limit)
    direct = positive(limit)
    stats = Counter()
    for n in range(31, limit+1, 96):
        pairs = rows[n]
        k = (n.bit_length()+1)//2
        assert len(pairs) == direct[n]
        stats["labels"] += 1
        stats["representations"] += len(pairs)
        for t in range(k-2):
            scale = 2**t
            bins = Counter(r % scale for r, s in pairs)
            if t == k-3:
                assert len(bins) == len(pairs)
            collisions = 0
            for left, right in combinations(pairs, 2):
                if (left[0]-right[0]) % scale == 0:
                    check_pair(n, left, right, scale, stats)
                    collisions += 1
            assert 2*collisions == sum(x*(x-1) for x in bins.values())
            assert len(pairs)-len(bins) <= collisions
            stats["partitions"] += 1
            stats["wrong sign"] += bins != Counter(((abs(1+4*r)-1)//4) % scale for r, s in pairs)
    assert all(stats[key] for key in ("content 1", "content 3", "wrong sign", "ignoring content fails"))
    print("points", dict(stats))
    return rows


def panels(rows):
    stats = Counter()
    for delta, origins in product((5, 7, 9, 11), product(range(4), repeat=3)):
        labels = [127+480*(a+i*delta) for a, size in zip(origins, (4, 2, 2)) for i in range(size)]
        for bits in range(1, 7):
            scale = 2**bits
            keys = [[r % scale for r, s in rows[n]] for n in labels]
            counts = Counter(x for slot in keys for x in slot)
            within = sum(len(slot)-len(set(slot)) for slot in keys)
            across = sum(map(lambda slot: len(set(slot)), keys))-len(counts)
            assert within+across == sum(counts.values())-len(counts)
            stats["repeated labels"] += len(set(labels)) < len(labels)
            stats["within-slot collisions"] += within
            stats["across-slot collisions"] += across
            for slot in keys:
                cap = min(2, len(set(slot)))
                mismatch = (cap == 1) != (len(slot) == 1)
                assert not mismatch or len(set(slot)) < len(slot)
                stats["two-key errors"] += mismatch
                stats["one-key errors"] += len(slot) > 1
            stats["panels"] += 1
    assert 0 < stats["two-key errors"] < stats["one-key errors"]
    print("panels", dict(stats))


def moments():
    stats = Counter()
    for t in range(4):
        for a, b in ((1, 12), (3, 4), (3, 16*4**t), (1, 48*4**t)):
            values = Counter(a*x*x+b*y*y for x, y in product(range(-21, 22), range(-16, 17)))
            del values[0]
            for q in (8, 16, 32, 64, 128):
                counts = Counter()
                for n, count in values.items():
                    counts[n % q] += count
                assert sum(counts.values()) == 43*33-1
                assert sum(c*c for c in counts.values()) <= ((max(values)+q-1)//q)*sum(c*c for c in values.values())
                for target in (1, 3, 7):
                    direct = sum(counts[i]*counts[target*pow(i, -1, q) % q] for i in range(1, q, 2))
                    assert direct <= sum(v*v for i, v in counts.items() if i % 2)
                    stats["pair bounds"] += 1
                stats["nonuniform"] += len(set(counts.values())) > 1
    print("moments", dict(stats))


if __name__ == "__main__":
    margins()
    panels(points())
    moments()
    cost()
