"""Check low-transcript secant capture with exact wheel and clipping controls."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt

from flint import fmpz

from prime_norm_half_jump import address, first, second
from prime_norm_half_rounds import LOW, WHEEL
from prime_norm_prefix import H, K_BITS


K = 13
CLASS = 2**(K-3)
WHEEL_STEP = 30*128
STEP = 7*WHEEL_STEP
SLOTS = [(i, j) for i, width in enumerate((4, 2, 2)) for j in range(width)]
Z = 509


def physical():
    k = H//2
    d = 117_521_799
    slots = 4_194_303+2*1_896_083
    assert slots == 7_986_469 < 2**23
    effective = F(".969")*WHEEL/4
    assert effective*128 > F("1.0046")
    assert F(".969")/15 > F(1, 16)
    assert (k+400, k+368) == (K_BITS, K_BITS-32)
    for translated in (False, True):
        mass = effective if translated else F(1)
        levels = (75, 134, 98, 157, 183) if translated else (69, 128, 91, 150, 179)
        for i, t in enumerate(levels):
            v = K_BITS-t
            u_min = H-t-k-1
            assert v <= K_BITS-32 and d+1+v >= k+3 and H-t >= k+3
            if translated:
                exponent = 3*k-2*d+74-u_min-min(u_min, K_BITS-32)
            else:
                exponent = 3*k-2*d+69-2*v
            assert exponent < -68_000_000
            count = slots if i >= 2 else 1
            cap = F(count, 2**(t-67))/mass
            if i < 2:
                cap += F(1, 2**160)
            if i == 4:
                cap += 2/(WHEEL*(t-4*translated)*LOW)
            assert cap < (F(1, 2**60) if i in (1, 3) else F(1, 2))
            print("translated, hidden, cap", translated, t, float(cap))


def labels():
    # The box includes every exact solution. The small dyadic class selects the
    # correct y suffix before the remaining wheel constraints are used.
    records = defaultdict(list)
    seen = {}
    short = {}
    even = {}
    relative = {}
    stats = Counter()
    for r in range(-CLASS, CLASS):
        s0 = address(3, r, 3)  # (127 - 31)/32 = 3
        for s in range(-CLASS//2+s0, CLASS//2, 8):
            n = 31+32*(first(r)+second(s))
            if n >= 2**(2*K) or (n-127) % WHEEL_STEP or n % 7 == 0:
                continue
            assert n == 4*(1+4*r)**2+3*(3+16*s)**2
            records[n].append(r % CLASS)
            key = (n % 2**(K+3), r % CLASS)
            assert key not in seen
            seen[key] = n
            bad = (n % 2**(K+2), r % CLASS)
            stats["one bit short"] += bad in short
            short[bad] = n
            if n < 2**(2*(K-1)):
                key = (n % 2**(K+1), r % (CLASS//2))
                stats["even one short"] += key in even
                even[key] = n
            lo = -((isqrt(n//4)+1)//4)
            glued = (n % 2**(K+3), (r-lo) % CLASS)
            stats["relative collision"] += glued in relative
            relative[glued] = n
            stats["witnesses"] += 1
    for n in range(127, 2**(2*K), WHEEL_STEP):
        if n % 7 == 0:
            continue
        stats["labels"] += 1
        if fmpz(n).is_prime():
            assert len(records[n]) % 2 == 1
            stats["primes"] += 1
        if stats["labels"] % 137 == 1:
            total = 0
            for x in range(1, isqrt(n//4)+1):
                y2, rem = divmod(n-4*x*x, 3)
                total += not rem and y2 > 0 and isqrt(y2)**2 == y2
            assert len(records.get(n, ())) == total
            stats["positive checks"] += 1
    print("labels", dict(stats))
    assert not stats["one bit short"] and stats["primes"]
    assert stats["even one short"] and stats["relative collision"]
    return records


def slope_counts():
    for gap in (1, 2, 3):
        hist = Counter((gap*delta) % 256 for delta in range(1, 257))
        assert max(hist.values()) == gcd(gap, 256)
        assert sum(hist.values()) == 256
    lifts = defaultdict(list)
    for t in range(7*Z):
        if (127+WHEEL_STEP*t) % 7:
            lifts[t % 256].append(t)
    assert sum(map(len, lifts.values())) == 6*Z
    assert max(map(len, lifts.values())) <= (7*Z+255)//256
    assert len(set(map(len, lifts.values()))) > 1
    print("lift multiplicity", dict(Counter(map(len, lifts.values()))))
    return lifts


def probe_panel(records, origins, moves, shared, stats):
    # A move is either a common lift or one of the four high anchor words.
    per_slot = {}
    classes = defaultdict(set)
    for slot, start in enumerate(origins):
        for j, move in enumerate(moves):
            n = start+move
            assert n < 2**(2*K) and gcd(n, STEP) == 1
            for residue in records.get(n, ()):
                key = slot, residue
                assert key not in per_slot
                per_slot[key] = j
                classes[residue].add(slot)
    collision = any(len(slots) > 1 for slots in classes.values())
    stats["shared class"] += collision
    # Enumerate joint hidden words. Try a new class after each empty reply.
    chosen = sorted(classes)[:3]
    population = hits = 0
    if shared:
        choices = ((j, j, j) for j in range(len(moves)))
    else:
        choices = product(range(len(moves)), repeat=3)
    for word in choices:
        population += 1
        for residue in chosen:
            if any(per_slot[slot, residue] == word[SLOTS[slot][0]] for slot in classes[residue]):
                hits += 1
                break
    stats["contexts"] += 1
    stats["joint inputs"] += population
    stats["ordered hits"] += hits
    stats["slot keys"] += len(per_slot)
    if not collision:
        assert hits*len(moves) <= len(chosen)*population
    else:
        stats["shared overrun"] += hits*len(moves) > len(chosen)*population


def panels(records):
    lifts = slope_counts()
    for shared in (False, True):
        stats = Counter()
        for delta, anchors in product((1, 3, 17, 127), ((0, 1, 2), (3, 3, 4), (5, 17, 23))):
            origins = [127+STEP*(anchors[i]+j*delta) for i, j in SLOTS]
            if shared:
                for group in lifts.values():
                    probe_panel(records, origins, [WHEEL_STEP*t for t in group], True, stats)
            else:
                probe_panel(records, origins, [STEP*256*j for j in range(4)], False, stats)
        assert stats["shared class"] and stats["ordered hits"]
        print("shared", shared, dict(stats))


if __name__ == "__main__":
    physical()
    panels(labels())
