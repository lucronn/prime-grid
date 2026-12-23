"""Independent dyadic and prime checks for reconstruction from two seeds."""

from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import gcd

from flint import fmpz, fmpz_poly

from prime_thirteen_slopes_check import START, STEP, census


ROUNDS = 8
RADIUS = 36_120


@lru_cache(maxsize=32_768)
def prime(value):
    return bool(fmpz(value).is_prime())


def bounded_rounds(a, d):
    """Embed the target in the 257 possible positions after eight rounds.

    If t positions separate consecutive targets, the seed gap is 256D/t.
    Both the gap and the displacement from the first seed must be integral.
    A seed at 2 cannot give an integer average with any odd prime.
    """
    n = 1 << ROUNDS
    for t in range(1, (n-2)//12+1):
        gap, remainder = divmod(n*d, t)
        if remainder or gap % 2:
            continue
        for j in range(1, n-12*t):
            left, remainder = divmod(j*d, t)
            x = a-left
            if x < 3:
                break
            if not remainder and x % 2:
                yield x, x+gap


def bounded_radius():
    """Scan all seed gaps without a round limit in the saved interval.

    For a reachable target the fraction (target-x)/gap is dyadic.
    Thus D/gap must be dyadic too. When it is, gcd(D,gap) contains
    the entire odd part of gap and exactly one factor of two since
    D = 2 * 15015. The positive even displacement A-x must be a
    multiple of this gcd. Both seed extensions add to gap-12D.
    """
    assert STEP % 4 == 2 and START-RADIUS > 3
    for extra in range(4, 2*RADIUS+1, 2):
        gap = 12*STEP+extra
        stride = gcd(STEP, gap)
        denominator = gap//stride
        if denominator & (denominator-1):
            continue
        low = max(1, extra-RADIUS)
        high = min(extra-1, RADIUS)
        for left in range(low + (-low) % stride, high+1, stride):
            x = START-left
            yield x, x+gap


def averages(known):
    """Compute the entire next round from the preceding set of actual primes."""
    if len(known) < 96:
        return {(p+q)//2 for p, q in combinations(known, 2)}

    # Coefficient j of the square counts ordered pairs with index sum j.
    # Diagonal pairs only reproduce values that are already known.
    x = min(known)
    stride = gcd(*(p-x for p in known))
    assert stride % 2 == 0
    indicator = [0]*((max(known)-x)//stride+1)
    for p in known:
        indicator[(p-x)//stride] = 1
    counts = (fmpz_poly(indicator)**2).coeffs()
    return {x+j*(stride//2) for j, count in enumerate(counts) if count}


def solutions(a, d, pairs, limit=None):
    targets = {a+i*d for i in range(13)}
    assert all(map(prime, targets))
    for x, y in pairs:
        assert 2 < x < a and max(targets) < y and x % 2 == y % 2 == 1
        if not (prime(x) and prime(y)):
            continue
        known = {x, y}
        depth = 0
        while limit is None or depth < limit:
            possible = averages(known) - known
            added = {p for p in possible if p % 2 and prime(p)}
            if not added:
                break
            known.update(added)
            depth += 1
            if targets <= known:
                yield x, y, depth, len(known)
                break


def panel():
    windows = list(census())
    assert len(windows) == len(set(windows)) == 596
    hits = []
    winners = defaultdict(list)
    for a, d in windows:
        found = list(solutions(a, d, bounded_rounds(a, d), ROUNDS))
        if found:
            first = min(depth for _, _, depth, _ in found)
            best = sorted((x, y) for x, y, depth, _ in found if depth == first)
            winners[first].append((a, d, best))
            hits.extend((a, d, x, y, depth) for x, y, depth, _ in found)
    assert len(hits) == len(set(hits))
    print("All seed pairs by completion depth", sorted(Counter(h[-1] for h in hits).items()))
    print("SHA-256", sha256(repr(sorted(hits)).encode()).hexdigest())
    for depth in range(4, ROUNDS+1):
        rows = winners[depth]
        ties = Counter(len(best) for _, _, best in rows)
        print("Depth, windows, multiplicity histogram, example",
              depth, len(rows), sorted(ties.items()), rows[:1])
    print("No recovery by round", ROUNDS, len(windows)-sum(map(len, winners.values())))


def direct_patterns():
    """Reconstruct both seeds from the first two distinct target averages.

    In target indices, m must be the seed average. A second new value n
    must average m with one seed, making the seeds 2n-m and 3m-2n.
    Test all such patterns by reflecting known indices across each
    missing target. No restriction on the seed separation is needed.
    """
    targets = set(range(13))
    pairs = {tuple(sorted((2*n-m, 3*m-2*n))) for m in targets for n in targets if n != m}
    for left, right in sorted(pairs):
        if left >= 0 or right <= 12:
            continue
        known = {left, right}
        depth = 0
        while missing := targets-known:
            reached = {i for i in missing if any(2*i-j in known for j in known)}
            if not reached:
                break
            known.update(reached)
            depth += 1
        else:
            yield left, right, depth


def unlimited_panel():
    patterns = list(direct_patterns())
    direct, exact = [], []
    for a, d in census():
        targets = {a+i*d for i in range(13)}
        assert all(map(prime, targets))
        for left, right, depth in patterns:
            x, y = a+left*d, a+right*d
            if x < 3 or not (prime(x) and prime(y)):
                continue
            hit = a, d, x, y, depth
            direct.append(hit)
            # Every target can be produced using only these 15 values.
            # They give the complete closure iff no pair adds another prime.
            known = targets | {x, y}
            if not any(map(prime, averages(known)-known)):
                exact.append(hit)
    print("Target-only seed patterns", patterns)
    for label, hits in (("Discard extras", direct), ("No extras possible", exact)):
        by_window = defaultdict(list)
        for a, d, x, y, depth in hits:
            by_window[a, d].append(depth)
        print(label, "pairs, windows, depths", len(hits), len(by_window),
              sorted(Counter(h[-1] for h in hits).items()))
        print("First rounds", sorted(Counter(min(v) for v in by_window.values()).items()))
        print("Saved", [hit for hit in hits if hit[:2] == (START, STEP)])
        print("SHA-256", sha256(repr(sorted(hits)).encode()).hexdigest())


def unlock(known, holes):
    """Try every smallest set of extra inputs after the original closure."""
    assert len(holes) == 13 and not averages(known).intersection(holes)
    for count in range(1, len(holes)+1):
        winners = []
        for inputs in combinations(sorted(holes), count):
            ready = set(inputs)
            rounds = 0
            while missing := holes-ready:
                # At least one parent comes from the thirteen holes, since
                # the original closure cannot generate any of them alone.
                added = {m for m in missing
                         if any(2*m-p in known or 2*m-p in ready for p in ready)}
                if not added:
                    break
                ready.update(added)
                rounds += 1
            else:
                winners.append((inputs, rounds))
        if winners:
            print("Minimum extra inputs, choices, rounds histogram", count,
                  len(winners), sorted(Counter(t for _, t in winners).items()))
            print("Choices and rounds", winners)
            print("SHA-256", sha256(repr(winners).encode()).hexdigest())
            return


def saturation(x, y):
    """Compare the forward closure to reverse support on the prime lattice."""
    stride = gcd(y-x, STEP)
    assert stride == 210 and y-x == 2048*stride
    lattice = {p for p in range(x, y+1, stride) if prime(p)}
    known = {x, y}
    sizes = [len(known)]
    while added := {p for p in averages(known)-known if prime(p)}:
        assert added <= lattice
        known.update(added)
        sizes.append(len(known))

    # A generated nonseed has two parents that survive every pruning pass.
    # Removing unsupported midpoints from the full lattice gives an upper
    # bound independent of round order, even if some holes support others.
    possible = lattice.copy()
    removed = []
    while True:
        holes = {m for m in possible-{x, y}
                 if not any(p < m and 2*m-p in possible for p in possible)}
        if not holes:
            break
        removed.append(sorted(holes))
        possible.difference_update(holes)
    assert known <= possible
    print("Round sizes, lattice prime count", sizes, len(lattice))
    print("Holes by reverse pruning pass", removed)
    print("Remaining mutually dependent holes", sorted(possible-known))
    unlock(known, possible-known)


def saved():
    found = sorted((max(START-x, y-START-12*STEP), x, y, depth, count)
                   for x, y, depth, count in solutions(START, STEP, bounded_radius()))
    print("Saved radius, seeds, rounds, prime count", found)
    assert found and found[0][0] == RADIUS
    for _, x, y, _, _ in found:
        saturation(x, y)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    saved()
    unlimited_panel()
    panel()
