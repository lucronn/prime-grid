"""Signed forward range costs on a uniform nine-layer binary transform.

All products here use the generic reciprocal-error envelope. See
gfn_discovery_phase_folds.md for the tree reduction and scope.
"""

from itertools import product

from structure import progression_primes


R = 1 << 32
LIMIT = R//2
K = R//4
Q = 1_103_626_241
DEPTH = 9
PRODUCTS = 2141
PRICES = ((1, 1), (3, 4))


def weighted(q, radius):
    return (q*LIMIT+radius*(q//2))//R


def biased(q, x, y, fold):
    if not fold:
        return x+weighted(q, y)
    pad = max(q-K, 2*(K-q))
    return q+pad+(y*(q//2)+R-1)//R


def alternating(q):
    radius = q
    bounds = []
    for i in range(2*DEPTH):
        radius = biased(q, radius, radius, i % 2)
        assert radius < LIMIT
        bounds.append(radius)
    return bounds


def frontier(options):
    """Discard a radius if a smaller one already costs as little."""
    keep = []
    for entry in sorted(options):
        if not keep or entry[1] < keep[-1][1]:
            keep.append(entry)
    return keep


def natural(start, end, levels=DEPTH):
    """Minimize folds with a weighted right arm and the inherited bias."""
    current = [(start, 0, None)]
    for depth in range(levels):
        best = {}
        for x, left_cost, left in current:
            for y, right_cost, right in current:
                for fold in (0, 1):
                    radius = biased(Q, x, y, fold)
                    cost = left_cost+right_cost+(fold << depth)
                    if radius >= LIMIT:
                        continue
                    if radius not in best or cost < best[radius][0]:
                        best[radius] = cost, (fold, left, right)
        current = frontier((r, cost, tree) for r, (cost, tree) in best.items())
    return min((row for row in current if row[0] <= end), key=lambda row: row[1])


def replay(q, start, tree):
    if tree is None:
        return start
    fold, left, right = tree
    out = biased(q, replay(q, start, left), replay(q, start, right), fold)
    assert out < LIMIT
    return out


def ideal(start, end, prices, free, levels=DEPTH):
    """Minimum weighted cost with ideal centered unit folds.

    When free, drop phase constraints and choose either arm independently.
    Otherwise require one weighted arm. Both arms use identical input sets.
    """
    weight_price, fold_price = prices
    current = [(start, 0)]
    for depth in range(levels):
        weight = frontier((weighted(Q, r), c+(weight_price << depth))
                          for r, c in current)
        fold = [(Q//2, current[-1][1]+(fold_price << depth))]
        pairs = [(current, weight), (fold, weight)]
        if free:
            # Two plain inputs cannot fit. Every input is at least Q-1.
            assert current[0][0] >= Q-1 and 2*(Q-1) >= LIMIT
            pairs.extend([(current, fold), (weight, weight), (fold, fold)])
        best = {}
        for left, right in pairs:
            for x, c in left:
                for y, d in right:
                    radius = x+y
                    if radius >= LIMIT:
                        break
                    if radius not in best or c+d < best[radius]:
                        best[radius] = c+d
        current = frontier(best.items())
    return min(c for r, c in current if r <= end)


def lower_bound(start, end):
    """Dual bounds at a fixed number of nonunit arms."""
    bounds = []
    for a, b in PRICES:
        cost = ideal(start, end, (a, b), True)
        bounds.append((cost-a*PRODUCTS+b-1)//b)
    return max(bounds)


def brute(start, end, prices):
    """Visit separate decisions for each physical butterfly on short networks."""
    if prices is None:
        levels = 3
        choices = (0, 1)
    else:
        levels = 2
        choices = list(product(range(3), repeat=2))
    n = 1 << levels
    best = None
    for decisions in product(choices, repeat=levels*n//2):
        words = [start]*n
        cost = 0
        steps = iter(decisions)
        for depth in range(levels):
            stride = n >> (depth+1)
            for i in range(n):
                if i & stride:
                    continue
                x, y = words[i], words[i+stride]
                action = next(steps)
                if prices is None:
                    cost += action
                    out = biased(Q, x, y, action)
                else:
                    out = 0
                    for radius, arm in zip((x, y), action):
                        out += (radius, weighted(Q, radius), Q//2)[arm]
                        cost += (0, *prices)[arm]
                words[i] = words[i+stride] = out
            if max(words) >= LIMIT:
                break
        else:
            if max(words) <= end and (best is None or cost < best):
                best = cost
    return best


def check():
    bounds = alternating(Q)
    t, h, low = bounds[8], bounds[16], bounds[17]
    assert (t, h, low) == (2_141_281_608, 2_141_433_635, 1_408_639_919)
    assert brute(Q, h, None) == natural(Q, h, 3)[1]
    for prices in PRICES:
        assert brute(h, low, prices) == ideal(h, low, prices, True, 2)

    print("Start, end, natural biased, natural centered, relaxed fold floor")
    for start, end in [(Q, t), (t, low), (Q, h), (h, low), (h, h), (low, low)]:
        bias = natural(start, end)[1]
        centered = ideal(start, end, (0, 1), False)
        floor = lower_bound(start, end)
        assert centered <= bias
        print(start, end, bias, centered, floor)

    left, right = natural(Q, h), natural(h, low)
    fields = [q for q in progression_primes(1 << 19, Q) if q >= 810_024_961]
    assert len(fields) == 64 and Q in fields
    for q in fields:
        middle = replay(q, q, left[2])
        final = replay(q, middle, right[2])
        assert final <= alternating(q)[-1]
    print("Fields, Q middle and final", len(fields), left[0], replay(Q, left[0], right[2]))

    ordinary = DEPTH*(1 << (DEPTH-1))
    natural_folds = left[1]+right[1]
    relaxed_folds = lower_bound(Q, h)+lower_bound(h, low)
    staggered = 2*(ordinary-natural_folds)
    phase = 6*(ordinary-PRODUCTS)+2*(natural_folds-relaxed_folds)
    copies = 11*(1 << 21)//(32 << DEPTH)
    print("Staggered saving and additional phase ceiling in 3W+2F", staggered, phase)
    print("Ideal packing in warp units", copies*staggered, copies*phase)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed range checks")
    check()
