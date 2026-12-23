"""Two-stage selection, unit-conditioned rectangles and two finalists."""

from collections import Counter, defaultdict
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb, gcd, lcm, prod

from flint import arb, ctx

from prime_norm_half_lottery_anchors import unary
from prime_norm_half_lottery_tails import folded_product
from prime_norm_half_lottery_weights import gates, general_unit_ratio, unit_ratio
from structure import primes_through


def direct_masks(h, edges):
    total = 0.
    for flags in product((0, 1), repeat=len(h)):
        active = [i for i, bit in enumerate(flags) if bit]
        mass = prod(p if bit else 1-p for p, bit in zip(h, flags))
        total += mass*sum(prod(edges[i, j] for j in active if j != i) for i in active)
    return total


def loss_panels():
    stats = Counter()
    for r in range(2, 5):
        pairs = list(combinations(range(r), 2))
        for choices in product((0, 1), repeat=len(pairs)):
            edges = {}
            losses = [0]*r
            for (i, j), bit in zip(pairs, choices):
                edges[i, j], edges[j, i] = bit, 1-bit
                losses[i if not bit else j] += 1
            count = sum(x <= 1 for x in losses)
            assert count <= 3
            stats["three near winners"] += count == 3
            for h in product((0, .5, 1), repeat=r):
                rows = [h[i]*prod(1-h[j]+h[j]*edges[i, j] for j in range(r) if i != j)
                        for i in range(r)]
                assert sum(rows) == direct_masks(h, edges) <= 1
                stats["binary rows and masks"] += 1
    # A legal polygon relaxation where multiplying the correction also costs an edge.
    c = Fr(1, 5)
    lhs = (1+c)*(1+c)+c
    rhs = 1+c+2*c
    assert lhs-rhs == c*c
    stats["polygon excess in 25ths"] = int(25*(lhs-rhs))
    print("mask identities", dict(stats))


def winner_panel(a, score, stats):
    r = len(a)
    order = sorted(range(r), key=lambda i: (-score[i], i))
    eligible = [i for i in order if a[i] >= 0]
    h, g = [], []
    for v in a:
        _, upper, lower = gates(Fr(2*v+1, 6))
        h.append(lower)
        g.append(upper)
    edges, soft, kernel = {}, {}, {}
    for i, j in combinations(range(r), 2):
        z = Fr(2*(score[i]-score[j])+1, 8)
        for u, v, arg in ((i, j, z), (j, i, -z)):
            soft[u, v], edges[u, v], _ = gates(arg)
        kernel[i, j] = kernel[j, i] = edges[i, j]+edges[j, i]-1
        assert abs(soft[i, j]+soft[j, i]-1) < 1e-12
    mask_total = 0.
    expected_top_two = 0.
    for i in range(r):
        opponents = [j for j in range(r) if i != j]
        row = prod(1-h[j]+h[j]*edges[i, j] for j in opponents)
        mask_total += h[i]*row
        charge = h[i]*row/.994**(r-1)+g[i]-h[i]
        assert charge >= int(bool(eligible) and eligible[0] == i)-1e-11
        no_loss = prod(soft[i, j] for j in opponents)
        one_loss = sum(soft[j, i]*prod(soft[i, k] for k in opponents if k != j)
                       for j in opponents)
        expected_top_two += no_loss+one_loss
        error = sum(kernel[i, j] for j in opponents)/2
        assert no_loss+one_loss+error >= int(i in order[:2])-1e-11
    assert abs(mask_total-direct_masks(h, edges)) < 1e-10
    weighted = sum(h[i]*h[j]*kernel[i, j] for i, j in combinations(range(r), 2))
    assert mask_total <= 1+weighted+1e-10
    assert expected_top_two <= 3+1e-10
    assert expected_top_two <= 2+sum(kernel.values())/4+1e-10
    stats["panels"] += 1
    stats["empty"] += not eligible
    stats["single"] += len(eligible) == 1
    stats["ranking ties"] += len(set(score)) < r
    stats["sum changes winner"] += bool(eligible) and max(
        range(r), key=lambda i: a[i]+score[i]) != eligible[0]


def score_grids():
    stats = Counter()
    for r in range(2, 7):
        for a in product((-1, 0, 1), repeat=r):
            for score in (a, tuple(-v for v in a), (0,)*r):
                winner_panel(a, score, stats)
    # Strict inequalities even if ties favor the wrong position on each panel.
    # (margin, rank)=(0,0) must beat (-1,2), then (0,1) must beat (2,0).
    # For a positive rank weight and normalized eligibility weight w these require
    # w>2 and 2w<1. Constant margins force the rank weight to be positive.
    assert 2 > Fr(1, 2) and stats["sum changes winner"]
    print("two scores", dict(stats))


def cyclic_panel():
    xs, ys = unary(600)
    periods = (7, 11, 13, 14, 21, 7)
    words = [folded_product(xs, ys, q) for q in periods]
    stats = Counter()
    blocks = (7, 11, 13, 7, 7, 7)
    for a in range(lcm(*periods)):
        scores, changed = [], []
        for s in (0, 1, 4, 7):
            def bit(k, x):
                return (words[k] >> ((x+s) % periods[k])) & 1

            bits = [bit(k, a) for k in range(len(periods))]
            shared = [bit(k, a % 6+6*((a//6) % p)) for k, p in enumerate(blocks)]
            assert bits == shared

            def evaluate(b):
                return (b[0]+b[1]+b[3]+b[5] >= 2, b[2]+2*b[4]-b[3]+b[1])

            scores.append(evaluate(shared))
            shared[3] = bit(3, a+6)
            changed.append(evaluate(shared))

        def choice(panel):
            return max((i for i, (ok, _) in enumerate(panel) if ok),
                       key=lambda i: panel[i][1], default=None)

        stats["starts"] += 1
        stats["shifted choice"] += choice(scores) != choice(changed)
    assert stats["shifted choice"]
    print("shared periods", dict(stats))


def exact_rectangles():
    """Check the first-failure partition, prime support and signed sieve tails."""
    stats = Counter()
    slots = (0, 1, 5, 7, 9, 10)
    blocks = (25, 7, 11, 13)
    size = prod(blocks)
    prime_set = set(primes_through(101+6*(size+max(slots))))
    ratio = Fr(5*7*11*13, 4*6*10*12)
    cells = defaultdict(list)
    for a in range(size):
        residues = tuple(a % q for q in blocks)
        labels = [101+6*(a+s) for s in slots]
        first = tuple(next((j for j, q in enumerate(blocks) if gcd(q, n) != 1),
                           None) for n in labels)
        named = sorted(set(first)-{None})
        key = first, tuple(residues[j] for j in named)
        cells[key].append(residues)
        survivors = [i for i, j in enumerate(first) if j is None]
        alive = [i for i, n in enumerate(labels) if gcd(n, size) == 1]
        assert alive == survivors
        stats["survivors"] += len(survivors)
        stats["shared failure"] += len(slots)-len(survivors) > len(named)
        stats["empty"] += not survivors
        screen = [i for i, n in enumerate(labels) if n % 17]
        eligible = [i for i in screen if (a+slots[i]) % 7 < 4]
        order = sorted(eligible, key=lambda i: -(a+slots[i]) % 11)
        filtered = [i for i in order if i in survivors]
        for k in (1, 2):
            if any(labels[i] in prime_set for i in order[:k]):
                assert any(labels[i] in prime_set for i in filtered[:k])
                stats["prime preserved"] += 1
        # Abort still refers to the old count.
        if len(screen) > 5 >= len(set(screen) & set(survivors)):
            stats["changed cap"] += 1
    assert ratio*stats["survivors"] == size*len(slots)
    for (first, _), rows in cells.items():
        supports = [set(col) for col in zip(*rows)]
        assert prod(map(len, supports)) == len(rows)
        for j, q in enumerate(blocks):
            named = j in first
            if named:
                assert len(supports[j]) == 1
                continue
            valid = {v for v in range(q) if all(
                gcd(101+6*(v+s), q) == 1 for s, hit in zip(slots, first)
                if hit is None or hit > j)}
            assert valid == supports[j]
        stats["rectangles"] += 1
    assert stats["shared failure"] and stats["changed cap"]
    # Complex-valued test with nonconstant signs and incomplete physical words.
    for length in (size, size-231, 1423):
        for offset in (0, 2, 5):
            counts = Counter()
            for a in range(length):
                n = 101+6*(a+offset)
                dirty = sum(gcd(n, q) != 1 for q in blocks)
                counts[dirty, a % 4] += 1
            for t in range(1, len(blocks)+1):
                exact = expansion = tail = 0
                for (dirty, power), count in counts.items():
                    phase = count*1j**power
                    exact += phase*(dirty == 0)
                    expansion += phase*sum((-1)**j*comb(dirty, j) for j in range(t))
                    tail += count*comb(dirty, t)
                assert abs(exact-expansion) <= tail
                stats["complex truncations"] += 1
    print("CRT and partial words", dict(stats))


def adaptive_cells():
    """Adaptive observations in either packet, including repeated prime powers."""
    stats = Counter()
    sums = [Fr(0)]*3
    mixed = Counter()
    for a, b in product(range(5*7*3), repeat=2):
        first = 5 if b % 3 else 7
        second = 7 if (a % first) % 2 else 5
        x = Fr(first, first-1)*int((1+6*a) % first != 0)
        y = Fr(second, second-1)*int((5+6*b) % second != 0)
        sums[0] += x
        sums[1] += y
        sums[2] += x*y
        # A common observed coin chooses whether either hidden winner can succeed.
        enabled = b % 3 == 0
        mixed["one"] += enabled and a % 3 == 0
        mixed["two"] += enabled and b % 5 == 0
        mixed["both"] += enabled and a % 3 == 0 and b % 5 == 0
        stats["pairs"] += 1
    assert sums == [stats["pairs"]]*3
    assert mixed["one"]*mixed["two"] != mixed["both"]*stats["pairs"]
    for m in (5, 25, 125):
        assert sum(Fr(5, 4) for a in range(m) if (1+6*a) % 5) == m
        stats["powers"] += 1
    print("adaptive unit weights", dict(stats), "dependent successes", dict(mixed))


ctx.prec = 96
LOG2 = arb(2).log()
ROOT = (2*arb.pi()).sqrt()
SLOTS = 1024*32767
P_PLUS = arb("1.30289e-8")
CHUNK = 128
DELTA_MIN = arb(".11")
UNIT_MAX = arb("2.142")
TINY = arb(2)**-100


def arithmetic_prices():
    mu = arb(98)
    t = 800
    assert CHUNK*UNIT_MAX.log() < mu
    assert mu/(1-2*arb(CHUNK)/2**22) < 99
    assert (mu*arb(1).exp()/t).log()*t/LOG2 < -1260
    assert 42*t < 34000
    # Worst-case joint discrepancy after conditioning a specified set of residues.
    levels = ((420, 220000, 776668), (360, 160000, 1444942), (312, 120000, 285302))
    for budget, degree, slack in levels:
        spare = slack-2*64*(t+CHUNK)-4
        assert spare > 166000
        variance = budget**2+4*mu
        saving = (degree-variance)**2/(4*degree*LOG2)
        assert saving > 1480
        print("arithmetic", budget, "spare bits", spare, "norm bits", saving)
    # Transfer the bounded phase, then integrate, then pay uniform truncation.
    exponent = 1480-46-197/LOG2
    tail = 1260-2-99/LOG2
    assert min(exponent, tail) > 1100
    assert 7*116+200 < 1100 and 2**13 < 2**20
    print("joint phase bits before Fourier", exponent, tail)
    assert unit_ratio(46) < UNIT_MAX and general_unit_ratio() < UNIT_MAX
    # Joint margins for the positive sieve in the old deep designs.
    assert 166096762-32160360-2*50000000-68*320000-28 > 12000000
    assert 166096762-8388634-2*52000000-105*440000-28 > 7500000


def paired(mean):
    return 1-(1-mean)**2+TINY


def packet_bound(charge, r, unit, copies=1):
    # First choose all initial residue leaves under the uniform CRT law.
    cap = arb(3800000)
    overhead = unit*(r-1)
    price = copies*(charge+arb(2)**-70)
    worst = P_PLUS/DELTA_MIN*price*(unit*cap+overhead*(cap/CHUNK+1))
    assert worst < 1
    average = P_PLUS*price*(SLOTS+overhead*(arb(SLOTS)/CHUNK+1/DELTA_MIN))
    assert average < 1
    return paired(average)


def two_stage(budget, r, method):
    lam = arb(".994")**(1-r)
    extra = arb(1)
    if method == "product":
        extra = lam*arb("1.2")**(r-1)
    if method == "scaled":
        extra = lam
    left = arb("1.5")*extra
    right = (r-1)*lam/2
    if method == "equal":
        b = t = arb(budget)/(2*r-1)
    else:
        mass = (left*r).sqrt()+(right*(r-1)).sqrt()
        b = budget*(left/r).sqrt()/mass
        t = budget*(right/(r-1)).sqrt()/mass
    assert (r*b+(r-1)*t-budget).contains(0)
    assert min(b, t) >= 25
    return lam/r+ROOT*(left/b+right/t), b, t


def baseline_prices():
    for method in ("product", "scaled", "equal", "corrected"):
        results = []
        for r in range(2, 7):
            charge, b, t = two_stage(360, r, method)
            results.append((charge, r, b, t))
        charge, r, b, t = min(results)
        plain = (SLOTS+(r-1)/DELTA_MIN)*P_PLUS*arb("1.664295")*charge
        # For y=2^24, bound the inverse product through x=2^36
        # by the same expression as in the earlier dense model.
        x = arb(2)**36
        inv = arb("1.782")*x.log()*(1+1/(2*x.log()**2))*(arb(2)**66/(x*(x-1))).exp()/3
        # Lower Mertens product bound (Rosser-Schoenfeld, Theorem 8).
        y = arb(2)**24
        delta_y = 3/(arb("1.781")*y.log()*(1-1/(2*y.log()**2)))
        assert delta_y < arb(".10145")
        fixed = P_PLUS*inv*charge*(SLOTS*delta_y+r-1)
        print(method, "r", r, "b,t", b, t, "A", charge, "union", 2*plain,
              "paired", paired(plain), "longer screen", paired(fixed))
        if method == "corrected":
            assert paired(plain)+arb(2)**-60 < arb(".5")


def selection_prices():
    for budget, unit in ((420, arb("2.138976")), (360, arb("1.664295")),
                         (312, arb("2.141680"))):
        modes = defaultdict(list)
        for r in range(2, 9):
            if 2*r-1 <= 7:
                value, b, t = two_stage(budget, r, "corrected")
                modes["eligible"].append((packet_bound(value, r, unit), r, value, b, t))
            err = ROOT*(r-1)**2/(2*budget)
            maximum = arb(1)/r+err
            modes["maximum"].append((packet_bound(maximum, r, unit), r))
            if r >= 3:
                modes["two maxima"].append((packet_bound(maximum, r, unit, 2), r))
                raw, coupled = arb(3)/r+err, arb(2)/r+arb("1.5")*err
                modes["runner-up"].append((packet_bound(min(raw, coupled), r, unit), r))
                if r >= 5:
                    modes["uncoupled"].append((packet_bound(raw, r, unit), r))
        for mode, rows in modes.items():
            best = min(rows)
            print(budget, mode, best)
            assert best[0] < arb(".5")


def deep_prices():
    # Relax the level and phase budget separately and ignore every overhead.
    height = arb(166096762)
    budget = (height/(2*68)).sqrt()
    factor = 2*SLOTS*3/(height/2*LOG2)
    def charge(r):
        return arb(1)/r+ROOT*(r-1)**2/(2*budget)

    assert charge(7) > charge(8) and charge(9) > charge(8)
    union = factor*charge(8)
    assert arb(".5") < paired(union/2) < 1
    print("optimistic deep formula", budget, charge(8), union, paired(union/2))
    for level, budget in ((52000000, 420), (50000000, 360)):
        charge, _, _ = two_stage(budget, 4, "corrected")
        print("deep two-stage before padding", level, 2*SLOTS*3*charge/(level*LOG2))


if __name__ == "__main__":
    loss_panels()
    score_grids()
    cyclic_panel()
    exact_rectangles()
    adaptive_cells()
    arithmetic_prices()
    baseline_prices()
    selection_prices()
    deep_prices()

