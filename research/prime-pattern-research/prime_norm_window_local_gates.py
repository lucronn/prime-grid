"""Finite conic masks, signed cyclic controls and a conditioned proof calendar."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod


LEVELS = range(4)
SPLITS = (3, 5, 6, 9, 10, 12)
GOALS = (1, 2, 4, 8) + SPLITS
PRIMES = [p for p in range(5, 252) if all(p % j for j in range(2, isqrt(p)+1))]


def rectangle(rows, columns):
    return sum(columns << (4*i) for i in LEVELS if rows >> i & 1)


SQUARE = {g: rectangle(g, g) for g in GOALS}
SITE = [[rectangle(i, j) for j in range(16)] for i in range(16)]


def supports(p, gaussian=False):
    squares = {x*x % p for x in range(p)}
    doubled = {2*x % p for x in squares}
    return doubled, doubled if gaussian else squares


def matrix(p, left, right, start):
    """Row i and column j mean that the two coordinates extend to i and j."""
    rows = {a: sum(1 << i for i in LEVELS if (start+i-a) % p in right)
            for a in left}
    columns = {b: sum(1 << i for i in LEVELS if (start+i-b) % p in left)
               for b in right}
    answer = [0]*4
    for d in LEVELS:
        for a, hits in rows.items():
            b = (start+d-a) % p
            if b in columns:
                answer[d] |= SITE[hits][columns[b]]
    return tuple(answer)


def raw_coordinates(p, period, gaussian=False):
    """Use each signed residue before projecting, including zero arguments."""
    scale = pow(72*period, -1, p)
    if gaussian:
        return ([(2*x+1)**2*scale % p for x in range(p)],
                [(4*v)**2*scale % p for v in range(p)])
    return ([9*(4*x+1)**2*scale % p for x in range(p)],
            [8*(9*v-1)**2*scale % p for v in range(p)])


def actual_conics(p, period, gaussian=False):
    horizontal, vertical = raw_coordinates(p, period, gaussian)
    fibres = [[] for _ in range(p)]
    for i, a in enumerate(horizontal):
        for j, b in enumerate(vertical):
            fibres[(a+b) % p].append((i, j))
    return fibres


def direct_matrices(fibres, start):
    axes = [dict(), dict()]
    for d in LEVELS:
        for point in fibres[start+d]:
            for axis, val in zip(axes, point):
                axis[val] = axis.get(val, 0) | (1 << d)
    result = [0]*4
    for d in LEVELS:
        for i, j in fibres[start+d]:
            result[d] |= SITE[axes[0][i]][axes[1][j]]
    return tuple(result)


def excludes(mats, goal, global_crt=False):
    """Reject a rival if it has no supported site inside the chosen rectangle."""
    killed = 0
    for d in LEVELS:
        hits = SQUARE[goal]
        for mat in mats:
            if global_crt:
                hits &= mat[d]
            elif not mat[d] & hits:
                hits = 0
                break
        if not hits:
            killed |= 1 << d
    return killed


def classifiers(mats, global_crt=False):
    return {g for g in GOALS if excludes(mats, g, global_crt) == 15-g}


def design(good):
    splits = set(SPLITS) & good
    parallel = len({min(g, 15-g) for g in splits}) >= 2
    children = [s for s in (1, 2, 4, 8) if s in good]
    adaptive = any(any(s & g for s in children) and
                   any(s & (15-g) for s in children) for g in splits)
    return bool(splits), adaptive, parallel


def scan():
    signed = {}
    for gaussian in (False, True):
        stats = Counter()
        active = []
        for p in PRIMES:
            left, right = supports(p, gaussian)
            raw = actual_conics(p, 64, gaussian) if p <= 127 else None
            signatures = []
            for start in range(1, p-3):
                sig = matrix(p, left, right, start)
                if raw:
                    assert sig == direct_matrices(raw, start)
                    stats["coordinates"] += sum(map(len, raw[start:start+4]))
                signatures.append(sig)
                stats["laws"] += 1
                for g in GOALS:
                    rej = excludes([sig], g)
                    assert not rej & g
                    if rej and g in SPLITS:
                        active.append((p, start, g, rej))
                if p > 127:
                    for d, hits in enumerate(sig):
                        for i, j in product(LEVELS, repeat=2):
                            if (start+i+j-d) % p and i != d and j != d:
                                assert hits >> (4*i+j) & 1
            if not gaussian:
                signed[p] = signatures
                if p % 8 in (5, 7):
                    for u in range(1, p):
                        forced = (u not in left or u not in right)
                        for t in (0, 2*u % p):
                            inside = any((t-a) % p in right and (u-a) % p in right
                                         and (u-t+a) % p in left for a in left)
                            assert inside != forced
                            stats["paired" if forced else "counter"] += 1
        print("Gaussian" if gaussian else "signed", dict(stats),
              "balanced rejections", Counter(p for p, *_ in active))
    return signed


def coverage(tables):
    for primes in ((5, 7, 17), (5, 7, 17, 23), (5, 7, 11, 13, 17)):
        for combined in (False, True):
            choices = [tables[p] for p in primes]
            counts = [0]*3
            for mats in product(*choices):
                answers = design(classifiers(mats, combined))
                counts = [n+ok for n, ok in zip(counts, answers)]
            print("coverage", primes, "global", combined, counts,
                  "of", prod(map(len, choices)))
    assert {10, 2, 4} <= classifiers([tables[5][0], tables[7][2]])
    assert {3, 10} <= classifiers([tables[7][1], tables[17][9]])
    for global_crt in (False, True):
        first = [tables[p][0] for p in PRIMES]
        print("all lambda one", global_crt, sorted(classifiers(first, global_crt)))
    for p, q in ((5, 7), (7, 17)):
        modulus = p*q
        fibres = actual_conics(modulus, 64)
        tests = 0
        for start in range(1, modulus-3):
            i, j = start % p, start % q
            if 1 <= i <= p-4 and 1 <= j <= q-4:
                sig = direct_matrices(fibres, start)
                assert sig == tuple(a & b for a, b in zip(tables[p][i-1],
                                                          tables[q][j-1]))
                tests += 1
        assert tests == (p-4)*(q-4)
        print("raw CRT", modulus, tests)

def operand(coeff, slope, clip):
    bound = isqrt(clip//coeff)+2
    return {i: coeff*i*i+slope*i for i in range(-bound, bound+1)
            if coeff*i*i+slope*i < clip}


def filters(pins, goal, period):
    masks = []
    for p, start in pins:
        fibres = actual_conics(p, period)
        sites = [point for d in LEVELS if goal >> d & 1 for point in fibres[start+d]]
        masks.append((p, set(x for x, _ in sites), set(v for _, v in sites)))
    return masks


def guarded(t, period):
    for d in (4, 5, 6):
        label = 72*(t+d*period)+17
        if not any(p % 8 in (5, 7) and label % p == 0 and label % (p*p)
                   for p in PRIMES):
            return False
    return True


def gaussian_tests():
    squares = {0, 1, 4}
    for a, b in product(squares, repeat=2):
        t = (a+b) % 5
        if t:
            assert (a != 4 and b != 4) == (t in (1, 2))
            assert (a == b == 1) == (t == 2)
            assert (a == b == 4) == (t == 3)
    mod9 = {i*i % 9 for i in range(9)}
    assert {(a, b) for a, b in product(mod9, repeat=2) if (a+b) % 9 == 8} == {
        (1, 7), (7, 1), (4, 4)}
    assert [(a, b) for a, b in product((0, 1), repeat=2) if (a+b) % 5 == 0] == [(0, 0)]
    bad = sum((a+b) % 5 == 0 and (a or b) != 0 for a, b in product(squares, repeat=2))
    assert bad == 2


def address_tests():
    stats = Counter()
    for mask in range(16):
        odd = (mask & 10).bit_count() % 2
        answer = (1 if mask & 2 else 3) if odd else (2 if mask & 4 else 0)
        if mask.bit_count() % 2:
            assert mask >> answer & 1
            stats["odd"] += 1
        high = 1 ^ ((mask & 3).bit_count() % 2)
        fixed = 2*high+odd
        if mask.bit_count() == 1:
            assert mask == 1 << fixed
        elif mask.bit_count() == 3:
            assert not mask >> fixed & 1
            stats["parallel misses"] += 1
    print("address", dict(stats))


def combined_tests(tables):
    from itertools import combinations

    impossible = {5: 1, 7: 1, 11: 2, 13: 5, 17: 1, 19: 1, 31: 9}
    word = [tables[p][impossible.get(p, 4)-1] for p in PRIMES]
    assert not classifiers(word, True)
    global_fixed = [tables[5][0], tables[17][9]]
    assert {3, 10} <= classifiers(global_fixed, True)
    assert 3 not in classifiers(global_fixed)
    print("no global classifier on obstruction, two fixed bits on 5 by 17")
    example = None
    for k in range(1, 4):
        stats = Counter()
        for subset in combinations((7, 11, 13, 17, 19, 23), k):
            primes = (5,)+subset
            for digits in product(*(range(1, p-3) for p in primes)):
                mats = [tables[p][i-1] for p, i in zip(primes, digits)]
                joint = [65535]*4
                for mat in mats:
                    for d in LEVELS:
                        joint[d] &= mat[d]
                splits = {g for g in SPLITS if all(g >> d & 1 or not joint[d] & SQUARE[g]
                                                    for d in LEVELS)}
                stats["words"] += 1
                stats["crossing"] += len({min(g, 15-g) for g in splits}) >= 2
                if len(splits) == 6:
                    stats["every"] += 1
                    if example is None:
                        example = (primes, digits)
                    for g in range(1, 15):
                        assert all(bool(joint[d] & rectangle(g, g)) == bool(g >> d & 1)
                                   for d in LEVELS)
        print("extra primes", k, dict(stats), "first universal", example)


def global_operands(pins, goal, period):
    """Return the union of whole CRT coordinate projections for each side."""
    modulus = prod(p for p, _ in pins)
    answer = []
    for axis in (1, 2):
        terms = [filters(pins, 1 << d, period) for d in LEVELS if goal >> d & 1]
        answer.append({a for a in range(modulus)
                       if any(all(a % row[0] in row[axis] for row in term) for term in terms)})
    return [(modulus, *answer)]


def centered_lucas():
    stats = Counter()
    for period in (16, 32, 64):
        for target, multiplier in product(range(period), range(1, period, 2)):
            for shift, width in ((1, 4), (2, 2), (4, 2)):
                degree = period-1-(width-1)*shift
                sites = [*range(period), 0, period, 3, 3]
                for site in sites:
                    exponent = (multiplier*(target-site)-1) % period
                    hits = (exponent & degree) == degree
                    rank = (multiplier*(site-target)) % period
                    assert hits == (rank in range(0, width*shift, shift))
                    stats["sites"] += 1
                    stats["wrong"] += hits != ((exponent+1) % period & degree == degree)
    print("centered", dict(stats))
    assert stats["wrong"]


def signed_tests():
    stats = Counter()
    period = 65536
    for pins, goals in ((((5, 1), (7, 3)), (10, 2, 4)),
                        (((5, 1), (7, 2), (17, 10)), (3, 10)),
                        (((5, 1), (17, 10)), (3, 10))):
        make_mask = global_operands if pins == ((5, 1), (17, 10)) else filters
        by_goal = {g: make_mask(pins, g, period) for g in goals}
        wrong = filters(((7, 1),), 10, period)
        examples = 0
        for t in range(period):
            if any((72*t+17-72*period*s) % p for p, s in pins) or not guarded(t, period):
                continue
            clip = t+3*period+1
            left, right = operand(2, 1, clip), operand(9, -2, clip)
            sites = [[] for _ in LEVELS]
            folded = {}
            for v, b in right.items():
                folded.setdefault(b % period, []).append(v)
            for x, f in left.items():
                for v in folded.get((t-f) % period, []):
                    d = (f+right[v]-t)//period
                    assert d in LEVELS
                    sites[d].append((x, v))
                    stats["sites"] += 1
                    if x*v < 0:
                        stats["mixed"] += 1
                    if all(x % p in xs and v % p in vs for p, xs, vs in wrong) != bool(d % 2):
                        stats["wrong"] += 1
                    for g, axes in by_goal.items():
                        observed = all(x % p in xs and v % p in vs for p, xs, vs in axes)
                        assert observed == bool(g >> d & 1)
                        stats["classifications"] += 1
            for d, points in enumerate(sites):
                label = 72*(t+d*period)+17
                half_tau = sum(label % k == 0 for k in range(1, isqrt(label)+1))
                gauss = 0
                for y in range(4, isqrt(label)+1, 4):
                    x = isqrt(label-y*y)
                    if x*x+y*y == label:
                        gauss += 1
                assert len(points) % 2 == half_tau % 2 == gauss % 2
                stats["levels"] += 1
                stats["multiple"] += len(points) > 1
            for g, axes in by_goal.items():
                vlist = Counter(b % period for v, b in right.items()
                                if all(v % p in vs for p, _, vs in axes))
                count = sum(vlist[(t-f) % period] for x, f in left.items()
                            if all(x % p in xs for p, xs, _ in axes))
                assert count == sum(len(sites[d]) for d in LEVELS if g >> d & 1)
                stats["products"] += 1
            examples += 1
            if examples == 32:
                break
        print("guarded blocks", pins, examples)
        assert examples > 0
    print("signed tests", dict(stats))
    assert min(stats[k] for k in ("mixed", "wrong", "multiple")) > 0


def carry_tests():
    stats = Counter()
    for period in (8, 16, 32):
        jump = 2
        for origin, seam in product(range(period-jump), range(period)):
            adjust = period-1-origin-jump
            values = [0, 2, 2, 3, period+3, 2*period+1]
            unsafe = any((b+seam) % period >= period-jump for b in values)
            for offset in (0, jump):
                t = 3*period+origin+offset
                for d, b in product(LEVELS, values):
                    a = t+d*period-b
                    hi = (a+adjust-seam)//period-3
                    lo = (b+seam)//period
                    parity = ((hi % 2) ^ (lo % 2))
                    code = (1, 2, 3)
                    mixed = (code[hi % 3] & code[-lo % 3]).bit_count() % 2
                    # Pair the three nonzero vectors with the perpendicular vectors.
                    dual = (2, 1, 3)
                    tag = (code[hi % 3] & dual[-lo % 3]).bit_count() % 2
                    stats["wrong dual"] += mixed != int(d in (1, 2))
                    stats["duplicate"] += b == 2
                    if offset == jump or not unsafe:
                        assert hi+lo == d
                        assert (parity, tag) == (d % 2, int(d in (1, 2)))
                        stats["safe"] += 1
                    elif hi+lo != d:
                        stats["wrap"] += 1
    print("carry", dict(stats))
    assert min(stats.values()) > 0

def calendar():
    # Rational enclosures for the mean, two endpoints for the derivative.
    log_lo = Q(".693147180559945")
    log_hi = Q(".693147180559946")
    norm = Q(".03240017066179")*332192809
    mu_lo = 131072/(norm*log_hi)
    mu_hi = 131072/(norm*log_lo)
    second = Q("12.052")*mu_hi**2
    lower = Q(".999999")*mu_lo-second
    upper = Q(".999999")*mu_hi-Q("12.052")*mu_lo**2+4*second/6
    groups = (24, 16, 8, 4, 2, 1, 1)

    def misses(p, m):
        return (1+(1-2*p)**m)/2

    gross = 1-prod(misses(lower, m) for m in groups)
    derivative = sum(m*(1-2*upper)**(m-1) *
                     prod(misses(upper, n) for j, n in enumerate(groups) if i != j)
                     for i, m in enumerate(groups))
    margin = 4*derivative-gross/lower
    assert margin > 18
    net = gross-Q(".002002")-56*mu_hi/2**23-Q(1, 2**60)-Q(1, 2**260)
    assert net > Q(".500027405556")
    print("gross/net", float(gross), float(net), "derivative margin", float(margin))
    assert 1-4*Q(1, 11) >= Q(10, 11)**5
    assert Q(1, 5)*Q(3, 7) > (Q(4, 5)*Q(6, 7))**5/2
    r, w, z = 166096404, 221229712, 27564654
    laws = ((7, 3), (17, 13), (119, 39), (7*11*17, 273), (7*17*23, Q(741, 405)))
    for modulus, penalty in laws:
        bits = modulus.bit_length()
        assert 2*11**5*penalty < 2**28
        modulus_exp = 110730965+5+2*116055+3200+2*z+bits
        error_exp = r+32+3456+2*z-w+bits
        print("sampler", modulus, "slack", r-modulus_exp, "error exp", error_exp)
        assert modulus_exp < r and error_exp+74 < -200
    primary = 1+332192807*Q(".0066899224")+110890419*Q(".002")
    replay = primary+110890419*Q(".001")
    available = Q("290.25")*86400-224*4700-7340032*Q(".0010003")-replay
    print("fallback seconds per unit", float((available-primary-1)/25))
    for count, before, after in ((1, 27, 23), (2, 23, 22)):
        balance = available-count*(primary+1)
        print("proofs", count, "seconds", float(balance),
              "old/new per unit", float(balance/before), float(balance/after))


if __name__ == "__main__":
    tables = scan()
    coverage(tables)
    combined_tests(tables)
    centered_lucas()
    gaussian_tests()
    address_tests()
    signed_tests()
    carry_tests()
    calendar()
