"""Replay the twelve-term Proth identity, cost supports and legal strips."""

from functools import cache, lru_cache
from itertools import product
from time import process_time

from flint import ctx

from proth_diffusion_bands import blocks, monomials, radix_rows
from proth_diffusion_bridge import L
from proth_diffusion_core import KEYS
from proth_diffusion_mixedcheck import direct as lambert_rows
from proth_diffusion_recode import children, combine, parity, selectors
from proth_diffusion_shiftfree import PRIMES, RAW, raw_table, raw_zero
from proth_diffusion_slope import direct as square_points

TERMS = tuple(
    (b, h) for h in (29, 21, 13) for b in ((1, 7, 9, 15) if h != 13 else (3, 5, 11, 13))
)
MASK = sum(RAW[t] for t in TERMS)
HEIGHTS = (5, 21, 25, 27, 28, 29)
# Negative translates of C, then of J. Missing rows vanish identically.
TRACES = {
    (1, 0, 0): ((14,), (13,)),
    (1, 0, 1): ((14,), ()),
    (1, 1, 0): ((14,), ()),
    (1, 1, 1): ((), (14,)),
    (2, 0, 0): ((28,), (26, 27)),
    (2, 0, 1): ((27, 28), (27,)),
    (2, 1, 0): ((25, 27, 28), (27,)),
    (2, 1, 1): ((28,), (25, 27)),
    (2, 2, 0): ((28,), (27,)),
    (2, 2, 1): ((28,), ()),
}


def check_mask():
    assert len(PRIMES) == 383 and MASK.bit_count() == 12
    assert [t for t in TERMS if not raw_zero(*t)] == [(1, 29)]
    # Compute [z^h] Delta^n for all nonnegative n that can contribute.
    powers = [1]
    for _ in range(29):
        powers.append(combine(powers[-1] << i for i in (1, 9, 25)))
    seen = set()
    for h, expected in ((29, {5, 21, 29}), (21, {13, 21}), (13, {5, 13})):
        indices = {n for n, bits in enumerate(powers) if bits >> h & 1}
        assert indices == expected
        seen ^= indices
    assert seen == {29}

    # Encode a shift by d-s as bit 28+d-s, also for negative translations.
    for i, group in enumerate(selectors()):
        translated = [
            combine(
                1 << (28 + d - s)
                for q, ell, e, d in group
                for s in TRACES.get((q, ell, e), ((), ()))[column]
            )
            for column in (0, 1)
        ]
        assert translated == [1 << 28, ((0x66 >> i) & 1) << 28]


def check_support(value):
    """Start with the raw series and invert each digit step on sparse sets."""
    rows = {
        key: {d for d in range(65 + 35) if parity(value(*key, d) & MASK)}
        for key in KEYS
    }
    comparisons = 0
    for k in range(65):
        if k <= 6:
            direct = lambert_rows(MASK, 1 << k)
            assert direct == {
                key: sum(1 << i for i in row) for key, row in rows.items()
            }
            comparisons += len(KEYS) * (64 * (1 << k) + 36)
        full = {
            s - d for row in rows.values() for s in row for d in range(19) if s >= d
        }
        if k < 4:
            assert len(full) == (58, 87, 114, 135)[k]
        else:
            centers = {5 << k, 29 << k} | {(29 << k) - (1 << i) for i in range(k + 4)}
            assert len(centers) == k + 6
            for key in KEYS:
                expected = set()
                c_shifts, j_shifts = TRACES.get(key, ((), ()))
                for s in c_shifts:
                    expected ^= {w + s for w in centers}
                expected ^= {(29 << k) + s for s in j_shifts}
                assert expected == rows[key]
            assert full == {w + i for w in centers for i in range(-4, 29)}
            assert len(full) == 33 * k + 31
        following = {key: set() for key in KEYS}
        for key in KEYS:
            for bit in (0, 1):
                for q, ell, e, shift in children(*key, bit):
                    following[key] ^= {
                        2 * (d - shift) + bit for d in rows[q, ell, e] if d >= shift
                    }
        rows = following
    print("Raw bits checked, depths", comparisons, 65)
    print("Target k and two supports", L - 2, L + 4, 33 * (L - 2) + 31)


def scaled(base, value, scan):
    """Compare a complete two-digit calculation to all twelve square parities."""
    bound = 29 * base + 25 * (base - 1)
    costs = radix_rows(bound // 4)
    depth = base.bit_length() - 2

    @lru_cache(maxsize=98304)
    def lift(n, q, ell, e, d):
        if not n:
            return value(q, ell, e, d) & MASK
        return combine(lift(n - 1, *key) for key in children(q, ell, e, d))

    total = count = changed = active = hits = 0
    for x in range(bound // 4 + 1):
        for a in monomials(costs(x)):
            if 64 * a - 60 * x >= bound:
                break
            count += 1
            row = 0
            for i, j in product(range(2), repeat=2):
                q = j + 2 * x
                p = i + 2 * q
                sigma = p & -p
                if sigma.bit_length() % 2:
                    d = (64 * a + 4 * i + 16 * j - p + sigma) // 2
                    row ^= lift(depth, q, i, 0, d)
            total ^= row
            if x:
                plain, extra = response(x, a, base, scan)
                assert plain ^ parity(extra) == parity(row)
                changed += parity(extra)
                active += parity(row)
                hits |= extra
            else:
                assert a == 0 and not parity(row)
    lift.cache_clear()
    costs.cache_clear()
    for b, h in TERMS:
        assert bool(total & RAW[b, h]) == len(square_points(b * b + 16 * base * h)) % 2
    print(
        "M, odd-cost pairs, odd square parities, XOR",
        base,
        count,
        total.bit_count(),
        parity(total),
    )
    print(
        "Positive pairs, ones, corrections changing parity, distinct terms",
        count - 1,
        active,
        changed,
        hits.bit_count(),
    )
    return hits


def literal(x, base, value):
    """Enumerate bounded digit pairs once for each x, with no strip assumptions."""

    def legal(parent):
        return [s for s in range(base) if not s & ~(2 * s + 4 * parent + 1)]

    for s1 in legal(x):
        u1 = s1 + 2 * x
        q = 2 * u1 // base
        for s0 in legal(u1):
            u = s0 + 2 * u1
            if not u:
                continue
            p = 2 * u // base
            for a in range(x, base + 1):
                pair = blocks(u, s0 + 4 * s1 + 16 * a, base)
                if pair:
                    d, e = pair
                    if parity(value(q, p - 2 * q, d - e - p, d) & MASK):
                        yield a


def triples(x):
    for t in range(1, 2 * x + 2):
        if (2 * t - 2) & ~(2 * x + t - 1):
            continue
        for w in range(1, 2 * t + 1):
            sigma = w & -w
            if (2 * t - w) & (2 * w - 2) or not sigma.bit_length() % 2:
                continue
            for r in range(w):
                if not r & ~(2 * w - r - 1):
                    excess = 32 * x + 8 * t + 3 * w - sigma - r
                    assert 32 * x + 10 <= excess <= 60 * x + 10
                    yield excess, 2 * w - r


def strips(x, base):
    for excess, minimum in triples(x):
        for h in HEIGHTS:
            yield h * base + excess
        for j in range(minimum.bit_length() - 1, base.bit_length() - 1):
            if (1 << j) >= minimum:
                yield 29 * base - (1 << j) + excess


def check_strips(value):
    tests = ones = 0
    for base in (16, 32, 64, 128, 256):
        for x in range(base // 8):
            expected = combine(1 << a for a in literal(x, base, value))
            actual = combine(
                1 << (n // 64)
                for n in strips(x, base)
                if n % 64 == 0 and 64 * x <= n <= 64 * base
            )
            assert actual == expected
            if x:
                tests += base - x + 1
                ones += actual.bit_count()
            else:
                assert not actual & 1
    print("Positive weight strip comparisons, ones", tests, ones)


# Scan (x, E) from the least significant bit, using u=t-1 and v=w-1.
ROOT = (0, 0, 0, 1, 1, 11, True, 0)


def transitions(state, move=0):
    prev_u, prev_v, a, b, c, d, seek, odd = state
    for x, u, v, r in product(range(2), repeat=4):
        if prev_u & (a - u) or prev_v & (b - v) or r & c:
            continue
        head = seek and not v
        if head and odd:
            continue
        e = 32 * x + 8 * u + 3 * v + d - head - r - move
        following = (
            u,
            v,
            x + (a - u) // 2,
            u + (b - v) // 2,
            v - r + c // 2,
            e // 2,
            seek and not head,
            1 - odd if seek and not head else 0,
        )
        yield 2 * x + e % 2, following, r


def transfer():
    states = [ROOT]
    indices = {ROOT: 0}
    rows = []
    for state in states:
        edges = [0] * 4
        for symbol, child, _ in transitions(state):
            if child not in indices:
                indices[child] = len(states)
                states.append(child)
            edges[symbol] ^= 1 << indices[child]
        rows.append(edges)
    return list(zip(*rows, strict=True)), 1 << indices[(0,) * len(ROOT)]


def apply_row(row, matrix):
    return combine(matrix[i] for i in monomials(row))


def span(seeds, matrices):
    """Binary span closed under right multiplication by each supplied matrix."""
    pending = list(seeds)
    pivots = {}
    for row in pending:
        while row:
            pivot = row.bit_length() - 1
            if pivot in pivots:
                row ^= pivots[pivot]
            else:
                pivots[pivot] = row
                pending.extend(apply_row(row, matrix) for matrix in matrices)
                break
    return list(pivots.values())


def transpose(matrix):
    columns = [0] * len(matrix)
    for i, row in enumerate(matrix):
        for j in monomials(row):
            columns[j] |= 1 << i
    return columns


def check_scan():
    matrices, terminal = transfer()
    suffixes = span([terminal], [transpose(matrix) for matrix in matrices])
    heads = [1]
    for _ in range(6):
        heads = [apply_row(row, matrix) for row in heads for matrix in matrices[::2]]
    prefixes = span(heads, matrices)
    pairs = [
        sum(parity(row & col) << i for i, col in enumerate(suffixes))
        for row in prefixes
    ]
    ranks = len(matrices[0]), len(prefixes), len(suffixes), len(span(pairs, []))
    assert ranks == (374, 298, 282, 272)
    print("Carry states, prefix rank, suffix rank, paired rank", ranks)

    def evaluate(x, excess):
        row = 1
        for _ in range(max(x, excess).bit_length()):
            row = apply_row(row, matrices[2 * (x & 1) + (excess & 1)])
            x >>= 1
            excess >>= 1
        return parity(row & terminal)

    tests = 0
    for x in range(32):
        expected = combine(1 << excess for excess, _ in triples(x))
        for excess in range(60 * x + 12):
            assert evaluate(x, excess) == (expected >> excess) & 1
            tests += 1
    print("Scan comparisons", tests)
    return evaluate


# The (9, 5) monomial cancels on its only possible legal input.
CORRECTIONS = tuple(
    (j, b)
    for j in range(1, 14, 2)
    for b in range(1, j + 1, 2)
    if not (b - 1) & ((j - b) // 2) and 8 * j <= 59 + 4 * b and (j, b) != (9, 5)
)


@cache
def shifted_step(state, x, e, below):
    """Choose one set bit of lambda and track lambda-2v-2+r."""
    row, left, chosen = state
    edges = set()
    moves = (0, 1) if below and not chosen else (0,)
    for move in moves:
        for symbol, child, r in transitions(row, move):
            if symbol == 2 * x + e:
                v = child[1]
                carry = (left + move + r) // 2 - v
                edges.symmetric_difference_update(((child, carry, chosen or move),))
    return frozenset(edges)


def shifted(x, excess, base):
    """Signed target E-lambda with lambda a power of two below base."""
    if excess < 32 * x + 10 - base // 2 or excess > 60 * x + 8:
        return 0
    rows = {(ROOT, -2, False)}
    size = max(base.bit_length(), x.bit_length() + 4, abs(excess).bit_length() + 1)
    for j in range(size):
        following = set()
        for state in rows:
            following ^= shifted_step(state, x & 1, excess & 1, (1 << j) < base)
        if not following:
            return 0
        rows = following
        x >>= 1
        excess >>= 1
    terminal = (0, 0, 0, 0, 0, excess, False, 0)
    return int((terminal, 0, True) in rows)


def response(x, cost, base, scan):
    """Return the uncorrected parity and a bit for each of the fourteen corrections."""
    assert x > 0 and (x & -x) < base // 8 and not cost % (x & -x)
    if x >= 4 * base or 64 * cost > 29 * base + 60 * x + 10:
        return 0, 0

    def fixed(weight, excess):
        if weight >= 0 and 32 * weight + 10 <= excess <= 60 * weight + 10:
            return scan(weight, excess)
        return 0

    plain = combine(fixed(x, 64 * cost - h * base) for h in HEIGHTS)
    plain ^= shifted(x, 64 * cost - 29 * base, base)
    extra = sum(
        fixed(x - j * base // 8, 64 * cost - (59 + 8 * j + 4 * b) * base // 2) << i
        for i, (j, b) in enumerate(CORRECTIONS)
    )
    return plain, extra


WITNESSES = {
    5: [
        (1223, 613),
        (1229, 647),
        (1202, 772),
        (1225, 897),
        (1185, 1025),
        (1241, 1153),
        (1367, 1281),
        (1502, 1408),
        (1640, 1536),
        (1786, 1664),
        (1921, 1793),
    ],
    25: [
        (2004, 1008),
        (2004, 1264),
        (1979, 1349),
        (1995, 1475),
        (2010, 1564),
        (2031, 1673),
        (2001, 1793),
    ],
}


def check_examples(evaluate):
    @cache
    def coefficient(x, a):
        if a < x or a > x * x or (x - a) % 2:
            return 0
        if not x:
            return 1
        result = 0
        for digit in range(a % 4, x + 1, 4):
            if not digit & ~(2 * x + 1):
                result ^= coefficient((x - digit) // 2, (a - digit) // 4)
        return result

    f = 128
    for h, cases in WITNESSES.items():
        offsets = {delta // f for x, delta in cases}
        assert offsets == (set(range(4, 15)) if h == 5 else {7, 9, 10, 11, 12, 13, 14})
        for x, delta in cases:
            assert x < 16 * f and evaluate(x, 64 * delta) == 1
            assert coefficient(x, 2 * h * f * f + delta) == 1
            assert coefficient(x, 2 * (30 - h) * f * f + delta) == 0
    print(
        "Distinct strip positions with a witness at F=128",
        sum(map(len, WITNESSES.values())),
    )


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_mask()
    value = raw_table()
    check_support(value)
    check_strips(value)
    scan = check_scan()
    check_examples(scan)
    hits = 0
    for m in (11, 12, 13):
        base = 1 << (m - 4)
        assert not scan(7 * base // 8 - 1, 105 * base // 2 - 64)
        hits |= scaled(base, value, scan)
    assert hits.bit_count() == len(CORRECTIONS) == 14
    print("Correction terms exercised", hits.bit_count())
    print("Internal CPU seconds", round(process_time() - start, 4))
