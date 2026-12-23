"""Verify the optimum positive square products on the saved 13-prime progression."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
from csv import DictReader
from functools import cache, reduce
from itertools import combinations
from math import gcd, prod
from operator import or_
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
from gmpy2 import jacobi

import prime_thirteen_products_check as independent
from prime_thirteen_extra import (
    GROUPS, HERE, PERIOD, SMALL, START, STEP, cell, members, pattern_classes, signs,
    replay, verify_domain, windows,
)
from prime_thirteen_limit import PATTERN, RECORD

# Masks use the published 66-bit order for individual square comparisons.
ONE = 0x1b33358b3e47877df
MAIN = 0x3b36e88b3bf9878d5
SHIFTED = 0x24cd9a8b3e57879df
FOURTH = 0x23333a8ace78797df
LAST = 11_686_073_023_663
CSV = Path(__file__).with_suffix(".csv")
ROWS = range(13)

# (inclusive first rival, number of extra tests, pairs only) -> all winning patterns.
BOUNDS = {
    (RECORD, 0, False): {PATTERN},
    (150_427_092_583, 1, False): {ONE},
    (708_405_916_903, 2, False): {MAIN},
    (1_593_834_532_447, 3, False): {SHIFTED},
    (2_962_129_213_783, 4, False): {MAIN, SHIFTED, FOURTH},
    (2_962_129_213_783, 4, True): {MAIN},
    (7_539_904_668_943, 5, True): {MAIN},
    (LAST, 5, False): {MAIN},
}
# One-based row, followed by the columns multiplied in that row.
FIVE = ((2, 1, 4, 13), (9, 2, 5), (9, 4, 6), (10, 1, 11), (13, 1, 8))
EXAMPLES = {
    (PATTERN, 0): (),
    (ONE, 1): ((13, 2, 8),),
    (MAIN, 2): ((9, 7, 8), (13, 2, 10)),
    (SHIFTED, 3): ((9, 3, 4), (11, 4, 13), (13, 1, 3)),
    (MAIN, 4): ((2, 4, 9), (9, 2, 5), (10, 1, 11), (13, 1, 8)),
    (SHIFTED, 4): ((9, 1, 5), (10, 3, 4), (12, 2, 5, 9), (13, 1, 2, 4)),
    (FOURTH, 4): ((7, 2, 4), (9, 1, 5), (11, 2, 4), (13, 1, 2, 5)),
    (MAIN, 5): FIVE,
}
FIVE_PAIRS = ((2, 1, 3), (9, 1, 2), (9, 4, 6), (10, 1, 11), (13, 1, 8))
SIX_PAIRS = ((2, 1, 3), (3, 1, 4), (9, 1, 5), (9, 4, 6), (10, 1, 11), (13, 1, 8))


@cache
def negatives(i, modulus):
    """Column j is set for a negative sign of D(j-i) modulo this odd unit."""
    return sum(1 << j for j in ROWS if i != j and jacobi((j-i)*STEP, modulus) == -1)


ORIGINAL = tuple(negatives(i, START+i*STEP) for i in ROWS)


def window_signs(entry):
    _, lower, direction, power = entry
    result = []
    for i in ROWS:
        multiplier = lower + 36 + 6*direction*(i-6)
        # The multiplier is even, so the power of S modulo D suffices modulo 4D.
        modulus = (1 + pow(multiplier, signs.fermat.N, PERIOD)*power) % PERIOD
        assert modulus % 8 == 1 and gcd(modulus, STEP) == 1
        result.append(negatives(i, modulus))
    return tuple(result)


@cache
def evidence(a):
    """Each row contains (prime, exponent, local negative signs) for all its factors."""
    assert a > 0 and gcd(a, STEP) == 1
    rows = []
    for i in ROWS:
        factors = sorted(fmpz(a+i*STEP).factor())
        assert prod(p**e for p, e in factors) == a+i*STEP
        assert all(p.is_prime() for p, _ in factors)
        rows.append(tuple((int(p), int(e), negatives(i, int(p) % PERIOD)) for p, e in factors))
    return tuple(rows)


@cache
def losses(a):
    """Actual square failures among the 66 single tests, including prime powers."""
    local = [reduce(or_, (v for p, e, v in row), 0) for row in evidence(a)]
    return sum(1 << k for k, ((i, j), *_) in enumerate(GROUPS) if local[i] >> j & 1)


def encode(test):
    row, *columns = test
    assert 1 <= row <= 13 and row not in columns and len(columns) == len(set(columns))
    assert all(1 <= j <= 13 for j in columns)
    return row-1, sum(1 << (j-1) for j in columns)


def radical(test):
    row, *columns = test
    value = prod((j-row)*STEP for j in columns)
    for p in SMALL:
        while value % (p*p) == 0:
            value //= p*p
    return value


def rejects(a, row, product):
    return any((product & v).bit_count() % 2 for p, e, v in evidence(a)[row])


def certificate(starts):
    rows = ["start,prime_count,missed_single_tests_hex,passes_43,extra_tests_failed"]
    for a in starts:
        count = sum(len(row) == 1 and row[0][1] == 1 for row in evidence(a))
        passes = int(not losses(a) & MAIN)
        failed = " ".join(str(k) for k, test in enumerate(FIVE, 1) if rejects(a, *encode(test)))
        rows.append(f"{a},{count},{losses(a):017x},{passes},{failed}")
    return "\n".join(rows)+"\n"


def products(i, window, pairs_only=False, include_singles=False):
    # A rival passing every available single gets no new constraint from
    # including that single in a product. A nontrivial pair uses neither.
    original = ORIGINAL[i]
    bits = ((1 << 13)-1) ^ (1 << i) if include_singles else original | window
    subset = bits
    while subset:
        if (not pairs_only or subset.bit_count() == 2) and not (
                (subset & original).bit_count() % 2 or (subset & window).bit_count() % 2):
            yield subset
        subset = (subset-1) & bits


def responses(pattern, starts, pairs_only=False):
    """Group tests by the set of rivals each one rejects."""
    options = defaultdict(list)
    for i, (original, window) in enumerate(zip(ORIGINAL, pattern, strict=True)):
        span = {0, original, window, original ^ window}
        active = [(k, a) for k, a in enumerate(starts)
                  if any(v not in span for p, e, v in evidence(a)[i])]
        if not active:
            continue
        for b in products(i, window, pairs_only):
            rejected = sum(1 << k for k, a in active if rejects(a, i, b))
            if rejected:
                options[rejected].append((i, b))
    return options


def coverable(options, size, budget):
    """Can at most budget tests reject the first size rivals between them?"""
    target = (1 << size)-1
    available = sorted({bits & target for bits in options}, key=int.bit_count, reverse=True)
    maximal = []
    for bits in available:
        if all(bits & earlier != bits for earlier in maximal):
            maximal.append(bits)
    choices = [[bits for bits in maximal if bits >> j & 1] for j in range(size)]
    order = sorted(range(size), key=lambda j: len(choices[j]))

    @cache
    def visit(needed, left):
        if not needed:
            return True
        if not left:
            return False
        j = next(j for j in order if needed >> j & 1)
        return any(visit(needed & ~bits, left-1) for bits in choices[j])

    return visit(target, budget)


def upper_bounds(live, starts):
    # The pool is a proof by counterexamples. It need not contain every rival.
    for mask, group in live.items():
        pattern, = {window_signs(w) for w in group}
        assert mask == sum(1 << k for k, ((i, j), *_) in enumerate(GROUPS)
                           if not pattern[i] >> j & 1)
        passing = [a for a in starts if not losses(a) & mask]
        options = {pairs: responses(pattern, passing, pairs) for pairs in (True, False)}
        for (end, budget, pairs), winners in BOUNDS.items():
            assert not coverable(options[pairs], bisect_right(passing, end), budget)
            assert coverable(options[pairs], bisect_left(passing, end), budget) == (mask in winners)
    checks = independent.upper_bound(starts, live, BOUNDS)
    assert checks == 224*len(BOUNDS)
    print("Witness starts, sign patterns, independent orientation checks", len(starts), len(live), checks)


def ordinary_matches(binary, trial, classes, mask, limit, extra=()):
    """Include every positive start. The selected singles settle all nonunits."""
    verify_domain(mask, classes)
    products = [encode(t) for t in extra]
    tested = [[] for _ in ROWS]
    for k in members(mask):
        i, j = GROUPS[k][0]
        tested[i].append(1 << j)
    for i, b in products:
        tested[i].append(b)

    def bad(i, p):
        v = negatives(i, p % PERIOD)
        return any((v & b).bit_count() % 2 for b in tested[i])

    lines = [f"1 {limit} {len(classes[0])} 3", " ".join(map(str, classes[0]))]
    for p in replay.divisors(3850):
        banned = sum(1 << i for i in ROWS if bad(i, p))
        lines.append(f"{p} {banned}")
    out = run([binary], input="\n".join(lines)+"\n", text=True, capture_output=True, check=True)
    small = sorted(map(int, out.stdout.split()))
    assert START in small and len(small) == len(set(small))

    def passes(a):
        # Each selected gap already has positive Jacobi sign on this class.
        for i in ROWS:
            n = fmpz(a+i*STEP)
            if n.is_prime():
                continue
            if any(bad(i, int(p)) for p, _ in n.factor()):
                return False
        return True

    matches = {a: evidence(a) for a in small if a != START and passes(a)}
    assert matches == independent.check(limit, mask, products=products, binary=trial)
    print(f"Singles {mask:x} + {len(extra)}, through {limit}, after wheel {len(small)}, exact {len(matches)}")
    return sorted(matches)


def first_repeat(pattern, matches, tests):
    for test in tests:
        i, b = encode(test)
        assert (ORIGINAL[i] & b).bit_count() % 2 == (pattern[i] & b).bit_count() % 2 == 0
        assert jacobi(radical(test), START+i*STEP) == 1
    return next(a for a in matches if not any(rejects(a, *encode(t)) for t in tests))


def lower_bounds(live, starts):
    classes = pattern_classes()
    assert len(classes[0]) == 180 and ORIGINAL == independent.ORIGINAL
    assert all(fmpz(START+i*STEP).is_prime() and fmpz(LAST+i*STEP).is_prime() for i in ROWS)
    assert all(negatives(i, LAST+i*STEP) == ORIGINAL[i] for i in ROWS)
    assert live[MAIN] == [(41645, 470, 1, 12541)] and live[SHIFTED] == [(41645, 476, 1, 12541)]
    assert sum(len(GROUPS[k]) for k in members(MAIN)) == 43
    with TemporaryDirectory() as work:
        binary = Path(work)/"wheel"
        run(["clang++", "-std=c++17", "-O3", HERE/"prime_thirteen_copies.cpp",
             "-o", binary], check=True)
        trial = independent.compile_check(work)
        for mask in (PATTERN, ONE, SHIFTED, FOURTH, MAIN):
            pattern = window_signs(live[mask][0])
            limit = max(end for (end, k, pairs), winners in BOUNDS.items() if mask in winners)
            if mask == PATTERN:
                limit = 349_171_851_103
            matches = ordinary_matches(binary, trial, classes, mask, limit)
            assert matches == [a for a in starts if a <= limit and not losses(a) & mask]
            for (end, budget, pairs), winners in BOUNDS.items():
                if mask not in winners:
                    continue
                tests = FIVE_PAIRS if pairs and budget == 5 else EXAMPLES[mask, budget]
                assert len(tests) == budget and (not pairs or all(len(t) == 3 for t in tests))
                assert first_repeat(pattern, matches, tests) == end
            if mask == PATTERN:
                # The old single-column champion also improves, but peaks sooner.
                assert first_repeat(pattern, matches, ((5, 8, 10), (13, 1, 3))) == limit
                assert not coverable(responses(pattern, matches), len(matches), 2)
            if mask == MAIN:
                assert first_repeat(pattern, matches, SIX_PAIRS) == LAST
                check_main(pattern, matches)
                composite_matches(binary, trial, classes, pattern)


def minima(options, size, count):
    wanted = (1 << size)-1
    return [group for group in combinations(options, count) if reduce(or_, group) == wanted]


def check_main(pattern, matches):
    """Explain the two-row solution and the necessity of the triple on row 2."""
    assert len(matches) == 34 and matches[-1] == LAST
    early = matches[:5]
    assert early == [139_300_327, 45_323_070_607, 95_154_909_463, 123_080_390_863, 380_480_138_743]
    assert matches[5] == 708_405_916_903
    assert [radical(test) for test in EXAMPLES[MAIN, 2]] == [2, 33]
    assert [radical(test) for test in FIVE] == [-1365, 7, 15, -1, 15]
    for test, root in zip(FIVE, [5077200, 894264, 9070655, 6813897, 14600257], strict=True):
        assert (root**2-radical(test)) % (START+(test[0]-1)*STEP) == 0

    others = matches[:-1]
    # Count concrete column subsets, including extra columns already known
    # to be squares. Look at all 4,095 nonempty subsets in each row.
    choices = defaultdict(list)
    expanded = defaultdict(int)
    for i in ROWS:
        for b in products(i, pattern[i], include_singles=True):
            full = sum(1 << j for j, a in enumerate(others) if rejects(a, i, b))
            expanded[full] += 1
            failed = full & ((1 << len(early))-1)
            if failed:
                choices[failed].append((i, b))
    pair, = minima(choices, len(early), 2)
    rows = sorted((i+1, len(choices[f]), sum(b.bit_count() == 2 for _, b in choices[f]))
                  for f in pair for i in {row for row, _ in choices[f]})
    assert rows == [(9, 128, 7), (13, 1024, 5)]
    print("Two-product choices (row, all, pairs)", rows)

    options = responses(pattern, others)
    pairs = responses(pattern, others, True)
    assert (len(options), len(pairs)) == (27, 18)
    assert not minima(options, len(others), 4) and not minima(pairs, len(others), 5)
    best = minima(options, len(others), 5)
    assert len(best) == 3 and len(minima(pairs, len(others), 6)) == 30
    shortest = 0
    for group in best:
        assert sorted(i+1 for f in group for i in {row for row, _ in options[f]}) == [2, 9, 9, 10, 13]
        second, = (f for f in group if options[f][0][0] == 1)
        short = {(i, b) for i, b in options[second] if b.bit_count() <= 3}
        assert short == {encode((2, 1, 4, 13)), encode((2, 1, 10, 13))}
        shortest += len(short)*prod(len(pairs.get(f, ())) for f in group if f != second)
    assert shortest == 144
    equivalent_solutions(options, best, expanded)
    assert 858*7*15 == 3*STEP and MAIN & (1 << cell(8, 11))
    ninth = {f for group in best for f in group if options[f][0][0] == 8}
    assert len(ninth) == 3
    for value in (7, 15, 858):
        rejected = sum(1 << k for k, a in enumerate(others)
                       if any(jacobi(value, p) < 0 for p, e, v in evidence(a)[8]))
        assert rejected in ninth
        ninth.remove(rejected)
    flags = [sum(1 << k for k, a in enumerate(others) if rejects(a, *encode(t))) for t in FIVE]
    unique = [sum(f >> k & 1 for f in flags) for k in range(len(others))]
    assert min(unique) == 1 and [f.bit_count() for f in flags] == [11, 14, 16, 7, 6]
    print("Eliminated per test", [f.bit_count() for f in flags])
    print("Exclusive rejections", [[x for k, x in enumerate(others) if unique[k] == 1 and f >> k & 1]
                                   for f in flags])


def square_class(i, b):
    """Parity of sign and six prime exponents of a product of signed gaps."""
    value = prod((j-i)*STEP for j in members(b))
    code = int(value < 0)
    for bit, p in enumerate(SMALL, 1):
        while value % p == 0:
            code ^= 1 << bit
            value //= p
    assert abs(value) == 1
    return code


def span(vectors):
    values = {0}
    for v in vectors:
        values |= {v ^ w for w in values}
    return values


def equivalent_solutions(options, best, expanded):
    """Prove equality on every remaining start via products modulo squares."""
    singles = [[] for _ in ROWS]
    for k in members(MAIN):
        for i, j in GROUPS[k]:
            singles[i].append(square_class(i, 1 << j))
    counts = []
    solutions = []
    for group in best:
        rows = [list(columns) for columns in singles]
        count = 1
        for f in group:
            row, = {i for i, b in options[f]}
            support = span(singles[row])
            classes = {square_class(i, b) for i, b in options[f]}
            reference = min(classes)
            assert all(c ^ reference in support for c in classes)
            rows[row].append(reference)
            assert expanded[f] == len(options[f]) << len(singles[row])
            count *= expanded[f]
        counts.append(count)
        solutions.append([span(r) for r in rows])
    assert counts == [1 << 39]*3
    print("Equivalent minimum product selections", sum(counts))
    assert all(r == solutions[0] for r in solutions)


def composite_matches(binary, trial, classes, pattern):
    """Test the five products through the known unrestricted composite match."""
    from prime_thirteen_copies_check import MATCHES

    hits = ordinary_matches(binary, trial, classes, MAIN, MATCHES[4], FIVE)
    assert hits == [
        LAST, 13_318_040_756_047, 13_582_899_161_023, 13_754_621_534_527,
        28_551_202_133_767, 29_452_148_610_127, 29_794_365_582_463,
        33_303_840_941_167, 34_784_342_346_367,
    ]
    composite = [[i+1 for i, row in enumerate(evidence(a))
                  if len(row) != 1 or row[0][1] > 1] for a in hits]
    print("Starts and composite rows", list(zip(hits, composite)))
    assert composite[:3] == [[], [1, 6, 7, 10, 11, 12], [4, 6, 7, 9]]
    assert (hits[1]+11*STEP) % 2_612_791 == 0 and 2_612_791 % 4 == 3
    assert first_repeat(pattern, hits[1:], ((12, 11, 13),)) == hits[2]
    # Every local sign on the next rival is a combination of the two
    # reference signs. Check the criterion and the actual subsets separately.
    for i in ROWS:
        allowed = {0, ORIGINAL[i], pattern[i], ORIGINAL[i] ^ pattern[i]}
        assert all(v in allowed for p, e, v in evidence(hits[2])[i])
        for b in products(i, pattern[i], include_singles=True):
            assert not rejects(hits[2], i, b)


def main():
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    ctx.threads = 1
    with CSV.open() as stream:
        starts = [int(row["start"]) for row in DictReader(stream)]
    assert starts == sorted(set(starts)) and START not in starts and len(starts) == 184
    assert starts[-1] == LAST and CSV.read_text() == certificate(starts)
    live = windows()
    upper_bounds(live, starts)
    lower_bounds(live, starts)


if __name__ == "__main__":
    main()
