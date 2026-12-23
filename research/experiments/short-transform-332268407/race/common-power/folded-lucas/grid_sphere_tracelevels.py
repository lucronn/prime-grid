"""Independent information in separate trace levels and joint residue filters."""
from math import factorial, gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_record_level7_predict import LAST, WIDTH, pixels
from grid_strip_holdout import small_primes

LIMIT = 4096
ODD_PERIOD = lcm(*range(1, LIMIT, 2))
TOY_POWER = 1 << 29


def cells(p, e, signed, ternary_depth):
    """Observed signed traces or square complements at p^e after screening."""
    if not e:
        return 1
    lifts = p ** (e-1)
    if p == 3:
        if ternary_depth:
            return 3 ** max(0, e-ternary_depth)
        return (2 if signed else 1)*lifts
    removed = lifts if p % 8 in (1, 7) else 0
    if signed:
        return p**e - 2*removed
    squares = 1 + sum((p-1)*p**(k-1)//2 for k in range(e, 0, -2))
    return squares - removed


def rank_profile(cutoff, signed, ternary_depth):
    """Cumulative rank when every admissible tuple occurs, upper bound otherwise."""
    total = 0
    for m in range(1, cutoff+1, 2):
        change = 1
        for prime, e in fmpz(m).factor():
            p = int(prime)
            change *= cells(p, e, signed, ternary_depth) - cells(p, e-1, signed, ternary_depth)
        total += change
        yield m, total


def large_ranks():
    for depth, size in [(0, 12266668), (104795162-4096, 25378687)]:
        for signed in (True, False):
            prev = 0
            for m, rank in rank_profile(24000, signed, depth):
                if m == LIMIT-1:
                    print("Fixed 3-adic digits, signed, rank at 4096", depth, signed, rank)
                if rank >= size:
                    print("First sufficient dimension, prior rank, new rank", m, prev, rank)
                    break
                prev = rank
            else:
                raise AssertionError("Insufficient cutoff")


def large_companions():
    """Lower bounds for each admissible simultaneous residue class."""
    log2 = arb(2).log()
    assert ODD_PERIOD % 3**7 == 0 and ODD_PERIOD % 3**8
    assert ODD_PERIOD//3**7 > 2*189812531
    assert 11*2389*12641 == 332192839
    assert all(fmpz(n).is_prime() for n in (11, 2389, 12641, 332192857))
    assert 332192839//11 < 166096393-6144
    assert 332192837*log2 > 100000000*arb(10).log()

    mertens = prod(arb(p)/(p-1) for p in small_primes(LIMIT))
    log_bound = 29*log2
    upper = arb.const_euler().exp()*log_bound*(1 + 1/(5*log_bound**2))
    root_sum = 2*(upper/mertens).log()
    fraction = (-root_sum/(1-arb(2)/LIMIT)).exp() - root_sum**8/factorial(8)
    assert 0 < root_sum < arb("1.762") and fraction > arb("0.1693")
    print("Sum bound and retained fraction", root_sum, fraction)

    log3 = arb(3).log()/log2
    widths = [
        (332192841, 166096393-6144 + arb(ODD_PERIOD).log()/log2, 1, 1, 255),
        (332192859, 256+(104795162-4096)*log3 + arb(ODD_PERIOD//3**7).log()/log2,
         log3, 2, 358),
    ]
    for e, log_step, extra, classes, exponent in widths:
        # One side of the interval, fixing the real sign of the trace.
        log_length = (e-1)//2 + 2 - log3 - log_step - extra
        count = classes * (((log_length*log2).exp()-1)*fraction - 2**213)
        assert count > 2**exponent
        print("E, log2 interval length, log2 lower bound", e, log_length, count.log()/log2)


def lower_traces():
    """All possible proper-order traces at D=27, with both signs."""
    values = set()
    for d in (1, 3, 9):
        lim = isqrt(4 << d)
        for x in range(-lim, lim+1):
            if not x % 2:
                continue
            last, current = 2, x
            for _ in range(2, 27//d+1):
                last, current = current, x*current-(last << d)
            values.add(current)
    return values


def parity(n):
    return (prod(e+1 for _, e in fmpz(n).factor())//2) % 2


def toy_readout(traces, targets, depth, signed, flags):
    """Direct binary elimination, adding one odd level at a time."""
    ordered = [t for t in traces if t in targets] + [t for t in traces if t not in targets]
    rows = {}
    # Simulate the input tables with divisor counts. Independently check the
    # resulting target bits against both halves of the actual grid.
    marks = sum(parity(TOY_POWER-t*t) << i for i, t in enumerate(ordered))
    ntarget = len(targets)
    known = {}
    previous = 0
    for m, bound in rank_profile(99, signed, depth):
        buckets = [0]*m
        for i, t in enumerate(ordered):
            residue = (t if signed else TOY_POWER-t*t) % m
            buckets[residue] |= 1 << i
        for row in buckets:
            bit = (row & marks).bit_count() % 2
            while row:
                pivot = row.bit_length()-1
                if pivot not in rows:
                    rows[pivot] = row, bit
                    break
                pattern, answer = rows[pivot]
                row ^= pattern
                bit ^= answer
            else:
                assert bit == 0
        assert len(rows) <= bound
        if m <= 31:
            assert len(rows) == bound
        constraints = sum(pivot < ntarget for pivot in rows)
        if constraints > previous:
            known[m] = constraints
            previous = constraints
        if constraints == ntarget:
            break
    assert previous == ntarget
    decoded = 0
    for i, t in enumerate(ordered[:ntarget]):
        row, observed = rows[i]
        answer = observed ^ ((row & decoded).bit_count() % 2)
        assert answer == flags[TOY_POWER-t*t]
        decoded |= answer << i
    return known


def grid_controls():
    excluded = lower_traces()
    wheel = prod(small_primes(127))
    candidates = []
    for t in range(-16383, 16384, 2):
        n = TOY_POWER-t*t
        if t % 3 and n <= LAST and t not in excluded and gcd(n, wheel) == 1:
            candidates.append(t)
    groups = [
        # Base, center, step, target modulus, fixed ternary digits
        (2, 1, 16, 512, 0),
        (3, 61, 36, 243, 2),
        (3, 79, 36, 243, 2),
    ]
    assert (61**2 - TOY_POWER + 1) % 243 == 0
    panels = []
    for a, center, step, modulus, depth in groups:
        traces = [t for t in candidates if (t-center) % step == 0]
        targets = {t for t in traces if (t-(1 if a == 2 else 61)) % modulus == 0}
        panels.append((a, traces, targets, step, depth))
    flags = pixels([TOY_POWER-t*t for _, group, *_ in panels for t in group])
    assert all(bool(fmpz(n).is_prime()) == bool(v) for n, v in flags.items())
    print("Distinct labels checked with viewer and FLINT", len(flags))
    for a, traces, targets, step, depth in panels:
        joint = lcm(step, 3, 5, 7)
        assert len({t % joint for t in targets}) == len(targets)
        pairs = [(t, z) for t in sorted(targets) for z in traces
                 if (z-t-joint) % (a*joint) == 0]
        assert {t for t, _ in pairs} == targets and not any(z in targets for _, z in pairs)
        opposite = [(t, z) for t, z in pairs if flags[TOY_POWER-t*t] != flags[TOY_POWER-z*z]]
        print("Base, t mod 4, all, targets, pairs, disagreements",
              a, traces[0] % 4, len(traces), len(targets), len(pairs), len(opposite))
        for t in next(pair for pair in opposite if flags[TOY_POWER-pair[0]**2]):
            n = TOY_POWER-t*t
            print("Trace, label, column, row, factors", t, n, (LAST-n) % WIDTH, (LAST-n)//WIDTH,
                  fmpz(n).factor())
        for signed in (True, False):
            changes = toy_readout(traces, targets, depth, signed, flags)
            print("Signed, cutoff -> independent target bits", signed, changes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    grid_controls()
    large_ranks()
    large_companions()
    print("CPU seconds excluding Node", round(process_time()-start, 3))
