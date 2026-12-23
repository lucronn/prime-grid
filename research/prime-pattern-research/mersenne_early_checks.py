"""Stop a damaged PRP span early, then certify the checkpoint used for replay."""

import argparse
from collections import Counter
from dataclasses import dataclass
from itertools import pairwise, product
from math import gcd

from mersenne_direct_checks import direct
from mersenne_prefix_recovery import (
    Prefix, checked_replay, cuts, exact_power, locate, passes, pow_small_prime, terminal_divisor,
)


@dataclass(frozen=True)
class Stop:
    advanced: int
    retained: int
    value: int


def scan(seed, length, block, parts, stride, modulus, advance, *, subdivisions=1, check=passes):
    """Read up to the first alarm, retaining the last interval's restart options.

    advance(value, gap, end_position) supplies the next residue. The original and
    saved control points use the coarse grid. A separate fine alarm never certifies
    any point, even if it reads the coarse channel-zero product.
    """
    if block < 2 or block % 2 or not 2 <= stride <= block or block % stride:
        raise ValueError("expected even main spacing and an aligned diagnostic stride")
    if not 0 < seed < modulus or length <= block:
        raise ValueError("expected a nonzero seed and at least one full block")
    if parts < 1 or subdivisions < 1:
        raise ValueError("expected a positive partition")
    n, remainder = divmod(length-1, block)
    first = remainder+1
    positions = set(cuts(n, parts*subdivisions))
    probes = cuts(n, parts)
    last = probes[-1] if probes else 0
    fine = stride < block and last > 0
    previous = None
    local = []

    def stop(at):
        def evaluate(point, k):
            return check(point, k, seed, modulus, first, block)

        # Inspect internal checkpoints only in the current failed interval.
        candidate = locate(local, evaluate)
        if candidate is not None and evaluate(candidate, 2):
            return Stop(at, first + candidate.blocks*block, candidate.value)
        if previous is not None:
            # Only the coarse protocol has a saved pass for row zero.
            missing = range(3) if fine else (1, 2)
            if all(evaluate(previous, k) for k in missing):
                return Stop(at, first + previous.blocks*block, previous.value)
        return Stop(at, 0, seed)

    fine_first = (first-1) % stride + 1
    extra = 1
    x = seed
    position = 0
    if fine:
        for t in range(fine_first, first, stride):
            x = advance(x, t-position, t)
            position = t
            extra = extra*x % modulus
    x = advance(x, first-position, first)
    products = [x] * 3
    for j in range(1, n+1):
        at = first + j*block
        if fine and j <= last:
            for t in range(at-block+stride, at, stride):
                x = advance(x, stride, t)
                extra = extra*x % modulus
            x = advance(x, stride, at)
        else:
            x = advance(x, block, at)
        if j in probes or j == n:
            point = Prefix(j, x, tuple(products))
            if not x:
                return stop(at)
            if j == n:
                if all(check(point, k, seed, modulus, first, block) for k in range(3)):
                    return Stop(length, length, x)
                return stop(at)
            if fine:
                # Q includes exactly the coarse interiors. R holds the rest.
                merged = products[0]*extra % modulus
                if x != direct(merged, seed, 0, fine_first, stride, modulus):
                    return stop(at)
            elif not check(point, 0, seed, modulus, first, block):
                return stop(at)
            # A genuine row-zero pass needs only X, J1 and J2 at this boundary.
            previous = point if fine else Prefix(j, x, (None, products[1], products[2]))
            del point
            local.clear()
        elif j in positions:
            local.append(Prefix(j, x, tuple(products)))
        for k in range(3):
            products[k] = pow(products[k], 1 << k, modulus)*x % modulus
    raise RuntimeError("missing terminal comparison")


def finish(result, length, modulus, block, attempts=()):
    """Use fresh checks or exact replay, retaining only the scheduled endpoint."""
    remaining = length - result.retained
    if not remaining:
        return result.value, None
    value = checked_replay(result.value, remaining, modulus, block, attempts, exact_power)
    if value:
        return value, None
    factor = terminal_divisor(result.value, modulus)
    if factor is None:
        raise ArithmeticError("exact zero replay from a unit")
    return None, factor


def forced(verdicts):
    """All observed triples with one arbitrarily replaced comparison."""
    for k, bit in product(range(3), (False, True)):
        changed = list(verdicts)
        changed[k] = bit
        yield tuple(changed)


def exhaustive():
    # All nonzero seeds, at most two wrong sample transitions. Each position
    # can have a different bad channel, fixed across its cached and later tests.
    counts = Counter()
    omitted = Counter()
    for modulus in (5, 7, 8, 10, 11, 14, 25):
        residues = range(modulus)
        unit = [gcd(x, modulus) == 1 for x in residues]
        kind = ["zero" if x == 0 else "unit" if unit[x] else "nonunit" for x in residues]
        step = [pow(x, 16, modulus) for x in residues]
        for seed, first in product(range(1, modulus), (1, 2)):
            initial = pow(seed, 1 << first, modulus)
            exact = step[step[initial]]

            def variants(point):
                return tuple(forced(passes_list(point, seed, modulus, first)))

            for x, y in product(residues, repeat=2):
                earlier = variants(Prefix(1, y, (x, x, x)))
                products = tuple(pow(x, 1 << k, modulus)*y % modulus for k in range(3))
                ends = (step[y],) if x != initial and y != step[x] else residues
                for z in ends:
                    later = variants(Prefix(2, z, products))
                    for before, after in product(earlier, later):
                        if not y or not before[0]:
                            path, start, result = "early", seed, exact
                        elif z and all(after):
                            path, start, result = "keep", seed, z
                        elif before[1] and before[2]:
                            path, start, result = "suffix", y, step[y]
                        else:
                            path, start, result = "full", seed, exact
                            if unit[step[y]] and step[y] != exact:
                                if before[2]:
                                    omitted[1] += 1
                                if before[1]:
                                    omitted[2] += 1
                        counts[path, kind[result]] += 1
                        if unit[result]:
                            assert unit[seed] and result == exact
                        if not result:
                            assert 1 < gcd(start, modulus) < modulus
    assert sum(counts.values()) == 4_195_656 and omitted == {1: 59352, 2: 5376}
    print("exhaustive", sum(counts.values()), dict(counts), "wrong units if omitted", dict(omitted))


def passes_list(point, seed, modulus, first):
    return [passes(point, k, seed, modulus, first, 4) for k in range(3)]


def adverse():
    for modulus, missing in ((11, 1), (7, 2)):
        before = passes_list(Prefix(1, 4, (2, 2, 2)), 1, modulus, 1)
        before[0] = True
        assert before[missing] is False and before[3-missing]
        assert pow(4, 16, modulus) == 4 != 1

    # A corrupted cached row zero and a later lie on row two at the SAME
    # checkpoint exceed the budget. They would admit a wrong unit.
    witnesses = {1: 116, 5: 18, 9: 98, 13: 74}

    def sample(x, gap, end):
        return witnesses[end]

    def change_channel(point, k, seed, modulus, first, block):
        if point.blocks == 1 and k in (0, 2):
            return True
        return passes(point, k, seed, modulus, first, block)

    bad = scan(3, 13, 4, 3, 4, 127, sample, check=change_channel)
    assert bad == Stop(9, 5, 18)
    assert finish(bad, 13, 127, 4) == (74, None) and exact_power(3, 13, 127) == 9
    assert finish(Stop(5, 0, 4), 9, 8, 4) == (None, 4)
    # A fine alarm pass cannot substitute for a coarse comparison. Damage
    # only J1 at the candidate checkpoint. Its coarse row zero still rejects.
    fine_samples = {1: 1, 3: 9, 5: 5, 9: 5}

    def forged_row(point, k, seed, modulus, first, block):
        if point.blocks == 1 and k == 1:
            point = Prefix(1, 5, (1, 3, 1))
        return passes(point, k, seed, modulus, first, block)

    prefix = Prefix(1, 5, (1, 1, 1))
    assert direct(9, 3, 0, 1, 2, 11) == 5
    assert [forged_row(prefix, k, 3, 11, 1, 4) for k in range(3)] == [False, True, True]
    decision = scan(3, 9, 4, 2, 2, 11, lambda x, gap, end: fine_samples[end], check=forged_row)
    assert decision == Stop(9, 0, 3) and finish(decision, 9, 11, 4) == (9, None)
    assert exact_power(5, 4, 11) == 5
    print("omitted checks, changed channel and reliable zero controls passed")


def injections():
    """Every coarse transition in the first full-sized proof span, on a small prime."""
    modulus, block, first, n = 1_000_003, 1024, 128, 371
    length = first+n*block
    expected = pow_small_prime(3, length, modulus)
    endpoints = [first+j*block for j in cuts(n, 8)] + [length]
    for stride, subdivisions in ((1024, 1), (512, 1), (256, 1), (256, 4)):
        checkpoints = [first+j*block for j in cuts(n, 8*subdivisions)]
        losses = Counter()
        for multiplier in (2, 0, -1):
            for j in range(n+1):
                bad = first+j*block
                last = 0

                def advance(value, gap, end):
                    nonlocal last
                    assert end == last+gap
                    last = end
                    result = pow_small_prime(value, gap, modulus)
                    return result*multiplier % modulus if end == bad else result

                result = scan(3, length, block, 8, stride, modulus, advance,
                              subdivisions=subdivisions)
                stop = next(t for t in endpoints if t >= bad)
                start = max((t for t in checkpoints if t < bad), default=0)
                assert result.advanced == stop == last and result.retained == start
                assert pow_small_prime(result.value, length-start, modulus) == expected
                weight = first if not j else block
                losses["repeated"] += (stop-start)*weight
                losses["discarded by deferred"] += (length-start)*weight
        mean = losses["repeated"]/(3*length)
        saved = 1-losses["repeated"]/losses["discarded by deferred"]
        print(f"stride {stride} x{subdivisions}, 1116 correct, mean lost steps {mean:.5f}, "
              f"saved vs deferred {saved:.5%}")

    # A false alarm confined to one fine sample can cost a replay, even when
    # every coarse sample agrees. A pair that cancels in the fine product can
    # evade the early alarm. It must still face the original coarse checks.
    checks = Counter()
    for a, b in product(range(1, 9), (2, 4)):
        length = a + 4*8
        target = exact_power(3, length, modulus)
        for position in range(1, length+2):
            def fault(x, gap, end):
                value = exact_power(x, gap, modulus)
                return -value % modulus if end == position else value

            decision = scan(3, length, 8, 4, b, modulus, fault)
            assert finish(decision, length, modulus, 8) == (target, None)
            checks["stopped" if decision.advanced < length else "at end"] += 1
            if position > length:
                assert decision.retained == length

    def cancel(x, gap, end):
        value = exact_power(x, gap, modulus)
        if end == 1:
            return 2*value % modulus
        if end == 3:
            return value*((modulus+1)//2) % modulus
        return value

    result = scan(3, 33, 8, 4, 2, modulus, cancel)
    assert result.advanced == 33 and result.retained == 0
    assert finish(result, 33, modulus, 8) == (exact_power(3, 33, modulus), None)
    print("variable first-gap sign controls", dict(checks), "fine cancellation caught at end")


def blind_spots():
    """Exercise alarms unique to the fine grid and pairs invisible to its product."""
    modulus, first, block, n, stride = 1_000_003, 128, 1024, 371, 256
    length = first + n*block
    target = pow_small_prime(3, length, modulus)
    last = cuts(n, 8)[-1]
    counts = Counter()
    for j in range(last):
        start = first+j*block
        for paired in (False, True):
            def advance(x, gap, end):
                value = pow_small_prime(x, gap, modulus)
                if end == start+stride:
                    return value*(2 if paired else -1) % modulus
                if paired and end == start+2*stride:
                    return value*((modulus+1)//2) % modulus
                return value

            checkpoint = scan(3, length, block, 8, stride, modulus, advance, subdivisions=4)
            if paired:
                # A pair of inverse fine errors collapses into a single coarse error.
                assert checkpoint == Stop(length, 0, 3)
                counts["missed until end"] += 1
            else:
                # The sign is gone at the very next square, before the coarse sample.
                assert checkpoint.advanced < length
                counts["unnecessary early replay"] += 1
            assert pow_small_prime(checkpoint.value, length-checkpoint.retained, modulus) == target
    print("fine-grid sensitivity", dict(counts))


def combined_faults():
    """Use the streaming path with two transition errors and a bad row per checkpoint."""
    stats = Counter()
    for modulus, first, stride in product((7, 8, 11, 25, 31, 127), (1, 3), (2, 4)):
        length = first + 8*4
        for seed, i, j, channel in product((3, 5), range(9), range(9), range(3)):
            if i >= j:
                continue

            def advance(x, gap, end):
                y = exact_power(x, gap, modulus)
                if end == first+4*i:
                    return (y+1) % modulus
                if end == first+4*j:
                    return (y-1) % modulus
                return y

            def verdict(point, k, start, m, gap, block):
                if k == (point.blocks+channel) % 3:
                    return True
                return passes(point, k, start, m, gap, block)

            result = scan(seed, length, 4, 4, stride, modulus, advance,
                          subdivisions=2, check=verdict)
            value, divisor = finish(result, length, modulus, 4)
            if divisor is None:
                divisor = terminal_divisor(value, modulus)
            if divisor is not None:
                assert 1 < divisor < modulus and modulus % divisor == 0
                stats["composite"] += 1
            else:
                assert gcd(seed, modulus) == 1 and value == exact_power(seed, length, modulus)
                stats["exact"] += 1
            stats["partial restart"] += 0 < result.retained < length
    print("two transition errors", dict(stats))


def native():
    from mersenne_gerbicz_cadence import controls

    stats = Counter()

    def replay(seed, modulus, length, spacing):
        # Power 7 has longer intervals. Power 10 includes five-step spans.
        block, stride = (6, 2) if spacing == 7 else (2, 2)
        n = (length-1)//block
        parts = min(4, n)
        subdivisions = min(2, n//parts)
        first = (length-1) % block + 1
        probes = [first+j*block for j in cuts(n, parts)] + [length]
        number = stats["spans"]
        position = probes[number % parts]
        factor = (0, 2, -1)[number % 3]

        def advance(x, gap, end):
            result = exact_power(x, gap, modulus)
            return result*factor % modulus if end == position else result

        decision = scan(seed, length, block, parts, stride, modulus, advance,
                        subdivisions=subdivisions)
        assert decision.advanced == position
        remaining = length-decision.retained

        def attempts():
            gap = (remaining-1) % block+1
            result = [decision.value, exact_power(decision.value, gap, modulus)]
            for _ in range(gap, remaining, block):
                result.append(exact_power(result[-1], block, modulus))
            stats["checked replacements"] += 1
            yield result

        value, divisor = finish(decision, length, modulus, block, attempts())
        assert divisor is None and value == exact_power(seed, length, modulus)
        stats["spans"] += 1
        stats["early"] += position < length
        stats["saved prefix"] += decision.retained > 0
        stats["lost steps"] += position-decision.retained
        stats["deferred losses"] += remaining
        return value

    controls(replay)
    assert stats["spans"] == 3456
    print("native", dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proofs", action="store_true")
    args = parser.parse_args()
    adverse()
    exhaustive()
    injections()
    blind_spots()
    combined_faults()
    if args.proofs:
        native()
