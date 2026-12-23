"""Recover a checked Mersenne proof point from two saved prefix products."""

import argparse
from collections import Counter
from dataclasses import dataclass
from itertools import pairwise, product
from math import gcd

from mersenne_direct_checks import costs, direct
from mersenne_geometric_checks import comparison
from mersenne_proof_power import proof_points


@dataclass(frozen=True)
class Prefix:
    blocks: int
    value: int
    products: tuple


def cuts(n, parts):
    if not 1 <= parts <= n:
        raise ValueError("a part must contain at least one full block")
    return tuple(i*n//parts for i in range(1, parts))


def capture(samples, modulus, parts):
    """Record X and the two direct rows BEFORE the update that includes X."""
    n = len(samples) - 2
    selected = set(cuts(n, parts))
    saved = []
    products = [samples[1]] * 3
    for j in range(1, n):
        x = samples[j+1]
        if j in selected:
            saved.append(Prefix(j, x, tuple(products[:2])))
        for k in range(3):
            products[k] = pow(products[k], 1 << k, modulus) * x % modulus
    return saved, Prefix(n, samples[-1], tuple(products))


def passes(point, k, seed, modulus, first, block):
    acc = point.products[k]
    if k == 2:
        left, right = comparison(acc, seed, point.value, k, first, block, point.blocks, modulus)
        return left == right
    right = direct(acc, seed, k, first + k*point.blocks, block, modulus)
    return point.value == right


def action(terminal, checks):
    first, second, ordinary = checks
    if terminal and first and second and ordinary:
        return "keep"
    # Either a later transition failed, or two intact rows certify the final point.
    if not terminal or not (first or second) or ordinary:
        return "probe"
    return "full"


def locate(saved, check):
    """Use row zero for navigation. Reuse only a positive point passing both rows."""
    low, high = -1, len(saved)
    while high - low > 1:
        mid = (low + high) // 2
        point = saved[mid]
        if point.value and check(point, 0):
            low = mid
        else:
            high = mid
    if low >= 0 and check(saved[low], 1):
        return saved[low]
    return None


def recover(samples, modulus, first, block, parts, replay):
    """Return a provisional boundary, replay length and any proper divisor found.

    The samples and positions are immutable. At most two transitions and one
    fixed comparison channel may be wrong. Use exact or checked replay and
    require a unit terminal before certifying any provisional boundaries.
    """
    if block < 2 or block % 2 or not 1 <= first <= block or not 0 < samples[0] < modulus:
        raise ValueError("expected even spacing, a valid first gap and a nonzero seed")
    seed = samples[0]
    saved, end = capture(samples, modulus, parts)

    def check(point, k):
        return passes(point, k, seed, modulus, first, block)

    decision = action(end.value, (check(end, k) for k in range(3)))
    if decision == "keep":
        return end.value, 0, None
    start = locate(saved, check) if decision == "probe" else None
    if start is None:
        length = first + block*end.blocks
    else:
        seed = start.value
        length = block*(end.blocks - start.blocks)
    value = replay(seed, length, modulus)
    if value:
        return value, length, None
    divisor = gcd(seed, modulus)
    if not 1 < divisor < modulus:
        raise ArithmeticError("zero replay from a unit or a noncanonical seed")
    return None, length, divisor


def checked_replay(seed, length, modulus, block, attempts, exact):
    """Accept a checked nonzero replacement or fall through to reliable arithmetic."""
    if length <= 0 or block < 2 or block % 2 or not 0 < seed < modulus:
        raise ValueError("invalid replay interval or seed")
    if length > block:
        n, rem = divmod(length - 1, block)
        for samples in attempts:
            if len(samples) != n+2 or samples[0] != seed:
                raise ValueError("incorrect replay seed or span length")
            _, end = capture(samples, modulus, 1)
            if end.value and all(passes(end, k, seed, modulus, rem+1, block) for k in range(3)):
                return end.value
    return exact(seed, length, modulus)


def terminal_divisor(value, modulus):
    """Finalize a chain. None certifies a unit, a proper divisor supersedes the chain."""
    if not 0 < value < modulus:
        raise ValueError("missing or noncanonical terminal")
    divisor = gcd(value, modulus)
    return None if divisor == 1 else divisor


def exhaustive():
    """Arbitrary transitions and one fixed damaged row, with both forced outcomes."""
    counts = Counter()
    plain = Counter()
    shortcuts = unsafe = 0
    for modulus in (5, 7, 8, 10, 11, 14, 25):
        residues = range(modulus)
        kind = ["zero" if not x else "unit" if gcd(x, modulus) == 1 else "nonunit"
                for x in residues]
        step = [pow(x, 16, modulus) for x in residues]
        for seed, first in product(range(1, modulus), (1, 2)):
            initial = pow(seed, 1 << first, modulus)
            exact = step[step[initial]]
            for x, y in product(residues, repeat=2):
                # If both incoming edges are wrong, the last edge must be exact.
                ends = (step[y],) if x != initial and y != step[x] else residues
                prefix = Prefix(1, y, (x, x))
                before = [passes(prefix, k, seed, modulus, first, 4) for k in range(2)]
                for z in ends:
                    _, end = capture((seed, x, y, z), modulus, 2)
                    after = [passes(end, k, seed, modulus, first, 4) for k in range(3)]
                    keep = z != 0 and sum(after) >= 2
                    plain["keep" if keep else "full", kind[z if keep else exact]] += 1
                    for k, final_bit, prefix_bit in product(range(3), (False, True), (False, True)):
                        full_checks = after.copy()
                        full_checks[k] = final_bit
                        decision = action(z, full_checks)
                        if decision == "keep":
                            path, result, start = "keep", z, seed
                        else:
                            tests = before.copy()
                            if k < 2:
                                tests[k] = prefix_bit
                            if y and all(tests) and decision == "probe":
                                path, result, start = "suffix", step[y], y
                                if full_checks[2] and full_checks[0] != full_checks[1]:
                                    shortcuts += 1
                            else:
                                if y and all(tests) and kind[step[y]] == "unit" and step[y] != exact:
                                    unsafe += 1
                                path, result, start = "full", exact, seed
                        counts[path, kind[result]] += 1
                        if kind[result] == "unit":
                            assert kind[seed] == "unit" and result == exact
                        if not result:
                            assert 1 < gcd(start, modulus) < modulus
    print("one-span outcomes", sum(plain.values()), dict(plain))
    assert sum(plain.values()) == 116_546 and sum(counts.values()) == 1_398_552
    assert shortcuts == 1728 and unsafe == 1792
    print("prefix outcomes", sum(counts.values()), dict(counts))
    print("ordinary-pass shortcuts", shortcuts, "wrong units without gate", unsafe)


def exact_power(x, steps, modulus):
    return pow(x, 1 << steps, modulus)


def adverse():
    # Ungated prefix reuse with k=0 damaged would return 4 instead of 1.
    saved, end = capture((1, 2, 4, 4), 7, 2)
    assert [passes(saved[0], k, 1, 7, 1, 4) for k in range(2)] == [False, True]
    assert [passes(end, k, 1, 7, 1, 4) for k in range(3)] == [False, True, False]
    assert action(4, (False, True, False)) == "full"
    assert exact_power(4, 4, 7) != exact_power(1, 9, 7)
    # Switching which channel is damaged after the end invalidates the shortcut.
    _, end = capture((3, 116, 18, 98, 74), 127, 3)
    forged = Prefix(3, 74, (end.products[0], 89, end.products[2]))
    assert not any(passes(forged, k, 3, 127, 1, 4) for k in range(2))
    old = Prefix(1, 18, (38, 116))
    assert all(passes(old, k, 3, 127, 1, 4) for k in range(2))
    assert exact_power(18, 8, 127) == 74 != exact_power(3, 13, 127)
    # Terminal zero on a true prime requires replay. A nonzero seed giving
    # zero under reliable replay certifies a composite, even with repeated factors.
    assert recover([3, 0, 0, 0], 7, 1, 4, 2, exact_power) == (exact_power(3, 9, 7), 9, None)
    assert recover([4, 0, 0, 0], 8, 1, 4, 2, exact_power) == (None, 9, 4)
    # Passing nonunit on the first span, then a zero rejection on the next.
    start, work, factor = recover([639, 623, 1780], 2047, 1, 4, 1, exact_power)
    assert (start, work, factor) == (1780, 0, None)
    end, work, factor = recover([start, 0, 0], 2047, 1, 4, 1, exact_power)
    assert work == 5 and factor is None and gcd(end, 2047) == 89
    print("adverse controls passed")


def pow_small_prime(value, steps, modulus):
    """Test oracle only. Reduce exponents for this one small prime."""
    assert modulus == 1_000_003
    return pow(value, pow(2, steps, modulus - 1), modulus)


def schedule():
    # Sweep all possible faulty transitions at the first native proof spacing.
    modulus, block, n, first, parts = 1_000_003, 1024, 371, 128, 16
    length = first + n*block
    assert proof_points(389_151_821, 10)[0] == length
    exact = pow_small_prime(3, length, modulus)
    for name, multiplier in (("rotation", 2), ("zero", 0), ("sign", -1)):
        work = Counter()
        for position in range(n+1):
            samples = [3]
            for j in range(n+1):
                value = pow_small_prime(samples[-1], first if j == 0 else block, modulus)
                samples.append(value * (multiplier if j == position else 1) % modulus)
            result, steps, divisor = recover(samples, modulus, first, block, parts, pow_small_prime)
            assert result == exact and divisor is None
            earlier = [first + j*block for j in cuts(n, parts) if j < position]
            assert steps == length - max(earlier, default=0)
            work[steps] += first if position == 0 else block
        mean = sum(steps*weight for steps, weight in work.items()) / length
        print(name, "locations", n+1, "replay range", min(work), max(work),
              f"weighted mean {mean:.4f} steps, saved {1-mean/length:.4%}")


def retry_trials():
    """Damage the attempted repairs as well as the original proof point."""
    modulus, block, n, first = 1_000_003, 1024, 371, 128
    length = first + n*block
    target = pow_small_prime(3, length, modulus)
    counts = Counter()

    def trajectory(seed, steps):
        gap = (steps - 1) % block + 1
        samples = [seed, pow_small_prime(seed, gap, modulus)]
        for _ in range(gap, steps, block):
            samples.append(pow_small_prime(samples[-1], block, modulus))
        return samples

    def reliable(seed, steps, m):
        counts["reliable"] += 1
        return pow_small_prime(seed, steps, m)

    def attempts(seed, steps, failures):
        for attempt in range(2):
            counts["attempts"] += 1
            samples = trajectory(seed, steps)
            if attempt < failures:
                if attempt == 0:
                    # The first row alone misses these opposite transition errors.
                    samples[-2] = 2*samples[-2] % modulus
                    samples[-1] = pow_small_prime(samples[-2], block, modulus)*((modulus+1)//2) % modulus
                else:
                    samples[-1] = 0
            yield samples

    for position in (0, *cuts(n, 16)):
        samples = trajectory(3, length)
        samples[position+2:] = [0]*(n-position)
        for failures in range(3):
            def replace(seed, steps, m):
                trials = attempts(seed, steps, failures)
                return checked_replay(seed, steps, m, block, trials, reliable)

            value, work, factor = recover(samples, modulus, first, block, 16, replace)
            assert value == target and factor is None and terminal_divisor(value, modulus) is None
            assert work == (length if not position else (n-position)*block)
            counts["restored"] += 1
    assert counts == {"restored": 48, "attempts": 80, "reliable": 16}
    # A checked replacement can be provisionally nonzero yet still need the terminal GCD.
    candidate = checked_replay(639, 5, 2047, 4, [[639, 623, 1780]], exact_power)
    assert terminal_divisor(candidate, 2047) == 89
    print("retry controls", dict(counts))


def native():
    from mersenne_gerbicz_cadence import controls

    stats = Counter()

    def replay(seed, modulus, length, spacing):
        block = 6 if spacing == 7 else 2
        first = (length-1) % block + 1
        n = (length-first) // block
        samples = [seed, exact_power(seed, first, modulus)]
        for _ in range(n):
            samples.append(exact_power(samples[-1], block, modulus))
        target = samples[-1]
        # Alternate zero, wrong nonzero and two opposite errors on successive spans.
        mode = stats["spans"] % 3
        if mode == 0:
            samples[-1] = 0
        elif mode == 1:
            samples[-1] = 2*target % modulus
        else:
            samples[-2] = 2*samples[-2] % modulus
            samples[-1] = exact_power(samples[-2], block, modulus) * ((modulus+1)//2) % modulus
        def repair(start, steps, m):
            def attempts():
                gap = (steps-1) % block + 1
                trial = [start, exact_power(start, gap, m)]
                for _ in range(gap, steps, block):
                    trial.append(exact_power(trial[-1], block, m))
                # Force a rejection, then offer the intact replacement.
                yield trial[:-1] + [0]
                stats["second attempts"] += 1
                yield trial

            return checked_replay(start, steps, m, block, attempts(), exact_power)

        result, steps, divisor = recover(samples, modulus, first, block, min(n, 4), repair)
        assert result == target and divisor is None
        stats["spans"] += 1
        assert steps > 0
        stats["full" if steps == length else "suffix"] += 1
        stats["original steps"] += length
        stats["replayed steps"] += steps
        return result

    controls(replay)
    assert stats["spans"] == 3456 and stats["second attempts"] > 0
    print("native controls", dict(stats))


def boundaries(length, parts):
    first = length - 371*1024
    assert 1 <= first <= 1024
    return [0] + [first + 1024*j for j in cuts(371, parts)] + [length]


def replay_fraction(lengths, parts):
    """Step-weighted suffix work if the first affected sample splits pass from fail."""
    suffix_steps = full_steps = 0
    for length, count in lengths.items():
        edges = boundaries(length, parts)
        suffix_steps += count*sum((b-a)*(length-a) for a, b in pairwise(edges))
        full_steps += count*length**2
    return suffix_steps/full_steps


def arithmetic(steps):
    squares, products = costs(steps, 1024)
    return steps + squares + 1.5*products


def retry_prices(data, lengths, ordinary, triple, storage, probes, common):
    """Two freshly checked attempts on the suffix, then a reliable CPU replay."""
    from mersenne_crossover_t4 import totals

    starts, _, _, reads, checks = data
    fixed = (starts[1][0] + starts[1][2] + reads[1] + sum(row[1] for row in checks[1]))/1000
    mean_length = sum(lengths.elements()) / lengths.total()
    mean_work = sum(count*arithmetic(length) for length, count in lengths.items())/lengths.total()
    whole = totals(data, 1, projected=True)/1000
    seconds_per_square = (whole - fixed)/mean_work
    weighted = Counter()
    for length, count in lengths.items():
        edges = boundaries(length, 16)
        for a, b in pairwise(edges):
            weighted[length-a] += count*(b-a)
    mean_retry = sum(t*count for t, count in weighted.items()) / weighted.total()
    mean_ops = sum(arithmetic(t)*count for t, count in weighted.items()) / weighted.total()
    retry = fixed + seconds_per_square*mean_ops
    slow = fixed + .7898870833*mean_retry
    full_cpu = fixed + .7898870833*mean_length
    print(f"checked suffix {mean_retry:.4f} steps, {mean_ops:.4f} square units, "
          f"{retry:.5f} GPU s, {slow:.3f} CPU s")
    # Conditional rejection rate can be much higher on a retry than on the first attempt.
    for rate in (0, .01, .05, .10, 1):
        alarm = probes + (1+rate)*retry + rate**2*slow
        full_alarm = (1+rate)*whole + rate**2*full_cpu
        limit = (ordinary-triple-storage)/alarm
        base = (triple+.05*full_alarm)*1024 + common
        recovered = (triple+storage+.05*alarm)*1024 + common
        print(f"conditional rejection {rate:.0%}, alarm {alarm:.4f} s, "
              f"break-even {limit:.5%}, at 5% alarms days {base/86400:.4f} {recovered/86400:.4f}, "
              f"saved vs whole {1-recovered/base:.5%}")


def prices():
    """Reprice the archived comparison without starting a GPU."""
    from contextlib import redirect_stdout
    import io
    from statistics import mean

    from mersenne_crossover_t4 import EXPONENT, totals
    from mersenne_native_t4 import CROSSOVER_RUN, inspect_run
    from mersenne_proof_power import service

    with redirect_stdout(io.StringIO()):
        data = inspect_run(CROSSOVER_RUN)
    starts, blocks, _, reads, checks = data
    ordinary, triple = [totals(data, i, projected=True)/1000 for i in (0, 1)]
    gcd_price = 196.405363191
    triple += gcd_price/1024
    fixed = (starts[0][0]+starts[0][2]+reads[0]+sum(checks[0][0]))/1000
    probe0, probe1 = [(sum(row)+reads[1])/1000 for row in checks[1][:2]]
    copy = starts[1][2]/1000
    points = proof_points(EXPONENT, 10)
    lengths = Counter(b-a for a, b in pairwise([0]+points))
    main_rate = mean(row[0] for row in blocks[0])/1024/1000
    proof, cpu = service(10, (points[0], 1013, 7), 0, main_rate, .7898870833)
    common = proof + cpu + (gcd_price-180)*11
    old = ordinary*1024+common
    print(f"seconds ordinary {ordinary:.6f}, triple {triple:.6f}, fixed {fixed:.6f}, "
          f"probes {probe0:.6f} {probe1:.6f}, snapshot {copy:.9f}")
    for parts in (1, 2, 4, 8, 16, 32):
        ratio = replay_fraction(lengths, parts)
        storage = (parts-1)*copy
        probes = (parts.bit_length()-1)*probe0 + (probe1 if parts > 1 else 0)
        localized = fixed+(ordinary-fixed)*ratio
        margin = ordinary-triple-storage
        print(f"{parts} parts, MiB {(parts-1)*240}, fraction {ratio:.9f}, "
              f"copy {storage:.5f} s, probes {probes:.3f} s, alarm {localized+probes:.4f} s, "
              f"break-even {margin/(localized+probes):.5%}")
        if parts != 16:
            continue
        for share in (0, .5, 1):
            alarm = probes + share*localized + (1-share)*ordinary
            print(f"localized {share:.0%}, break-even {margin/alarm:.5%}")
        for incidence in (0, .01, .05, .10):
            full = (triple + incidence*ordinary)*1024 + common
            reduced = (triple + storage + incidence*(localized+probes))*1024 + common
            print(f"alarms {incidence:.0%}, serial days {old/86400:.4f} {full/86400:.4f} "
                  f"{reduced/86400:.4f}, saved vs full rollback {1-reduced/full:.5%}, "
                  f"vs ordinary {1-reduced/old:.5%}")
        for pairs in (range(4), range(4, 8)):
            base, short = [totals(data, i, projected=True, pairs=pairs)/1000 for i in (0, 1)]
            half_margin = base-short-gcd_price/1024-storage
            print("pairs", pairs, f"break-even {half_margin/(probes+fixed+(base-fixed)*ratio):.4%}")
        # Sensitivity if the only trusted fallback were a serial folded-square replay.
        slow = probes + fixed + .7898870833*ratio*EXPONENT/1024
        print(f"CPU fallback break-even {(ordinary-triple-storage)/slow:.5%}")
        retry_prices(data, lengths, ordinary, triple, storage, probes, common)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proofs", action="store_true")
    parser.add_argument("--price", action="store_true", help="replay archived T4 timings offline")
    args = parser.parse_args()
    if args.price:
        prices()
    else:
        adverse()
        exhaustive()
        schedule()
        retry_trials()
    if args.proofs:
        native()
