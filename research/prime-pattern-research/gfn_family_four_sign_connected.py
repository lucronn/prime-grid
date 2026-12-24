"""Replay true Euler prefixes on connected signed-square paths."""

import argparse
from itertools import combinations, permutations
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import arb, ctx
from gmpy2 import powmod

from gfn_family_four_sign_fused import check_tables
from gfn_family_four_sign_host import FIELDS, invoke
from gfn_family_four_sign_interval import U, grid, power, programs, unit
from gfn_family_four_sign_match import targets


FIRST, WIDTH, INTERIORS = 12, 30, 3
CARRY_FIRST, CARRY_WIDTH = 30, 48
LENGTH = FIRST+WIDTH*INTERIORS
TARGET = 1 << 21
ARMS = "base", "fold", "pair"


def extract(case, n, precision, length=LENGTH, width=WIDTH):
    """Bound the full signed exponent using each real embedding separately."""
    x, y, _, sign = case
    m = 2*n
    with ctx.workprec(precision):
        root = arb(2).sqrt()
        factors = []
        for s in (root, -root):
            v = (x+y*s)**m
            factors.append(v*v-sign*s*v+1)
        exponent = (factors[0]*factors[1]-1)/2
        shift = int((exponent.log()/arb(2).log()).floor().unique_fmpz())
        prefix = int((exponent / arb(2)**(shift-length)).floor().unique_fmpz())
        assert prefix.bit_length() == length+1
        leading_log = 2*m*arb(abs(x*x-2*y*y)).log() - (shift-length+1)*arb(2).log()
        assert prefix == int(leading_log.exp().floor().unique_fmpz())
        if n == TARGET:
            assert exponent > arb(10)**99_999_999/2
            assert shift+2 < 2**width-2
        return shift, prefix


def prepare(case, n, carry=False):
    first, width = (CARRY_FIRST, CARRY_WIDTH) if carry else (FIRST, WIDTH)
    length = first+width*INTERIORS
    shift, exponent = extract(case, n, 256, length, width)
    assert (shift, exponent) == extract(case, n, 384, length, width)
    if n == 64:
        x, y, _, sign = case
        norm = power.components(x, y, 2*n)[power.SIGNS.index(-sign)][2]
        exact = (norm-1)//2
        assert exact.bit_length() == shift+1 and exact >> (shift-length) == exponent
    bits = bin(exponent)[3:]
    payload, reference, (counts,) = programs(
        (*case, n), first, width, INTERIORS, bits, styles=("decorated",))
    assert reference == exponent
    print("Input, words, exponent length, leading integer, timed ones, check ops",
          case, n, shift+1, exponent, bits[30:].count("1"), counts)
    return payload, exponent, counts


def confirm(case, exponent, digits):
    x, y, k, sign = case
    assert len(digits) == 64
    generator = power.components(x, y, 128)[power.SIGNS.index(-sign)]
    expected = int(powmod(3, exponent, generator[2]))*U
    a, b = grid.eighth(x, y)
    c, d = power.project(power.shift(digits, 1), [0]*64, a, b)
    u, v = unit(k)
    value = c*u+2*d*v, c*v+d*u
    assert power.agrees(value, generator, expected)
    assert not power.agrees(value, generator, expected+1)


def summarize(samples, sequence, clocks, ticks, arms):
    for column, name, unit_cost in ((0, "CPU", ticks), (1, "wall", 10**9)):
        grouped = [[row[2*i+column] for i in range(len(arms))] for row in samples]
        totals = [sum(group)/unit_cost for group in zip(*grouped, strict=True)]
        setup, plan, prefix, draws, checks, decode, verdict, *restore = (
            t/unit_cost for t in clocks[column::2])
        common = setup+prefix+draws+checks+decode+verdict
        visits = [common+cost+restore[i]+(plan if arms[i] != "base" else 0)
                  for i, cost in enumerate(totals)]
        print(name, "setup plan prefix draws check steps decode verdict restarts",
              *(f"{t:.6f}" for t in [setup, plan, prefix, draws, checks, decode, verdict, *restore]))
        steps = 144 if "carry" in arms else 72
        print(name, steps, "squares then charged visits", *(f"{t:.6f}" for t in totals+visits))
        for a, b in combinations(range(len(arms)), 2):
            wins = sum(row[b] < row[a] for row in grouped)
            savings = []
            for first in (a, b):
                selected = [row for i, row in enumerate(grouped)
                            if sequence[i].index(first) < sequence[i].index(a+b-first)]
                assert len(selected) == 6
                savings.append(100*(1-sum(row[b] for row in selected)/sum(row[a] for row in selected)))
            gain = 100*(1-totals[b]/totals[a])
            complete = 100*(1-visits[b]/visits[a])
            passed = wins >= 9 and min(savings) > 0 and complete > 0
            if arms[b] == "carry" and name == "CPU":
                passed = passed and gain >= 5
            print(name, arms[a], arms[b], "wins, gain %, each order, charged %, pass", wins,
                  *(round(t, 5) for t in (gain, *savings, complete)), passed)


def dense_report(output, weight, ticks):
    for n in (32768, TARGET):
        tag, size, k, *times = next(output).split()
        assert tag == "dense" and (int(size), int(k)) == (n, weight)
        assert len(times) == 6 and min(map(int, times)) > 0
        for column, name, units in ((0, "CPU", ticks), (1, "wall", 10**9)):
            setup, pair, lanes = [int(t)/units for t in times[column::2]]
            gain = 100*(1-lanes/pair)
            print("Dense", n, weight, name, "setup pair lanes savings %", setup, pair, lanes,
                  round(gain, 5), "pass" if gain >= 2 else "fail")


def run(cases, binary, check, physical, reverse, lanes=False, triage=False, carry=False):
    arms = ("pair", "lanes") if lanes else ARMS
    flags = ["--lanes"] if lanes else []
    if carry:
        arms, flags = ("lanes", "carry"), ["--carry"]
    paths = len(arms)
    if triage:
        flags.append("--triage")
    jobs = [(case, 64) for case in cases]
    if physical:
        jobs.append((cases[2 if reverse else 1], TARGET))
    experiments = [prepare(case, n, carry) for case, n in jobs]
    data = " ".join(map(str, FIELDS))+f"\n{int(reverse)} {len(jobs)}\n"
    data += "".join(payload for payload, _, _ in experiments)
    output = iter(invoke(Path(__file__).with_suffix(".cpp"), binary, data, check, flags))
    tag, ticks = next(output).split()
    assert tag == "clock"
    orders = list(permutations(range(paths)))
    for (case, n), (_, exponent, ops) in zip(jobs, experiments, strict=True):
        tag, size, weight, active = next(output).split()
        assert tag == "start" and (int(size), int(weight)) == (n, case[2])
        assert 0 < int(active) <= n
        samples, sequence = [], []
        for i in range(12):
            row = next(output)
            tag, trial, *values = row.split()
            index = i%2 if paths == 2 else min(i, 11-i)
            order = orders[index][::-1 if reverse else 1]
            assert tag == "block" and int(trial) == i and tuple(map(int, values[:paths])) == order
            measurements = list(map(int, values[paths:]))
            assert len(measurements) == 2*paths and min(measurements) > 0
            samples.append(measurements)
            sequence.append(order)
            if n == TARGET:
                print(row)
        if n == 64:
            tag, *digits = next(output).split()
            assert tag == "endpoint"
            confirm(case, exponent, list(map(int, digits)))
        tag, squares, products, *times = next(output).split()
        assert tag == "checked" and (int(squares), int(products)) == ops
        assert len(times) == 2*(7+paths) and min(map(int, times)) >= 0
        print("Verified words, weight, active at 30, row operations", n, case[2], active, ops)
        if n == TARGET:
            summarize(samples, sequence, list(map(int, times)), int(ticks), arms)
        if carry and n == 64 and not check:
            tag, weight, *timings = next(output).split()
            assert tag == "carry" and int(weight) == case[2]
            old, elapsed, new, wall = map(int, timings)
            assert min(old, elapsed, new, wall) > 0
            print("Carry pairs 32768", weight, "CPU ticks and wall ns", *timings,
                  "savings %", round(100*(1-new/old), 5), round(100*(1-wall/elapsed), 5))
        if triage and case[2]:
            dense_report(output, case[2], int(ticks))
    assert list(output) == ["controls 960 300 108"]
    print("UBSan" if check else "Optimized", "960 fields, 300 zero projections, 108 direct squares")


def main():
    if not __debug__:
        raise RuntimeError("Enable interval and arithmetic checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true", help="Use reduced rings for both builds")
    parser.add_argument("--reverse", action="store_true", help="Test weight two and reverse every order")
    parser.add_argument("--lanes", action="store_true", help="Compare Pair and four signed octets")
    parser.add_argument("--triage", action="store_true", help="Run both dense sizes instead of full prefixes")
    parser.add_argument("--carry", action="store_true", help="Compare scalar and four-column carry on 175 bits")
    args = parser.parse_args()
    if args.carry and (args.triage or args.lanes):
        parser.error("carry uses the signed octets for both paths")
    if args.triage and (args.reverse or args.check_only):
        parser.error("triage already includes both weights and the reduced checks")
    lanes = args.lanes or args.triage
    check_tables()
    cases = list(targets())
    assert [case[2] for case in cases] == [0, 1, 2]
    with TemporaryDirectory() as directory:
        binary = Path(directory)/"connected"
        run(cases, binary, True, False, args.reverse, lanes, carry=args.carry)
        physical = not (args.check_only or args.triage)
        run(cases, binary, False, physical, args.reverse, lanes, args.triage, args.carry)


if __name__ == "__main__":
    main()
