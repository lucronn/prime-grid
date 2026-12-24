"""Compare adjacent-step transforms on actual scalar and signed exponent bits."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from gmpy2 import mpz, powmod

import gfn_family_four_sign_connected as connected

from gfn_family_four_sign_connected import TARGET
from gfn_family_four_sign_host import FIELDS, invoke
from gfn_family_four_sign_interval import U, programs, verify_bounds
from gfn_family_four_sign_spans import scaled_value
from gfn_family_four_sign_visits import CONTROLS, STEPS, extract, scalar_prefix, targets


SOURCE = Path(__file__).with_suffix(".cpp")
PILOT = 1 << 17


def prefix(case, scalar, n, linear):
    if n == TARGET:
        length = 132 if linear and case[2] == 1 else 102
    else:
        length = 54 if linear else 62
    results = []
    for extra in (193, 321):
        if scalar:
            shift, x = scalar_prefix(scalar, STEPS+extra)
            x >>= STEPS+1-length
        else:
            shift, x = extract(case, TARGET, length+extra, length, 48)
        results.append((shift, x))
    assert results[0] == results[1] and x.bit_length() == length+1
    print("Exponent bits, radix parameter, leading integer", shift+1, scalar, x)
    return bin(x)[3:]


def controls(cases, linear):
    for x, y, k, sign in cases:
        inputs = [(CONTROLS[k], sign)]
        if not linear:
            inputs.extend([(0, 1), (0, -1)])
        for z, orientation in inputs:
            yield (x, y, k, orientation), z, 0, 0, 0


def groups(cases, mode, linear, confirm):
    if confirm:
        yield cases[1], CONTROLS[1], TARGET, mode, 1
    elif not mode:
        yield cases[1], CONTROLS[1], PILOT, 0, 0
        if not linear:
            yield cases[1], 0, PILOT, 0, 1
    else:
        yield cases[0], CONTROLS[0], TARGET, mode, 0
        yield cases[2], CONTROLS[2], TARGET, mode, 1


def summarize(lines, job, ticks, linear):
    case, z, n, mode, reverse = job
    full = n == TARGET
    count, rounds = (2, 12) if full else (3, 6) if linear else (4, 8)
    costs = np.zeros((rounds, count, 2))
    lead = []
    for i in range(rounds):
        tag, position, *items = next(lines).split()
        assert tag == "block" and int(position) == i and len(items) == 3*count
        seq = list(range(count))
        if bool(reverse) != (i >= rounds//2):
            seq.reverse()
        order = [(i+j) % count for j in seq]
        lead.append(order[0])
        for j, arm in enumerate(order):
            measured, cpu, wall = map(int, items[3*j:3*j+3])
            assert measured == (mode if full and arm else arm)
            assert min(cpu, wall) > 0
            costs[i, arm] = cpu/ticks, wall/1e9
        if full:
            print("Pair, lead, direct and chosen CPU/wall", i, order[0], *costs[i].flatten())
    tag, size, active, *times = next(lines).split()
    assert tag == "done" and int(size) == n and int(active) > .99*n and len(times) == 8
    overhead = np.asarray(times, dtype=float).reshape(4, 2)/(ticks, 1e9)
    print("Words, k, scalar, active, setup, extra, warm, all checkpoints CPU/wall",
          n, case[2], int(bool(z)), active, *overhead.flatten())
    totals = costs.sum(axis=0)
    print("CPU/wall totals by arm", *totals.flatten())
    print("Reduction % by arm", *(100*(1-totals[1:]/totals[0])).flatten())
    if full:
        wins = (costs[:, 1] < costs[:, 0]).sum(axis=0)
        orders = np.array([costs[np.array(lead) == a].sum(axis=0) for a in (0, 1)])
        assert lead.count(0) == lead.count(1) == rounds//2
        passed = ((wins >= 9).all() and (orders[:, 1] < orders[:, 0]).all()
                  and totals[1, 0] <= .97*totals[0, 0])
        print("Wins CPU/wall, lead totals, passed", *wins, *orders.flatten(), bool(passed))
    return totals


def run(binary, cases, check, mode, linear, confirm):
    jobs = list(controls(cases, linear))
    if not check:
        jobs.extend(groups(cases, mode, linear, confirm))
    payload = [" ".join(map(str, FIELDS)), str(len(jobs))]
    for case, z, n, method, reverse in jobs:
        bits = prefix(case, z, n, linear) if n else "0"
        payload.append(" ".join(map(str, (*case, z, n, method, reverse, bits))))
    flags = ["--linear"] if linear else []
    lines = iter(invoke(SOURCE, binary, "\n".join(payload)+"\n", check, flags))
    tag, ticks = next(lines).split()
    assert tag == "clock"
    totals = []
    for job in jobs:
        case, z, n, _, _ = job
        if n:
            totals.append(summarize(lines, job, int(ticks), linear))
        else:
            assert next(lines) == f"audit {case[2]} {int(bool(z))} {case[3]} {96 if linear else 32}"
    assert not list(lines)
    print("UBSan" if check else "Optimized", "direct and boundary checks", 96*len(cases))
    if totals:
        pooled = sum(totals)
        print("Pooled CPU/wall", *pooled.flatten())
        if not mode:
            choices = [j for j in range(1, len(pooled)) if (pooled[j] < pooled[0]).all()]
            print("Pilot choice", min(choices, key=lambda j: pooled[j, 0], default=0))


def checked_visit(binary, case, check):
    # Same true target exponent on the small integer control and full ring.
    reverse = int(case[2] == 0)
    z = CONTROLS[case[2]]
    length = 174
    prefixes = [scalar_prefix(z, STEPS+extra) for extra in (193, 321)]
    assert prefixes[0] == prefixes[1]
    exponent = prefixes[0][1] >> (STEPS+1-length)
    bits = bin(exponent)[3:]
    n = 64 if check else TARGET
    program, expected, (ops,) = programs((*case, n, z), 30, 48, 3, bits, styles=("decorated",))
    assert expected == exponent
    print("Checked z, words, exponent bits, prefix, check operations",
          z, n, prefixes[0][0]+1, exponent, ops)
    payload = " ".join(map(str, FIELDS))+f"\n{reverse} 1\n"+program
    lines = iter(invoke(Path(connected.__file__).with_suffix(".cpp"), binary, payload, check, ["--linear"]))
    tag, ticks = next(lines).split()
    assert tag == "clock"
    tag, size, weight, active = next(lines).split()
    assert tag == "start" and int(size) == n and int(weight) == 0 and int(active) >= n*99//100
    samples, sequence = [], []
    for i in range(12):
        line = next(lines)
        tag, trial, first, second, *values = line.split()
        order = int(first), int(second)
        lead = (reverse+i)%2
        assert tag == "block" and int(trial) == i and order == (lead, 1-lead)
        samples.append(list(map(int, values)))
        assert len(values) == 4 and min(samples[-1]) > 0
        sequence.append(order)
        if not check:
            print(line)
    if check:
        tag, *digits = next(lines).split()
        assert tag == "endpoint" and len(digits) == n
        c = mpz(4*z**4)
        value, radical = scaled_value(list(map(int, digits)), (c, 0), 0)
        modulus = c**n+1
        assert radical == 0 and (value-U*powmod(3, exponent, modulus)) % modulus == 0
        print("UBSan and exact 64-word scalar endpoint confirmed")
    tag, squares, products, *times = next(lines).split()
    assert tag == "checked" and (int(squares), int(products)) == ops
    assert len(times) == 18 and min(map(int, times)) >= 0
    assert list(lines) == ["controls 0 0 0"]
    if not check:
        connected.summarize(samples, sequence, list(map(int, times)), int(ticks), ("cached", "carry"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    choices = parser.add_mutually_exclusive_group()
    choices.add_argument("--check-only", action="store_true")
    choices.add_argument("--full", type=int, choices=(1, 2, 3), help="Take a pilot winner to full width")
    parser.add_argument("--linear", action="store_true", help="Compare consecutive scalar columns")
    parser.add_argument("--confirm", action="store_true", help="Run the third scalar at a later offset")
    parser.add_argument("--checked", type=int, choices=(0, 1), help="Full two-row scalar check by input index")
    args = parser.parse_args()
    if args.checked is not None and (args.linear or args.full or args.confirm):
        parser.error("The checked experiment uses its own two scalar paths")
    if args.linear and args.full == 3:
        parser.error("The linear pilot has only modes one and two")
    if args.confirm and not (args.linear and args.full):
        parser.error("Confirmation requires the selected full-width scalar mode")
    verify_bounds()
    cases = list(targets())
    with TemporaryDirectory() as directory:
        executable = Path(directory)/"seam"
        if args.checked is not None:
            checked_visit(executable, cases[args.checked], True)
            if not args.check_only:
                checked_visit(executable, cases[args.checked], False)
        else:
            if not args.full:
                run(executable, cases, True, 0, args.linear, False)
            if not args.check_only:
                run(executable, cases, False, args.full or 0, args.linear, args.confirm)
