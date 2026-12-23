"""Reconstruct the B=20 trial from its exponent, device report and release receipt."""

from argparse import ArgumentParser
from math import fsum, isfinite
from pathlib import Path
import re

from gfn_bits import verified_odd
from gfn_coded_rows import grouped, weighted
from gfn_coded_t4 import Trial, extended_schedule
from gfn_joint_rows import MIXED, joint, plan, rhs_cost
from gfn_prepare import D, L, prefix
from gfn_stream import MODULI
from gfn_t4 import inspect_run, supervisor
from mersenne_guarded_replay import RACE


BLOCK = 20
INTERIORS = 4


def check_interval(p, seed, chunks, fault=False):
    x = seed
    samples = []
    for i, word in enumerate(chunks):
        dispatched = word ^ 2 if fault and i >= 3 else word
        x = pow(x, 1 << BLOCK, p)*pow(3, dispatched, p) % p
        samples.append(x)
    mask = 0
    states, corrections = [], []
    for k in range(9):
        # Independently form the product of powers, without the running update.
        acc = 1
        for i, y in enumerate(reversed(samples[:-1])):
            acc = acc*pow(y, 1 << (k*i), p) % p
        c = sum(word << (k*i) for i, word in enumerate(reversed(chunks)))
        assert c.bit_length() < 64
        lhs = x if k < 5 else x*pow(acc, 1 << k, p) % p
        rhs = joint(acc, seed, k, BLOCK+k*INTERIORS, BLOCK, c, p, k < 5)
        mask |= int(lhs != rhs) << k
        states.append(acc)
        corrections.append(c)
    assert mask == (510 if fault else 0)
    for damage in (False, True):
        fresh = states[:5]
        if damage:
            fresh[0] = 3*fresh[0] % p
        left, right = grouped(seed, x, fresh, corrections[:5], BLOCK, INTERIORS, BLOCK, p)
        coded = (mask & 63) | (int(left != right) << 6)
        assert coded == (126 if fault else 64 if damage else 0)
    return x, corrections


def price(corrections, coded, *, direct_pair=False):
    assert not (direct_pair and coded)
    rows = 2 if direct_pair else 6 if coded else 9
    # One copy followed by three stream updates. K0..K4 are independently paid.
    squares = (INTERIORS-1)*(sum(range(rows)) + (10 if coded else 0))
    products = (INTERIORS-1)*(rows + (5 if coded else 0))
    for k, correction in enumerate(corrections[:rows]):
        s, m = rhs_cost(BLOCK, k, BLOCK+k*INTERIORS, correction, k < 5)
        squares += s + (k if k >= 5 else 0)
        products += m + int(k >= 5)
    if coded:
        bits = weighted(corrections[:5]).bit_length()
        assert bits < 64
        shift = BLOCK+4*INTERIORS+2
        squares += 8+max(shift, bits-1)
        products += 15+int(bits > shift)
    comparisons = rows+int(coded)+1
    seconds = (squares*6.885231 + products*11.020750 +
               (INTERIORS+2)*.917122 + comparisons*.803926)/1000
    return squares, products, seconds


def inputs(source, schedule):
    assert schedule == extended_schedule()
    section = source.split("#ifndef GFN_CODED_TRIAL")[1].split("#else")[1].split("#endif")[0]

    def values(text, name):
        body = text.split(name+" = {")[1].split("}")[0]
        return list(map(int, re.findall(r"\d+", body)))

    words = values(section, "expected[]")
    assert words == values(schedule, "coded_words[]")
    assert values(section, "cached_width[direct]") == [
        plan(BLOCK, k, BLOCK+k*INTERIORS)[0] for k in range(5)]
    odd = verified_odd(D, L)
    assert odd.bit_length() == MIXED+1 and odd >> (MIXED-412) == prefix()
    assert words == [int(odd[MIXED-28-20*(i+1):MIXED-28-20*i]) for i in range(20)]
    assert [v ^ 2 for v in words[3:5]] == [words[3]+2, words[4]-2]
    for p in MODULI:
        x = pow(3, prefix() >> 384, p)
        samples = []
        for batch in range(4):
            chunks = words[5*batch:5*batch+5]
            seed = x
            x, corrections = check_interval(p, seed, chunks)
            assert x == pow(3, int(odd >> (MIXED-28-100*(batch+1))), p)
            if batch == 0:
                bad, _ = check_interval(p, seed, chunks, True)
                assert bad != x and bad == x*pow(3, 2*((1 << BLOCK)-1), p) % p
            samples.append(corrections)
        print("Modulus and endpoint", p, x)
    for coded in (False, True):
        counts = [price(c, coded) for c in samples]
        print("Coded, squares, products, predicted check seconds", coded,
              *(sum(group) for group in zip(*counts)))


def timings(report, *, discovery=False):
    lines = iter(report["trial"].splitlines())
    assert next(lines) == "DEVICE Tesla T4 7.5 D 90999989"
    assert next(lines) == "PASS transfer bit order"
    assert next(lines) == "PASS seed 28"
    arms = [[], []]
    residuals = []
    for batch in range(4):
        for order in range(2):
            arm = order ^ (batch & 1)
            key, index, version, *fields = next(lines).split()
            assert (key, int(index), int(version)) == ("INTERVAL", batch, arm)
            times = list(map(float, fields))
            assert len(times) == 5 and all(isfinite(t) and t > 0 for t in times)
            primary, update, finish, disk, total = times
            residual = total-fsum(times[:4])
            assert residual >= -3e-9
            residuals.append(residual/total)
            arms[arm].append((primary, update, finish, update+finish, disk, total))
        if batch == 0 and discovery:
            assert next(lines) == "ISOLATION 1"
            extra = []
            for count, mask in enumerate((3,2,0),1):
                tag, number, seen, seconds = next(lines).split()
                assert (tag,number,seen) == ("FAULT",str(count),str(mask))
                extra.append(float(seconds))
            tag, seconds = next(lines).split()
            assert tag == "RESTORED"
            extra.append(float(seconds))
            assert all(isfinite(t) and t > 0 for t in extra)
        elif batch == 0:
            key, isolated, nine, failure = next(lines).split()
            assert (key, isolated, nine) == ("ISOLATION", "64", "510")
            key, seven, other, replay = next(lines).split()
            assert (key, seven) == ("RECOVERY", "126")
            extra = list(map(float, (failure, other, replay)))
            assert all(isfinite(t) and t > 0 for t in extra)
    success = "PASS DISCOVERY" if discovery else Trial.success
    assert next(lines) == "PASS GMP" and next(lines) == success and next(lines, None) is None
    assert fsum(extra)+fsum(row[-1] for arm in arms for row in arm) <= report["trial_seconds"]
    print("Max residual fraction", max(residuals))
    gates = {"residual": max(residuals) < .01}
    targets = {}
    labels = ("primary", "accumulation", "finish", "checking", "disk", "wall")
    for label, old, new in zip(labels, zip(*arms[0]), zip(*arms[1]), strict=True):
        wins = sum(b < a for a, b in zip(old, new))
        ratio = fsum(new)/fsum(old)
        print(label, "seconds, wins, saved %, speedup", fsum(old), fsum(new),
              wins, round(100*(1-ratio), 6), round(1/ratio, 6))
        if label == "primary":
            gates[label] = abs(1-ratio) <= .05
        elif label != "disk":
            gates[label] = wins >= 3
            if label in ("checking", "wall"):
                gates[label] &= ratio <= (.90 if label == "checking" else .95)
                if discovery:
                    targets[label] = ratio <= (.40 if label == "checking" else .80)
    print("Gates", gates, "passed", all(gates.values()))
    if discovery:
        print("Discovery targets (60% checking, 20% wall)", targets,
              "passed with gates", all(gates.values()) and all(targets.values()))
    return all(gates.values())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("attempt", nargs="?")
    attempt = parser.parse_args().attempt
    if attempt:
        runner = supervisor(Trial)
        folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
        report = inspect_run(folder, runner)
        inputs((folder/"source/gfn_live.cu").read_text(),
               (folder/"source/quartet_schedule.h").read_text())
        timings(report)
    else:
        inputs(Path(__file__).with_name("gfn_live.cu").read_text(), extended_schedule())
