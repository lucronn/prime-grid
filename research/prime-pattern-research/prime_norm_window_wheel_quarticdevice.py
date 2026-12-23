"""Frozen quartic fields, independent CPU reference and matched T4 log checks."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from statistics import mean, median
from subprocess import Popen, run
from tempfile import TemporaryDirectory
import math
import sys

A = 83_048_220
STRESS_A = 83_050_879
R = 1 << 18
N = 6*R
STEPS = (1, 2, 4)
OUTER_STEPS = (1, 2, 8)
CONFIRM_STEPS = (1, 2, 16)
# Joint-order catalog, v=1, t=-1. Negative pair followed by positive.
FIELDS = (
    (18446744069335941119, (14660075463628941689, 5678384668687771040),
     (17121160066440991505, 12594557686500118618, 4922667927605788449, 2255102458124983667)),
    (18446743888170319871, (202528406433307693, 17112212828421918885),
     (17509116198383097595, 16926552339968868945, 13255613044594396967, 7648950081564596107)),
    (18446744003681452031, (9556417453957086684, 152924090143685780),
     (17497334009641245976, 15758486140275416577, 15370283937449301213, 6714127923678392328)),
    (18446743729285890047, (14753625192901709639, 588113726737984805),
     (16157995265360386985, 15709502904285729159, 14399769517399419839, 9072963500812134159)),
)


# v=-7, t=1. A disjoint pair of fields for each packing sign.
OUTER_FIELDS = (
    (18446743993036308479, (9258923801577053210, 9406335530777694197),
     (3381337350509420485, 7343530782014790666, 9952368123999457582, 16216251729548948224)),
    (18446743972057448447, (6551066260401344310, 5609463132304473927),
     (6791220770967971434, 7965726070568689348, 9835558749409219930, 12300982353169016181)),
    (18446743900457533439, (4600402796575394422, 2485654908959049724),
     (2363231918490579817, 4675992731541186225, 12694211393072729981, 17160051757810570854)),
    (18446743896522227711, (17536497350617710257, 6652455865275658062),
     (1534100989035970055, 9323421356481806498, 12610347291631549193, 13425618155895129675)),
)


# v=239, t=-1. Negate the four sorted catalog roots in each field.
STRESS_FIELDS = (
    (18446743909573853183, (8655400284806108786, 6039654512737524956),
     (17589097797600952448, 16148026812386044684, 15292856716701684216, 6310250402032878202)),
    (18446743816910143487, (14298043947180960137, 7148339888217708497),
     (16464092685339384295, 9477481912002960110, 5920966178240579925, 5030946858237362645)),
    (18446743960364777471, (12320026186858867439, 264808038971359231),
     (15964459396094866911, 10296476595334568777, 6384307022931790920, 4248244906368328335)),
    (18446743888991354879, (3338753610655910703, 3566985830228355405),
     (7669337885082922779, 6790456816871817474, 2135542362571210558, 1851406824465404069)),
)


def check(test, message):
    if not test:
        raise ValueError(message)


def phase_power(rho, k, p):
    a, b = 1, 0
    x, y = rho
    while k:
        if k & 1:
            a, b = (a*x-b*y) % p, (b*x+a*y) % p
        x, y = (x*x-y*y) % p, 2*x*y % p
        k >>= 1
    return a, b


def field(index, p, rho, roots, t=-1, v=1, exponent=A, *, limb=False):
    sign = -1 if index < 2 else 1
    order = (3 << 32) if limb else (27 << 20)
    check(not limb or index in (2, 3), "aligned fields require positive twist")
    check(0 < p < 2**64 and (p+1) % order == 0, "incorrect field order")
    check(all(pow(b, (p-1)//2, p) in (1, p-1) for b in
              (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)), "composite field")
    check(phase_power(rho, R, p) == (0, 1) and phase_power(rho, p+1, p) == (1, 0),
          "wrong binary phase")
    check(len(set(roots)) == 4, "repeated root")
    bases = []
    inverse = []
    for x in roots:
        check((x**4+t*x**3+v*x*x+1) % p == 0, "quartic root")
        y = sign*x*pow(2, -exponent, p) % p
        base = pow(y, pow(N, -1, (p-1)//2), p)
        check(pow(base, N, p) == y, "twist sign")
        bases.append(base)
        # Lagrange polynomial equal to one at x and zero at each other root.
        coefficients = [1]
        for z in roots:
            if z != x:
                factor = pow(x-z, -1, p)
                coefficients = [factor*(b-z*a) % p for a, b in
                                zip(coefficients+[0], [0]+coefficients, strict=True)]
        inverse.append(coefficients)
    for i, row in enumerate(inverse):
        for j, z in enumerate(roots):
            check(sum(c*pow(z, k, p) for k, c in enumerate(row)) % p == int(i == j),
                  "interpolation")

    def words(numbers):
        return "{"+", ".join(f"{v}ULL" for v in numbers)+"}"

    matrix = ",\n    ".join(words(row) for row in zip(*inverse, strict=True))
    return f"""constexpr U modulus{index} = {p}ULL;
constexpr Parameters params{index} = {{
    {words(rho)}, {words(roots)}, {words(bases)},
    {{{matrix}}}
}};
"""


def params(outer=False, confirm=False, stress=False):
    if stress:
        return "\n".join(field(i, *row, t=-1, v=239, exponent=STRESS_A)
                         for i, row in enumerate(STRESS_FIELDS))
    if outer and not confirm:
        return "\n".join(field(i, *row, t=1, v=-7) for i, row in enumerate(OUTER_FIELDS))
    return "\n".join(field(i, *row) for i, row in enumerate(FIELDS))


def flags(outer, confirm, stress=False):
    if stress:
        return ["-DQUARTIC_OUTER", "-DQUARTIC_STRESS"]
    if confirm:
        return ["-DQUARTIC_OUTER", "-DQUARTIC_CONFIRM"]
    return ["-DQUARTIC_OUTER"] if outer else []


def checkpoints(outer, confirm, stress=False):
    if confirm:
        return CONFIRM_STEPS
    return OUTER_STEPS if outer or stress else STEPS


def reference(outer=False, confirm=False, stress=False):
    check(sys.byteorder == "little", "reference requires little-endian integers")
    with TemporaryDirectory(prefix="quartic-oracle-") as tmp:
        gmp = Path("/opt/homebrew/opt/gmp")
        program = Path(tmp)/"oracle"
        run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3", *flags(outer, confirm, stress),
             "-I", gmp/"include", Path(__file__).with_name("prime_norm_window_wheel_quarticdeviceref.cpp"),
             "-L", gmp/"lib", "-lgmp", "-o", program], check=True)
        result = {}
        with Popen([program], stdout=-1) as child:
            for step in checkpoints(outer, confirm, stress):
                size = 4*N*8+4
                buf = child.stdout.read(size)
                check(len(buf) == size, f"short reference at {step}")
                result[step] = sha256(buf).hexdigest()
            check(not child.stdout.read(1) and child.wait() == 0, "reference failed")
    return result


HASHES = {
    1: "71d58e8dbef0e4b1792d634c416e203924d19560e4823002a378cf3d69f80173",
    2: "04ff428310facb478af461618257b01ac57ce8c03684abbe574f90bece5552e7",
    4: "5e59f0a46eee076534ccb07b26608f8f5708ec979a35d57caa1fc6e78524c308",
}
ARMS = ("negative", "positive", "fused")
OUTER_ARMS = ("negative", "positive", "outer", "trace", "joint")
STRESS_ARMS = ("negative", "positive", "layout", "trace", "joint")
STRESS_HASHES = {
    1: "31ab2cc7641aefb0facfd6daa01d3f9ae760b9adde9b7f406c08b6f9b8f40bde",
    2: "d98c99da545cbc6f3f82e310037434ae9f30e7399f525e5e73950d81f3cc2836",
    8: "8cebb2492e6cfebf98c84405221e8c0c8be758aca788548855995c0a62c43028",
}
OUTER_HASHES = {
    1: "492ab360429f46e03963f43b46c2b692dd7fd20036d264aadc83ba0dc671c5c6",
    2: "b8623d4c5cf423ea8851620f83699b41deda12b24b1ab1d5404b0f98334ebb31",
    8: "2c19557becd81adcc3c63e73755ae4ad5de733d2992930c0404a29d667646341",
}
CONFIRM_HASHES = {
    1: "8b56c11629c49dd9aad8bc71006757af8de9b87a10550b9c7938051650dca6d0",
    2: "360b3e7d04d712e56dde345388e741d1d3fe0bde4ff333701dd1bfdd088bcc4c",
    16: "69b947816ecf6c70091fe0291cc8023d3416db34c722da709a61c291d7178ecc",
}


def digests(outer, confirm, stress=False):
    if stress:
        return STRESS_HASHES
    if confirm:
        return CONFIRM_HASHES
    return OUTER_HASHES if outer else HASHES


def arm_names(outer, confirm, stress):
    if stress:
        return STRESS_ARMS
    return OUTER_ARMS if outer or confirm else ARMS


def expected(outer=False, confirm=False, stress=False):
    hashes = digests(outer, confirm, stress)
    arms = arm_names(outer, confirm, stress)
    return {f"{arm}{step}": digest for step, digest in hashes.items() for arm in arms}


def host_check(outer=False, confirm=False, stress=False):
    with TemporaryDirectory(prefix="quartic-device-") as tmp:
        dest = Path(tmp)
        (dest/"prime_norm_window_wheel_quarticdeviceparams.hpp").write_text(params(outer, confirm, stress))
        exe = dest/"host"
        run(["clang++", "-x", "c++", "-DQUARTIC_HOST_TEST", *flags(outer, confirm, stress), "-std=c++17", "-O3",
             "-Wall", "-Wextra", "-I", dest, Path(__file__).with_suffix(".cu"), "-o", exe],
            check=True)
        with Popen([exe], stdout=-1) as child:
            arms = ("negative", "positive", "trace") if outer or confirm else ARMS[:2]
            if stress:
                arms = ("negative", "positive", "trace", "layout")
            hashes = digests(outer, confirm, stress)
            for name in arms:
                data = child.stdout.read(4*N*8+4)
                check(sha256(data).hexdigest() == hashes[1], f"host {name} mismatch")
                print("Host arithmetic matched GMP", name, flush=True)
            check(not child.stdout.read(1) and child.wait() == 0, "host replay failed")


def validate(log, outer=False, confirm=False, stress=False):
    from itertools import permutations

    outer = outer or confirm or stress
    steps = checkpoints(outer, confirm, stress)[-1]
    exponent = STRESS_A if stress else A
    lines = iter(log.splitlines())
    check(next(lines) == f"DEVICE Tesla T4 7 5 {exponent} {4*N}", "unexpected device or dimensions")
    arms = arm_names(outer, confirm, stress)
    resources = ("negative", "positive", "outer_forward", "outer_inverse",
                 "project", "interpolate", "trace_project", "trace_interpolate",
                 "trace_center") if outer else ARMS
    if stress:
        resources += ("layout_project", "layout_interpolate")
    for label in ("row", *resources, "lift"):
        fields = next(lines).split()
        check(fields[:2] == ["RESOURCE", label], "kernel order")
        regs, local, shared, threads = map(int, fields[2:])
        required = {"row": 64, "lift": 256, "fused": 64, "project": 256, "interpolate": 256,
                    "trace_project": 192, "trace_interpolate": 192,
                    "layout_project": 192, "layout_interpolate": 192}.get(label, 128)
        check(regs > 0 and min(local,shared) >= 0 and threads >= required, "resource limit")
    for label in ("SETUP", "CHECKS"):
        name, seconds = next(lines).split()
        check(label == name and 0 < float(seconds) < 100, label)
    if outer:
        first = [[(i+j) % 5 for j in (0, 1, 4, 2, 3)] for i in range(5)]
        order = first + [row[::-1] for row in first]
    else:
        first = list(permutations(range(3)))
        order = first + first[::-1]
    rows = []
    clocks = [[] for _ in arms]
    memory = set()
    for i, permutation in enumerate(order):
        row = {}
        for arm in permutation:
            fields = next(lines).split()
            check(fields[:4] == ["TIME", str(i), str(arm), str(steps)], "paired visit order")
            ms = float(fields[4])
            before, after, mem = map(int, fields[5:])
            check(math.isfinite(ms) and ms > 0 and min(before, after, mem) > 0, "bad clock")
            clocks[arm].extend((before, after))
            memory.add(mem)
            row[arm] = ms/steps
        rows.append(row)
    if outer:
        for arm, label in enumerate(arms):
            fields = next(lines).split()
            check(fields[:2] == ["STAGES", str(arm)] and len(fields) == 9, "stage order")
            times = list(map(float, fields[2:]))
            check(all(math.isfinite(ms) and ms > 0 for ms in times), "bad stage time")
            print(label, "recode, project, forward, middle, inverse, interpolate, carry ms",
                  *times)
    check(list(lines) == ["DONE"], "incomplete timing log")
    print("Memory MHz", sorted(memory))
    for i, name in enumerate(arms):
        values = [row[i] for row in rows]
        print(name, "mean ms per square", round(mean(values), 6), "mean SM MHz",
              round(mean(clocks[i]), 2), "range", min(clocks[i]), max(clocks[i]))
    pairs = ((1, 4), (1, 2), (1, 3), (0, 1), (2, 4), (3, 4)) if outer else ((0, 1), (0, 2), (1, 2))
    if stress:
        pairs += ((2, 3),)
    for left, right in pairs:
        def ratio(part):
            return 1-sum(row[right] for row in part)/sum(row[left] for row in part)

        leads = [[row for row in rows if (list(row).index(left) < list(row).index(right)) == first]
                 for first in (False, True)]
        paired = [1-row[right]/row[left] for row in rows]
        half = len(rows)//2
        margins = [ratio(rows), median(paired), ratio(rows[:half]), ratio(rows[half:]), *map(ratio, leads)]
        print(arms[left], arms[right], "wins", sum(x > 0 for x in paired),
              "pooled, median, halves, leads", *(f"{x:.4%}" for x in margins),
              "consistent", min(margins)>0 or max(margins)<0)
    return rows


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--reference", action="store_true")
    parser.add_argument("--host", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--outer", action="store_true")
    mode.add_argument("--confirm", action="store_true")
    mode.add_argument("--stress", action="store_true")
    args = parser.parse_args()
    trial = (args.outer, args.confirm, args.stress)
    print("Parameter bytes", len(params(*trial)))
    if args.reference:
        check(reference(*trial) == digests(*trial), "reference hashes changed")
        print("GMP reference passed at steps", checkpoints(*trial))
    if args.host:
        host_check(*trial)
