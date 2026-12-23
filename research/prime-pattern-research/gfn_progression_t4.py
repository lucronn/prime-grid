"""Build the ascending shift-four tables and package a supervised T4 screen."""

from pathlib import Path

import gfn_t4


def axes():
    from gfn_shift_four import axis

    return axis(237377, 247389), axis(219468, 228725)


def compile_axis(axis, reverse):
    """Each level reads only earlier levels. Index zero denotes an absent third factor."""
    from math import prod
    from gfn_shift_four import pair_plan

    values, factors = axis
    rows, nodes = pair_plan(factors, reverse)
    seeds = sorted({p for row in factors for p in row} | ({-row[0] for row in factors} if reverse else set()))
    assert max(map(abs, seeds)) <= 2017 and len(values) == 2400
    codes = [0]+[abs(p) | (int(p < 0) << 31) for p in seeds]
    rank = {p: i for i, p in enumerate(seeds, 1)}
    depth = dict.fromkeys(seeds, 0)
    for a, b in nodes:
        depth[a*b] = 1+max(depth[a], depth[b])
    assert max(depth.values()) <= 5
    ends = []
    for level in range(1, 6):
        for a, b in nodes:
            if depth[a*b] == level:
                assert a*b not in rank
                rank[a*b] = len(codes)
                codes.append(rank[a] | (rank[b] << 10))
        ends.append(len(codes))
    assert ends[-1] <= 1024
    output = []
    for terms, value in zip(rows, values, strict=True):
        assert 2 <= len(terms) <= 3
        assert prod(terms) == (-value if reverse else value)
        assert sum(t < 0 for t in terms) == int(reverse)
        output.append(sum(rank[u] << (10*j) for j, u in enumerate(terms)))
    return len(seeds), ends, codes, output, values


def fixtures(y):
    """Make one replacement x for each lower audit window with a prescribed true hit."""
    from flint import fmpz

    for b in range(73, 87):
        start = 1 << (b-25)
        k = next(k for k in range(start, start+8192) if fmpz((k << 24)+1).is_prime())
        q = (k << 24)+1
        for witness in range(2, 256):
            root = pow(witness, k, q)
            if pow(root, 1 << 23, q) == q-1:
                break
        else:
            raise ArithmeticError("failed to build an audit root")
        x = root*pow(16*y, -1, q) % q
        assert pow(16*x*y, 1 << 23, q) == q-1
        yield k, x


def parameters():
    from random import Random

    rng = Random(20261224115)
    return [rng.randrange((1 << 31)-1) for _ in range(16)]


def header():
    def array(items):
        return "{"+",".join(f"{item}u" for item in items)+"}"

    def initializer(plan):
        count, *arrays = plan
        return "{"+str(count)+",\n"+",\n".join(map(array, arrays))+"}"

    left, right = axes()
    plans = [compile_axis(left, False), compile_axis(right, True)]
    points = ["{%dULL,%dULL,%du}" % (k, x % (1 << 64), x >> 64)
              for k, x in fixtures(right[0][0])]
    return ("static const Axis host_axes[] = {\n"+",\n".join(map(initializer, plans))+"};\n"
            "static const U host_parameters[] = "+array(parameters())+";\n"
            "static const Fixture fixtures[] = {\n"+",\n".join(points)+"};\n")


class Trial(gfn_t4.Trial):
    name = "gfn-progression"
    driver = Path(__file__).name
    generated = "gfn_progression_plan.h"
    files = (driver, gfn_t4.DRIVER, "gfn_progression.cuh", "gfn_progression_gate.cuh",
             "gfn_progression.cu", generated)
    identity = {"calibration": name}
    window = 120
    success = "PASS PROGRESSION"
    needs_gmp = False

    @classmethod
    def payload(cls):
        result = {name: (gfn_t4.DIR/name).read_text() for name in cls.files if name != cls.generated}
        result[cls.generated] = header()
        return result

    @staticmethod
    def build(compiler, local_gmp):
        gfn_t4.require(compiler in gfn_t4.COMPILERS and not local_gmp, "unexpected progression build")
        return ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75",
                "-Xptxas=-v", "-o", "check", "gfn_progression.cu"]


if __name__ == "__main__":
    gfn_t4.main(Trial, __doc__)
