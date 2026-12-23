"""Check different valid signed exits and continuing from each saved image."""

from collections import Counter
from dataclasses import replace
from io import BytesIO
from pathlib import Path
from random import Random
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import gfn_projection_chain as chain
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_floor_compact import CARRY, PLAN, generate, weighted
from gfn_grid_t4 import CASES
from gfn_pair_envelope import COFACTORS, FIELDS, Q, R, SCALE, TABLE, center, nearest


def zero_case(c):
    # At the last join a=b=0 and a=b=q both give zero delta. Select the
    # sign of the sum to produce just one +q representative in field 3.
    row = []
    for j, (m, q) in enumerate(zip(COFACTORS, FIELDS, strict=True)):
        w = center(weighted.factors(q, m)[0], q)
        reciprocal = nearest(R*w, q)
        outputs = {x*w-q*((x*reciprocal)//R) for x in (-q, q)}
        assert outputs == {0, q}
        row.append(q if j == 3 else 0)
    for a in (1, 3):
        projection = [a*m*SCALE for m in (*COFACTORS, Q)]
        error = sum(t*nearest(p, c) for t, p in zip(row+[-1], projection, strict=True))
        assert -SCALE < error < 0
        yield chain.Case("zero", [0]*32, [TABLE//2, 0]+[TABLE//2]*30, ((a,), (3, 1)), True)


def fixture(point, folder):
    shift, d, _ = CASES[point]
    data, trial = generate(point)
    original = trial.payload()
    data["gfn_strict_plan.h"] = data[PLAN]
    data["gfn_strict_carry.cuh"] = data[CARRY].replace("oct_carry", "strict_carry").replace(
        PLAN, "gfn_strict_plan.h")
    data[CARRY], data[PLAN] = original[CARRY], original[PLAN]
    for name, content in data.items():
        if name.endswith((".h", ".cuh")):
            (folder/name).write_text(content)

    text = (chain.ROOT/"gfn_projection_chain.cpp").read_text().replace("short_carry", "inner_carry")
    text = '#include <gfn_strict_carry.cuh>\n'+text
    # At short lengths use independent direct field convolutions. Scale the
    # output by R^4/M to cancel the R^-2 stored in each of the two inputs.
    factors = [R**4*pow(m, -1, q) % q for q, m in zip(FIELDS, COFACTORS, strict=True)]
    text = _replace(text, "Image field_square(const Image& state, U n, bool negative) {",
                    weighted.allowances()+f"constexpr I weights[] = {initializer(factors)};\n"+
                    "Image field_square(const Image& state, U n, bool negative, bool weighted) {")
    text = _replace(text, "I word = (I(sum%q)*scale)%q;",
                    "I word = (I(sum%q)*(weighted ? weights[j] : scale))%q;")
    text = _replace(text, "            if (negative && word) word -= q;", """
            if (negative && weighted) {
                const I e = extra[j][k>=n/2];
                if (word==0) {
                    if (j==3 && k==1) word += q;
                } else if (word<=e) word += q;
                else if (word>=q-e) word -= q;
                assert(-e<=word && word<=q+e);
            } else if (negative && word) word -= q;""")
    text = _replace(text, "field_square(state,n,flags&4)", "field_square(state,n,flags&4,flags&1)")
    text = _replace(text, "const Draws& draws, bool compact) {",
                    "const Draws& draws, bool compact, bool weighted) {")
    text = _replace(text, "    return carry<oct_carry::Lift>", """    if (weighted)
        return carry<strict_carry::Lift>(square,draws,strict_carry::lift<true,A>,
                                        strict_carry::quotient<true,A>,strict_carry::emit_at<A>);
    return carry<oct_carry::Lift>""")
    assert text.count("(square,draws,compact)") == 2
    text = text.replace("(square,draws,compact)", "(square,draws,compact,flags&1)")
    binary = folder/"continuation"
    run(["clang++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", f"-DPACKED_D={d}ULL",
         f"-DGFN_BASE_SHIFT={shift}", "-I", folder, "-x", "c++", "-", "-o", binary],
        input=text, cwd=folder, text=True, check=True, timeout=30)
    return binary


def continue_zero(binary, c):
    for case in zero_case(c):
        images = [chain.image(case.digits)]*2
        counts = Counter()
        for stage in (0, 1):
            data = chain.request(case, stage, images, case.draws, False)
            reply = BytesIO(run([binary], input=data, stdout=PIPE, check=True, timeout=10).stdout)
            chain.verify(reply, case, c, stage, images, case.draws, False, counts)
            assert not reply.read()
            if stage == 0:
                old, new = [chain.decode(raw, 32, chain.limit(c))[0] for raw in images]
                assert old == [0]*32 and new == [0, c, -1]+[0]*29
        assert counts["unequal entries"] == 1 and counts["unequal exits"] >= 1
        print("Zero continuation", case.slices[0], dict(counts))


def check(point, rng):
    s, d, _ = CASES[point]
    c = (d << s)**4
    with TemporaryDirectory() as tmp:
        binary = fixture(point, Path(tmp))
        continue_zero(binary, c)
        main = list(chain.cases(c, s, rng))
        short = list(chain.ordinary_exits(main, s))
        # The previous probe's predictions concern different rounding constants.
        for panel in (main, short):
            samples = [replace(case, kind="weighted") if case.kind!="long" else case for case in panel]
            counts = chain.replay(binary, c, samples, rng)
            print(point, "paired cases", len(panel), dict(counts))
            assert counts["steps"] and counts["exports"] and counts["redraws"]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checkpoint checks")
    random = Random(20261221638)
    for point in ("four", "one"):
        check(point, random)
