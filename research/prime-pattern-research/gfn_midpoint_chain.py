"""Connected signed checks with compact exits and independent or swapped midpoint draws."""

from collections import Counter
from dataclasses import replace
from hashlib import sha256
from io import BytesIO
from math import isqrt
from pathlib import Path
from random import Random
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from flint import ctx
from gmpy2 import mpz

from gfn_five_sources import _replace
from gfn_midpoint_guard import Q, SPAN_RISK, TABLE, ball, midpoint, risk, swap
import gfn_projection_chain as chain


def compile_driver(folder, point):
    shift, odd, _ = chain.CASES[point]
    data = chain.configuration(point).payload()
    chain.stage_compact(data, odd, shift)
    for name, text in data.items():
        if name.endswith((".h", ".cuh")):
            (folder/name).write_text(text)
    fixture = (chain.ROOT/"gfn_projection_chain.cpp").read_text()
    fixture = _replace(fixture, "(flags&1) && i+1<count", "(flags&1) != 0")
    # Run the actual exporter on every step, including intermediate images.
    fixture = _replace(fixture, "        if (i==0 && (flags&8)) {", """        if (!stage<n>(state,false)) {
            std::fputs("signed range failure\\n",stderr);
            std::exit(4);
        }
        if (i==0 && (flags&8)) {""")
    source = folder/"midpoint.cpp"
    source.write_text("#include <cstdlib>\n"+fixture)
    material = sha256()
    for path in sorted(folder.iterdir()):
        if path.suffix in (".cpp", ".h", ".cuh"):
            material.update(path.name.encode()+b"\0"+sha256(path.read_bytes()).digest())
    print(point, "compiled input manifest", material.hexdigest())
    binary = folder/"midpoint"
    run(["clang++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", f"-DPACKED_D={odd}ULL",
         f"-DGFN_BASE_SHIFT={shift}", "-I", folder, source, "-o", binary], check=True, timeout=35)
    return binary


def table(seeds, bits, paired):
    if paired:
        first = seeds[:len(seeds)//2]
        seeds = first+[swap(x) for x in first]
    return [midpoint(x, bits) for x in seeds]


def original_failure(binary, case):
    # A deliberately unguarded draw must still be detected by the signed exporter.
    raw = chain.image(case.digits)
    probe = replace(case, kind="original", slices=((case.slices[0][0],),))
    request = chain.request(probe, 0, [raw, raw], case.draws, True)
    result = run([binary], input=request, stdout=PIPE, stderr=PIPE, timeout=10)
    assert result.returncode == 4 and result.stderr == b"signed range failure\n"


def verify(reply, c, sequence, states, draws, tally):
    n = len(draws)
    modulus = mpz(c)**n+1
    exact = chain.evaluate(chain.decode(states[0], n, c)[0], c, modulus)
    targets = [exact]
    for a in sequence:
        targets.append(a*targets[-1]**2 % modulus)
    reference = []
    distinct_exit = False
    for arm in (0, 1):
        before = chain.decode(states[arm], n, c)[0]
        z = [chain.redraw(x, u, c) for x, u in zip(before, draws, strict=True)]
        assert all(-2 <= h <= 1 for h in z)
        refresh = [x-c*h+p for x, h, p in zip(before, z, chain.shift(z), strict=True)]
        for i, target in enumerate(targets):
            raw = reply.read(44*n)
            digits, words = chain.decode(raw, n, c)
            assert chain.evaluate(digits, c, modulus) == target
            if i == 0:
                assert digits == refresh
                tally["redraws"] += 1
            else:
                tally["compact" if arm else "original"] += 1
            if i in (0, len(sequence)):
                assert reply.read(48*n) == chain.expected(digits, isqrt(c))
                tally["exports"] += 1
            if not arm:
                reference.append(digits)
            else:
                assert chain.check(reference[i], words, c)
                if i and digits != reference[i]:
                    tally["different steps"] += 1
                    tally["different exits"] += int(i == len(sequence))
                    distinct_exit = i == len(sequence)
            if i == len(sequence):
                states[arm] = raw
    return distinct_exit


def panel(binary, c, samples, bits, paired, rng):
    assert risk(bits, paired, Q//(c*c))[1] < ball(SPAN_RISK)
    tally = Counter()
    states = [[chain.image(case.digits)]*2 for case in samples]
    for stage in range(max(len(case.slices) for case in samples)):
        data = bytearray()
        jobs = []
        for case, images in zip(samples, states, strict=True):
            if stage >= len(case.slices):
                continue
            seeds = case.draws if stage == 0 else [rng.randrange(TABLE) for _ in case.draws]
            draws = table(seeds, bits, paired)
            request = chain.request(replace(case, kind="midpoint"), stage, images, draws, True)
            data.extend(request)
            jobs.append((case, images, draws))
        reply = BytesIO(run([binary], input=data, stdout=PIPE, timeout=20, check=True).stdout)
        for case, images, draws in jobs:
            distinct = verify(reply, c, case.slices[stage], images, draws, tally)
            if case.kind == "forced" and stage == 0:
                assert distinct
                tally["forced exits"] += 1
        assert not reply.read()
    print("bits", bits, "paired", paired, "cases", len(samples), dict(tally))
    return tally


def check():
    rng = Random(20261221639)
    extra = Random(20261221640)
    total = Counter()
    for point, bits in (("four", 11), ("one", 9)):
        shift, odd, _ = chain.CASES[point]
        c = (odd << shift)**4
        samples = list(chain.cases(c, shift, rng))
        with TemporaryDirectory() as tmp:
            binary = compile_driver(Path(tmp), point)
            for case in samples:
                if case.kind in ("wrap", "range"):
                    original_failure(binary, case)
                    total["damaged"] += 1
            for paired in (False, True):
                total.update(panel(binary, c, samples, 13, paired, rng))
                selected = [case for case in samples if case.kind != "ties"]
                total.update(panel(binary, c, selected, bits, paired, rng))
            forced = 6 if shift == 4 else 2
            probes = [replace(case, kind="forced" if case.t == forced else "single",
                              slices=((case.slices[0][0],), (3, 1)))
                      for case in samples if case.kind == "ties"]
            for paired in (False, True):
                total.update(panel(binary, c, probes, 13, paired, extra))
    assert total["damaged"] == 10 and total["different exits"] > 0
    assert total["forced exits"] == 16
    assert total["compact"] == total["original"]
    print("Total", dict(total))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all assertions")
    with ctx.workprec(192):
        check()
