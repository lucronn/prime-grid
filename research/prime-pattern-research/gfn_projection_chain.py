"""Verify connected one-word and ordinary signed trajectories against modular integers."""

from collections import Counter
from dataclasses import dataclass
from io import BytesIO
from math import isqrt
from pathlib import Path
from random import Random
from struct import pack, unpack
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gmpy2 import mpz

from gfn_dither_export_oracle import expected
from gfn_grid_t4 import CASES
from gfn_pair_boundary import COFACTORS, PRODUCT, SUBSET, image
from gfn_scale_projection import FIELDS, R, TABLE, shift
from gfn_scale_projection_exit import check, limit, redraw
from gfn_scale_projection_ring import configuration, stage_compact

ROOT = Path(__file__).resolve().parent
DECODE = [m*(R*R*pow(m, -1, q) % q) for m, q in zip(COFACTORS, SUBSET, strict=True)]


@dataclass
class Case:
    kind: str
    digits: list
    draws: list
    slices: tuple
    negative: bool = False
    t: int = 0


def cases(c, s, rng):
    for a in (1, 3):
        for t in range(1, 17):
            inputs = [t*c//256]+[0]*31
            draws = [0, -a*t*t % TABLE]+[0]*30
            slices = ((a, 3, 1), (3,), (1, 1, 3, 1))
            yield Case("ties", inputs, draws, slices, t=t)
            if t == (6 if s == 4 else 2):
                yield Case("ties", inputs, draws, slices, True, t)
    vectors = ([(1, 1, 129, 3080), (3, 0, 8, 3080)] if s==4 else
               [(1, 1, 36, 3080), (3, 0, 1, 3080), (3, 0, 161, 16400)])
    for a, v, j, delta in vectors:
        u = isqrt((v*c)**2+(((1 << 30)+delta)*c*c//(a << 30)))-v*c+j
        if delta == 16400:
            assert u == 303279067536166010192684176898618477821214882210
        kind = "wrap" if delta == 16400 else "range"
        for negative in (False, True):
            yield Case(kind, [u,v]+[0]*30, [0]*32, ((a, 3, 1), (1, 3)), negative)
    for initial in ([c//2]*256, [-1]+[0]*255, [rng.randrange(c) for _ in range(256)]):
        draws = [rng.randrange(TABLE) for _ in initial]
        draws[0], draws[-1] = 0, TABLE-1
        yield Case("long", initial, draws, ((1, 3, 3, 1)*8+(3,), (1,)*32))


def ordinary_exits(samples, shift_bits):
    forced = 6 if shift_bits == 4 else 2
    for case in samples:
        if case.kind not in ("range", "wrap") and case.t != forced:
            continue
        first = case.slices[0][0]
        for second in (1, 3):
            distinct = (case.kind == "ties" and shift_bits == 1) or (
                case.kind == "range" and first == 1 and second == (1 if shift_bits == 4 else 3))
            kind = "distinct" if distinct else "unrestricted"
            yield Case(kind, case.digits, case.draws, ((first, second),), case.negative)


def compile_fixture(folder, point):
    s, d, _ = CASES[point]
    data = configuration(point).payload()
    stage_compact(data, d, s)
    for name, source in data.items():
        if name.endswith((".h", ".cuh")):
            (folder/name).write_text(source)
    binary = folder/"chain"
    run(["clang++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", f"-DPACKED_D={d}ULL",
         f"-DGFN_BASE_SHIFT={s}", "-I", folder, ROOT/"gfn_projection_chain.cpp",
         "-o", binary], check=True, timeout=35)
    return binary


def evaluate(digits, c, modulus):
    total = mpz(0)
    for x in reversed(digits):
        total = total*c+x
    return total % modulus


def decode(raw, n, bound):
    fields = [unpack(f"<{n}i", raw[4*n*j:4*n*(j+1)]) for j in range(11)]
    rows = list(zip(*fields, strict=True))
    digits = []
    for row in rows:
        digit = sum(x*m for x, m in zip(row[5:], DECODE, strict=True)) % PRODUCT
        if digit > PRODUCT//2:
            digit -= PRODUCT
        assert abs(digit) <= bound
        assert all(-q < w < q and (w*R**2-digit) % q == 0
                   for w, q in zip(row, FIELDS, strict=True))
        digits.append(digit)
    return digits, rows


def request(case, stage, raws, draws, refresh):
    n = len(draws)
    sequence = bytes(case.slices[stage])
    probe = stage == 0 and case.kind in ("range", "wrap")
    flags = 2*refresh+4*case.negative+8*probe
    payload = bytearray()
    for arm, raw in enumerate(raws):
        payload.extend(bytes((n.bit_length()-1, len(sequence), flags+arm)))
        payload.extend(raw)
        payload.extend(pack(f"<{n}H", *draws))
        payload.extend(sequence)
    return payload


def verify(reply, case, c, stage, raws, draws, refresh, tally):
    n = len(draws)
    seq = case.slices[stage]
    probe = stage == 0 and case.kind in ("range", "wrap")
    modulus = mpz(c)**n+1
    values = [evaluate(decode(raws[0], n, limit(c))[0], c, modulus)]
    for a in seq:
        values.append(a*values[-1]**2 % modulus)
    reference = []
    for arm in (0, 1):
        before = decode(raws[arm], n, limit(c))[0]
        if refresh:
            outgoing = [redraw(x, u, c) for x, u in zip(before, draws, strict=True)]
            assert all(-2 <= h <= 1 for h in outgoing)
            before = [x-c*h+prev for x, h, prev in zip(before, outgoing, shift(outgoing), strict=True)]
            tally["redraws"] += 1
            if stage == 0 and case.kind != "long":
                assert before == case.digits
        for i, target in enumerate(values):
            raw = reply.read(44*n)
            bound = limit(c) if i in (0, len(seq)) or not arm else c+4*c//TABLE+2
            digits, words = decode(raw, n, bound)
            assert evaluate(digits, c, modulus) == target
            if i==0:
                assert digits == before
            else:
                tally["steps"] += 1
                tally["compact"] += arm and i<len(seq)
            if not arm:
                reference.append(digits)
            else:
                assert check(reference[i], words, c)
                if digits != reference[i]:
                    tally["unequal entries" if i == 0 else "unequal steps"] += 1
                    tally["unequal exits"] += i == len(seq)
                    tally["unequal long steps"] += case.kind == "long" and i > 0
                if case.kind == "distinct" and i == len(seq):
                    assert digits != reference[i]
                    tally["predicted"] += 1
                if i == 1 and stage == 0 and case.kind == "ties":
                    forced = 6 if c == (CASES["four"][1]<<4)**4 else 2
                    if case.t == forced:
                        assert [x-y for x, y in zip(digits, reference[i], strict=True)] == [0,-c,1]+[0]*(n-3)
                        tally["forced"] += 1
            if i in (0, len(seq)):
                assert reply.read(48*n) == expected(digits, isqrt(c))
                tally["exports"] += 1
            if i == 1 and probe:
                valid, code = reply.read(2)
                assert valid == 1-arm
                assert valid == (max(map(abs, digits)) <= limit(c))
                h = redraw(digits[1], TABLE-1, c)
                assert code == (h+2) % 4
                if arm:
                    tally["rejected internal"] += 1
                    assert (h == 2) == (case.kind == "wrap")
                    tally["wrapped"] += h == 2
            if i == len(seq):
                raws[arm] = raw
    assert len(reference) == len(seq)+1


def replay(binary, c, samples, rng):
    states = [[image(case.digits)]*2 for case in samples]
    tally = Counter()
    for stage in range(max(len(case.slices) for case in samples)):
        data = bytearray()
        active = []
        for case, raws in zip(samples, states, strict=True):
            if stage >= len(case.slices):
                continue
            if stage == 1:
                case.draws = [rng.randrange(TABLE) for _ in case.draws]
            refresh = stage < 2
            data.extend(request(case, stage, raws, case.draws, refresh))
            active.append((case, raws))
        reply = BytesIO(run([binary], input=data, stdout=PIPE, check=True, timeout=15).stdout)
        for case, raws in active:
            verify(reply, case, c, stage, raws, case.draws, stage < 2, tally)
        assert not reply.read()
    return tally


def panel(folder, point, rng):
    binary = compile_fixture(folder, point)
    s, d, _ = CASES[point]
    c = (d << s)**4
    samples = list(cases(c, s, rng))
    followup = list(ordinary_exits(samples, s))
    tally = replay(binary, c, samples, rng)
    assert tally["forced"] == 4
    print("Point and paired inputs", point, len(samples), dict(tally))
    extra = replay(binary, c, followup, rng)
    assert extra["predicted"] == (2 if s == 4 else 10)
    print("Two-step follow-up", point, len(followup), dict(extra))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all assertions")
    rng = Random(20261221638)
    with TemporaryDirectory() as tmp:
        for point in ("four", "one"):
            panel(Path(tmp), point, rng)
