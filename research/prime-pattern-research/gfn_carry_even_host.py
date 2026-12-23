"""Stage the five-word even correction and test sparse physical trajectories."""

from collections import Counter
from functools import cache
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_carry_even as even
import gfn_skip_bank as bank
import gfn_skip_direct as direct
import gfn_skip_scale_native as native
from gfn_five_sources import _replace
from gfn_skip_front_map import COMPILER
from gfn_skip_scale_split import (
    FIRST, GUARD, N, Q, R, RADICES, S, SECOND, S_PARTS, TABLE, T_PARTS,
    center, dot,
)


REGIONS = (0, 32, 4096-32, 4096, 65536-32, 65536, N//4, N//2-32,
           N//2, N//2+32, N//2+65536, 3*N//4, N-65536, N-4096, N-64, N-32)


def sources(point, *, packed=False):
    """Change only the CRT basis, projections and first exchange on a fresh source set."""
    data = bank.sources("packed", point) if packed else direct.sources(direct.SELECTED, point)
    layout = data[direct.front.LAYOUT]
    for q, part in zip(FIRST, S_PARTS, strict=True):
        old = R**5*pow(N//8*part, -1, q) % q
        new = old*pow(2, -1, q) % q
        key = f"case {q}u: a = "
        layout = _replace(layout, f"{key}{old}u;", f"{key}{new}u;")
    data[direct.front.LAYOUT] = layout
    plans = []
    for a in (1, 3):
        plan = native.plan(point, a)
        for q, t, weights in zip(SECOND, T_PARTS, even.PROJECTIONS, strict=True):
            old = [center(R*R*b*pow(S*t, -1, q), q) for b in S_PARTS]
            plan = _replace(plan, native.row(old), native.row(weights))
        plans.append(plan)
    key = "gfn_dither_plan.h"
    assert data[key] == native.plan(point, 1)+native.plan(point, 3)
    data[key] = "".join(plans)
    carry = data[direct.CARRY]
    changes = [
        ("in the five smaller fields, plus its parity.", "in the five smaller fields. k is even."),
        ("    S p[5];\n    U parity;", "    S p[5];"),
        ("    U bit = 0;\n", ""),
        ("        bit ^= U(u[j]);\n", ""),
        ("    x.current.parity = bit&1;\n", ""),
        ("plan.large_projection,common))>>33", "plan.large_projection,common))>>32"),
        ("    x.parity ^= previous.parity;\n", ""),
        ("U(y>>8)+(U(lift)<<19)", "U(y>>9)+(U(lift)<<18)"),
        ("(I(draw)<<40))>>56", "(I(draw)<<39))>>55"),
        ("    __shared__ U bits[threads];\n", ""),
        ("    bits[lane] = x.current.parity;\n", ""),
        ("    prior.parity = bits[prev];\n", ""),
    ]
    for old, new in changes:
        carry = _replace(carry, old, new)
    assert "bits[" not in carry and "current.parity" not in carry
    assert "bit ^= U(x.words[j]);" in carry and "x.parity^U(incoming)" in carry
    data[direct.CARRY] = carry
    ring = data[direct.front.RING]
    for line in ("    U bits[entries];", "    a.bits[slot] = x.parity;", "    x.parity = a.bits[slot];"):
        ring = _replace(ring, line+"\n", "")
    ring = _replace(ring, "sizeof(CarryStorage) == 13584", "sizeof(CarryStorage) == 11472")
    assert "bits[" not in ring and ring.count("load(a,") == 2
    assert "lift_at<false,A>(input,parity,1,0,x,index)" in ring
    assert "lift_at<false,A,true>(current+local,parity,plane,0,x,index,a.back)" in ring
    data[direct.front.RING] = ring
    return data


def fixture(radix):
    """Sparse mathematical digits on the true negacyclic length, including the seam."""
    rng = Random(20261221260)
    digits = {start+i: rng.randint(-radix, radix) for start in REGIONS for i in (0, 1, 7, 30, 31)}
    assert len(digits) == 80
    coeff = Counter()
    for i, x in digits.items():
        for j, y in digits.items():
            wrap, pos = divmod(i+j, N)
            coeff[pos] += (-1 if wrap else 1)*x*y
    assert max(map(abs, coeff.values())) <= GUARD*Q
    assert all((c & 1) == (0 if i & 1 else (digits.get(i//2, 0) ^ digits.get(i//2+N//2, 0)) & 1)
               for i, c in coeff.items())
    return digits, coeff


def probes(point):
    """Compute each requested (C-X) inverse with a wrapped prefix evaluation."""
    c = RADICES[point]
    digits, coeff = fixture(c)
    indices = [start+i for start in REGIONS for i in range(32)]
    needed = sorted({(i-off) % N for i in indices for off in range(3)})
    columns = {i: [] for i in needed}
    for q, basis in zip(FIRST, even.BASIS, strict=True):
        terms = sorted((i, a*pow(c, i, q) % q) for i, a in coeff.items())
        last = sum(t for _, t in terms)*pow(pow(c, N, q)+1, -1, q) % q
        # The wrap contributes +g[n-1] on the left of C*g[0]+g[n-1]=c[0].
        acc, cursor = -last, 0
        for i in needed:
            while cursor < len(terms) and terms[cursor][0] <= i:
                acc += terms[cursor][1]
                cursor += 1
            word = center(acc*pow(c, -i-1, q)*pow(basis, -1, q), q)
            columns[i].append(word)
        assert columns[N-1][-1]*basis % q == last
    k = {i: dot(words, even.BASIS) for i, words in columns.items()}
    for q, part in zip(SECOND, T_PARTS, strict=True):
        factor = R*pow(S*part, -1, q)
        for i in needed:
            columns[i].append(center(coeff[i]*factor, q))

    @cache
    def digit(i, a):
        previous = k[i-1] if i else -k[N-1]
        d, rem = divmod(coeff[i]-c*k[i]+previous, S)
        assert not rem and (d ^ coeff[i]) & 1 == 0
        draw = 4*((i*7919+7021) % 16384)+2
        h, fraction = divmod(a*d*TABLE+draw*c, TABLE*c)
        # Leave much more than the projection error, including the inverse tail.
        assert min(fraction, TABLE*c-fraction)*10**7 > TABLE*c
        return d, h, draw

    records = []
    for a in (1, 3):
        for i in indices:
            d, h, draw = digit(i, a)
            prev = (i-1) % N
            incoming = digit(prev, a)[1]
            out = a*d-c*h+(incoming if i else -incoming)
            assert abs(out) <= c
            words = [out*pow(R*R, -1, q) % q for q in even.FIELDS]
            info = [a, i, digits.get(i//2, 0) & 1, digits.get(i//2+N//2, 0) & 1,
                    draw, h, incoming, out & 1]
            records.append(" ".join(map(str, info+columns[prev]+columns[i]+words)))
    assert len(records) == 1024
    print(point, "nonzero coefficients, positions, ones in diagonal",
          len(coeff), len(indices), sum(coeff[i] & 1 for i in indices))
    return "\n".join(records)+"\n"


def storage(ring):
    """Compile the generated shared arrays and their actual accessors with Clang."""
    start = ring.index("struct CarryStorage {")
    end = ring.index("// Apply g to the high four bits", start)
    body = ring[start:end]
    assert body.count("__device__ __forceinline__") == 2
    return body.replace("__device__ __forceinline__", "inline")


def replay(point, table, *, packed):
    data = sources(point, packed=packed)
    shift = {"one": 1, "four": 4}[point]
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for key, source in data.items():
            (folder/key).write_text(source)
        (folder/"storage.h").write_text(storage(data[direct.front.RING]))
        binary = folder/"carry"
        run([*COMPILER, f"-DGFN_BASE_SHIFT={shift}", "-I", folder,
             Path(__file__).with_suffix(".cpp"), "-o", binary],
            check=True, timeout=25)
        run([binary], input=table, text=True, check=True, timeout=15)
    print(point, "packed" if packed else "direct", direct.moved.fingerprint(data))


if __name__ == "__main__":
    for name in ("one", "four"):
        sample = probes(name)
        for use_packed in (False, True):
            replay(name, sample, packed=use_packed)
