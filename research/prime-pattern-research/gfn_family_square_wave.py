"""Compile the fused 116-cut square screen, then replay the same routines with UBSan."""

from argparse import ArgumentParser
from array import array
from collections import Counter, defaultdict
from itertools import accumulate, chain
from math import lcm, prod
from pathlib import Path
from struct import pack, unpack_from
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gfn_discovery_fingerprint_host import HEADER, PRIMARY, configuration, manifest
from gfn_discovery_grid_preflight import SERIAL
from gfn_family_square_schedule import RADIX, ROWS, VARIABLE, make, selection
from gfn_family_square_schedule_check import N, STEP, moduli
from gfn_fourth_codegen import audit

HEADER_WAVE = Path(__file__).with_suffix(".cuh")
SLOTS = 984
DIGIT = (1 << 29)-1
THREADS = (256, 320, 384)


def fuse(p):
    """Map the last level and each retained terminal directly to tag operands."""
    products = {code>>20: code & 0xfffff for code in p.levels[-1]}
    assert len(products) == len(p.levels[-1]) and len(products) in (424, 448)
    sources = {arg for code in products.values() for arg in (code & 1023, code >> 10)}
    assert sources.isdisjoint(products)
    raw, transformed = map(set, (p.raw, p.transforms))
    assert raw.isdisjoint(transformed) and products.keys() <= (raw | transformed)
    # Copy-only operands can stay in place except where the final products
    # read the same slots. Those need additional slots after the original array.
    moved = sorted(sources & (raw | transformed))
    assert len(moved) == 82 and p.slots+len(moved) <= SLOTS
    slots = {v: v for v in raw | transformed}
    for i, v in enumerate(moved, p.slots):
        slots[v] = i
    final = [s for s in p.transforms if s in products]
    copies = [s for s in p.transforms if s not in products]
    assert (len(final), len(copies)) == (246, 57)
    ranks = {v: i for i, v in enumerate(final+copies)}
    direct = [s for s in p.raw if s in products]
    raw_copies = [s for s in p.raw if s not in products]
    order = final+direct+raw_copies
    order[448:448] = copies
    assert len(order) == len(slots) == 773
    assert set(order[:len(products)]) == products.keys()
    emitted = [products.get(s, s) | slots[s] << 20 for s in order]
    readers = defaultdict(set)
    writers = {}
    for i, code in enumerate(emitted):
        a, b, dst = code & 1023, (code >> 10) & 1023, code >> 20
        readers[a].add(i)
        if i < len(products):
            readers[b].add(i)
        assert dst not in writers and dst < SLOTS
        writers[dst] = i
        if i < 246 or 448 <= i < 505:
            assert ranks[order[i]] == (i if i < 246 else i-448+246)
        else:
            assert order[i] in raw
    assert all(readers[dst] <= {i} for dst, i in writers.items())
    terms = [slots[p.raw[i]] | slots[p.transforms[j]] << 10 | ranks[p.transforms[j]] << 20
             for i, j in p.terms]
    print("Product, copy, transform, total format warps",
          len({i//32 for i in range(len(products))}),
          len({i//32 for i in range(len(products), len(order))}),
          len({i//32 for i, s in enumerate(order) if s in transformed}),
          len({i//32 for i in range(len(order))}))
    return emitted, terms


def metadata(plan, rows, columns, multiplier):
    assert (len(plan.seeds), len(plan.keep), len(plan.levels)) == (247, 2600, 8)
    header = array("I")
    assert header.itemsize == 4
    for base, outputs in plan.seeds:
        a, slot = outputs[0]
        b = outputs[-1][0]
        assert list(outputs) == [(n, slot+n-a) for n in range(a, b+1)]
        header.extend([base & DIGIT, (base>>29) & DIGIT, base>>58, slot | a<<10 | b<<15])
    header.extend(accumulate(map(len, plan.levels[:-1])))
    steps = list(chain.from_iterable(plan.levels[:-1]))
    assert len(steps) <= 476
    header.extend(steps+[0]*(476-len(steps)))
    finish, terms = fuse(plan)
    header.extend(finish)
    header.extend(terms)
    header.extend([len(plan.levels[-1]), multiplier, *plan.keep])
    payload = header.tobytes() + b"".join(r.key.to_bytes(16, "little") for r in rows)
    payload += array("I", (columns[j] for j in plan.keep)).tobytes()
    return payload + b"".join(r.unique.to_bytes(376, "little") for r in rows)


DRIVER = r"""
#include <cstdio>
int main() {
    using namespace square_wave;
    static Plan plan;
    static Hit hits[cap];
    Digits keys[rows+cols];
    W t;
    for (unsigned arm=0; arm<2; ++arm) {
        if (fread(&plan,sizeof(plan),1,stdin)!=1) return 2;
        while (true) {
            if (fread(&t,sizeof(t),1,stdin)!=1) return 3;
            if (!t) break;
            Result output{};
            screen<384>(&t,&plan,&output,hits,keys);
            if (output.errors || output.hits>cap) return 4;
            fwrite(&output,sizeof(output),1,stdout);
            fwrite(keys,sizeof(keys),1,stdout);
            fwrite(hits,sizeof(Hit),output.hits,stdout);
        }
    }
    return getchar()==EOF ? 0 : 5;
}
"""


def sources(folder):
    data = configuration(0).payload()
    assert manifest(data) == PRIMARY
    for name in ("gfn_progression.cuh", "gfn_inverse_gate.cuh"):
        (folder/name).write_text(data[name])
    # Reuse the measured positive inverse, six-product tag and whole-base confirmation.
    header, grid = data[HEADER], data["gfn_discovery_grid.cu"]
    tag = header[header.index("__device__ __forceinline__ Big inverse128"):
                 header.index("template<bool Left>")]
    confirmation = grid[grid.index("__device__ Digits convert"):
                        grid.index("__device__ __forceinline__ Digits pair_product")]
    assert "s<21" in confirmation
    unit = ('#include "gfn_inverse_gate.cuh"\nnamespace square_wave {\n'
            'using namespace progression;\n'+tag+confirmation+'}\n'+HEADER_WAVE.read_text())
    code = unit+"\nnamespace square_wave {\n"
    for n in THREADS:
        code += (f"template __global__ void screen<{n}>(const W*,const Plan*,"
                 "Result*,Hit*,Digits*);\n")
    (folder/"device.cu").write_text(code+"}\n")
    (folder/"replay.cpp").write_text(SERIAL+"\n#define SQUARE_SERIAL\n"+unit+DRIVER)


def expect(rows, columns, kept, multiplier, r):
    scale = prod(VARIABLE)**4*lcm(*(v.m for v in rows))
    left = [RADIX*pow(scale//v.key, N, r) % r for v in rows]
    right = [RADIX*pow(scale*multiplier*columns[j], N, r) % r for j in kept]
    lookup = defaultdict(list)
    for i, value in enumerate(left):
        lookup[value].append(i)
    answers = set()
    for value, j in zip(right, kept, strict=True):
        for i in lookup.get((-value) % r, ()):
            if (rows[i].unique >> j) & 1:
                base = rows[i].key*multiplier*columns[j]
                if pow(base, N, r) == r-1:
                    answers.add(((r-1)//STEP, i, j))
    return left+right, answers


def verify(folder, path):
    rows, columns, kept, _ = selection(path, 116)
    cases = moduli(VARIABLE[0])
    payload = bytearray()
    for multiplier in (1, 5):
        plan = make(path, 116, True, multiplier == 5)
        payload.extend(metadata(plan, rows, columns, multiplier))
        for r in cases:
            payload.extend(pack("<Q", (r-1)//STEP))
        payload.extend(bytes(8))
    binary = folder/"replay"
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "replay.cpp", "-o", binary],
        cwd=folder, check=True, timeout=30)
    stream = run([binary], input=payload, stdout=PIPE, check=True, timeout=30).stdout
    offset = 0
    for multiplier in (1, 5):
        totals = Counter()
        for r in cases:
            keys, answers = expect(rows, columns, kept, multiplier, r)
            hits, checks, errors = unpack_from("<3Q", stream, offset)
            assert not errors and hits == len(answers)
            offset += 24
            for expected in keys:
                a, b, c = unpack_from("<3I", stream, offset)
                assert max(a, b, c) <= DIGIT and a+(b<<29)+(c<<58) == expected
                offset += 12
            actual = {unpack_from("<QII", stream, offset+16*i) for i in range(hits)}
            assert actual == answers
            offset += 16*hits
            totals.update(keys=len(keys), hits=hits, checks=checks)
        print("Multiplier, device replay", multiplier, dict(totals))
        assert totals["keys"] == len(cases)*(ROWS+len(kept)) and totals["hits"] > 0
    assert offset == len(stream)


def main(path):
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        sources(folder)
        records = audit(folder, "device.cu")
        assert len(records) == 3
        assert sorted(r["max_threads"] for r in records.values()) == list(THREADS)
        for r in records.values():
            assert r["shared"] == 31928 and r["min_blocks"] == 2
            assert r["barriers"] == 10
            assert not r["local"] and not any("local." in op for op in r["ops"])
        verify(folder, path)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable layout checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mask", type=Path)
    main(parser.parse_args().mask)
