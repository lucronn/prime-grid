"""Replay grouped inverse ladders on the public fourth-power candidate grid."""

from array import array
from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
from struct import iter_unpack, pack, unpack_from
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import process_time

from flint import fmpz_mat

import gfn_family_four_wave as wave
from gfn_discovery_fingerprint_host import windows
from gfn_family_four_even import axes
from gfn_five_sources import _replace
from gfn_strided_mask import PRIMES

SOURCE = Path(__file__).with_suffix(".cuh")
TIMER = SOURCE.with_name("gfn_family_four_roots_time.cpp")
R = 1 << 87
MASK = (1 << 32)-1
STARTS = "41212fb915924d03678ad70c051e9b26f4bca8e81f9f04ef873f32027267e565"
POWERS = "e0b00f241ecab43838b253688914d2bd266c5f3d8bfc40159e4542d8735030a7"


def check_lattices():
    """A unit multiplier on each seed cannot give a common nontrivial scale."""
    for axis, count in zip(axes(), (152, 222), strict=True):
        primes = sorted({p for row in axis.values() for p in row})
        rows = [[1]+[axis[x].count(p) for p in primes] for x in sorted(axis)[:count]]
        normal = fmpz_mat(rows).hnf()
        size = len(primes)+1
        assert all(normal[i, j] == int(i == j) for i in range(count) for j in range(size))
        print("Full integer lattice, rows and columns", count, size)


def groups():
    return [list(range(j, 73, 12)) for j in range(1, 13)] + [[73, 74, 75, 76]]


def moves():
    """Recover A^-1,...,F^-1 in three layers from Z=(ABCDEF)^-1."""
    levels = [[], [], []]

    def multiply(level, a, b, dest=None):
        if dest is None:
            dest = (160, 210)[level]+len(levels[level])
        levels[level].append(a | b << 10 | dest << 20)
        return dest

    for z, group in enumerate(groups(), 83):
        a, b, c, d = group[:4]
        cd = multiply(0, c, d)
        if len(group) == 4:
            ab = multiply(0, a, b)
            zab = multiply(1, z, ab)
            zcd = multiply(1, z, cd)
            pairs = [(zcd, b), (zcd, a), (zab, d), (zab, c)]
        else:
            e, f = group[4:]
            ef = multiply(0, e, f)
            za = multiply(0, z, a)
            zb = multiply(0, z, b)
            zab = multiply(1, za, b)
            cdef = multiply(1, cd, ef)
            pairs = [(zb, cdef), (za, cdef), (zab, multiply(1, d, ef)),
                     (zab, multiply(1, c, ef)), (zab, multiply(1, cd, f)),
                     (zab, multiply(1, cd, e))]
        for i, (left, right) in zip(group, pairs, strict=True):
            multiply(2, left, right, 82+i)
    assert list(map(len, levels)) == [50, 74, 76]
    return [op for level in levels for op in level]


def check_moves(ops, seeds):
    assert len(ops) == 200
    cache = dict(enumerate(map(Fraction, seeds)))
    cache[82] = Fraction(1, 2)
    for i, group in enumerate(groups(), 83):
        cache[i] = Fraction(1, prod(seeds[j] for j in group))
    for start, stop in ((0, 50), (50, 124), (124, 200)):
        writes = {}
        reads = set()
        for op in ops[start:stop]:
            a, b, dest = op & 1023, op >> 10 & 1023, op >> 20
            assert a in cache and b in cache and dest not in writes
            assert dest < wave.graph.SLOTS and dest != 159
            reads.update((a, b))
            writes[dest] = cache[a]*cache[b]
        assert reads.isdisjoint(writes)
        cache.update(writes)
    assert [cache[i] for i in range(82)] == list(seeds)
    assert all(cache[82+i]*p == 1 for i, p in enumerate(seeds[:77]))


def count_work():
    """Warp counts assume lanes with different starts share the square loop."""
    for label, lengths, conversions, extra in (
            ("original", [20]*82+[23]*77, 159, 0),
            ("grouped", [20]*82+[17]+[23]*13, 82, len(moves()))):
        squares = sum(lengths)
        rounds = sum(max(lengths[j:j+32]) for j in range(0, len(lengths), 32))
        products = conversions+sum(wave.graph.COUNTS)+extra
        unit = 21*products+18*squares+9*sum(wave.graph.TRANSFORMS)+12*wave.graph.SIDE
        double = unit+18*products+15*squares
        print(label, "ladders, squares, warp rounds, core units", len(lengths),
              squares, rounds, unit, double)


def build(plan):
    assert sha256(plan).hexdigest() == wave.graph.DIGEST
    seeds = unpack_from("<82I", plan)
    assert seeds[0] == 2 and set(seeds[1:]) <= set(PRIMES)
    terms = [bytes(16)]*78
    products = []
    digits = array("H")
    for i, group in enumerate(groups()):
        product = prod(seeds[j] for j in group)
        products.append(product)
        for row, j in enumerate(group):
            p = seeds[j]
            d = product//p
            terms[row*13+i] = pack("<IIQ", p | len(digits) << 16, MASK//p, d)
            for residue in range(p):
                value = ((residue << 24)+1)*d % p
                digit = -R*pow(value, -1, p) % p if value else 0
                assert (digit == 0) == (value == 0)
                assert not value or (digit*value+R) % p == 0
                digits.append(digit)
    assert len(digits) == 13882 and digits.itemsize == 2
    assert max(products)*6 < 1 << 64
    minimum = min(products)
    upper = Fraction(1, 4)+Fraction(2, minimum)+Fraction(1 << 55, minimum**2)
    assert upper < Fraction(251, 1000)
    print("Group range, first square bound", minimum, max(products), float(upper))
    roots = b"".join(pack("<Q", p)+pow(p, -1, R).to_bytes(12, "little") for p in products)
    ops = moves()
    check_moves(ops, seeds)
    for index, bad in ((0, ops[0] ^ 1), (1, ops[0]), (2, 160 | (ops[2] & ~1023))):
        try:
            check_moves(ops[:index]+[bad]+ops[index+1:], seeds)
        except AssertionError:
            continue
        raise AssertionError("unnoticed operation change")
    payload = plan+b"".join(terms)+roots+pack("<200I", *ops)+digits.tobytes()
    digest = sha256(payload).hexdigest()
    assert digest == "f4c9422b55bb31e4fc55f0c548731b6e15e43a4a950020c1e17cdc059fafabd7"
    print("Grouped plan bytes, digest", len(payload), digest)
    return payload, seeds, products


def grouped(source, size):
    """Replace only setup and recovery. Leave the published kernel intact on disk."""
    source = _replace(source, "struct Plan {", '#include "'+SOURCE.name+'"\nstruct Plan {')
    source = _replace(source, "y[side];", "y[side];\n    RootPlan<13882> roots;")
    source = _replace(source, "sizeof(Plan)==52636", f"sizeof(Plan)=={size}")
    start = source.index("    for (U i=lane; i<seeds+left;")
    stop = source.index("    if (!lane) {", start)
    return source[:start]+r"""
    for (U i=lane; i<96; i+=stride) {
        Digits z;
        U first;
        if (i<seeds) {
            const Big v = fourth(plan.prime[i]);
            z = p.multiply(Digits(v*v),p.scale);
            first = 3;
        } else if (i==seeds) {
            z = Digits(1u<<23); // R / 2^64
            first = 6;
        } else {
            z = plan.roots.start(p,t,i-83);
            first = 0;
        }
        #pragma unroll 1
        for (U step=first; step<23; ++step) {
            z = inverse_gate::square(z,p.modulus,0);
            if (i<2 && step==21-i) table.factor[i] = canonical(p,z);
        }
        table.cache[i] = canonical(p,z);
    }
    __syncthreads();
    plan.roots.recover(p,table.cache,lane,stride);
"""+source[stop:]


def device_check(folder, *, shared=32388):
    code = wave.gate.DEVICE+'#include "gfn_family_four_wave.cuh"\nnamespace four_wave {\n'
    for n in wave.THREADS:
        code += (f"template __global__ void screen<{n}>(const W*,const Plan*,U,"
                 "Output*,Hit*,U,W,Digits*);\n")
    (folder/"grouped.cu").write_text(code+"}\n")
    builds = wave.audit(folder, "grouped.cu")
    widths = []
    for name, build in builds.items():
        assert build["local"] == 0 and build["min_blocks"] == 2
        assert not any("local." in op for op in build["ops"])
        if "four_wave" in name:
            assert build["shared"] == shared and build["barriers"] == 13
            widths.append(build["max_threads"])
    assert sorted(widths) == list(wave.THREADS)


def compile_host(folder, name, source, sanitize=True):
    path = folder/(name+".cpp")
    path.write_text(wave.gate.serial_prefix()+source)
    args = ["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror"]
    if sanitize:
        args += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
    run([*args, path.name, "-o", name], cwd=folder, check=True, timeout=40)
    return folder/name


CONTROL = r"""
#define FOUR_WAVE_SERIAL
#include "gfn_family_four_wave.cuh"
#include <cstdio>
using namespace four_wave;

int main() {
    Plan plan;
    if (std::fread(&plan,sizeof(plan),1,stdin)!=1) return 2;
    W t;
    while (std::fread(&t,sizeof(t),1,stdin)==1) {
        const Position p(4*t);
        Digits cache[slots]{};
        for (U i=0; i<seeds; ++i) cache[i] = p.power(plan.prime[i]);
        for (U i=82; i<96; ++i) {
            Digits z = i==82 ? Digits(1u<<23) : plan.roots.start(p,t,i-83);
            if (std::fwrite(&z,sizeof(z),1,stdout)!=1) return 3;
            for (U j=i==82 ? 6 : 0; j<23; ++j) {
                z = inverse_gate::square(z,p.modulus,0);
                if (z.value()>=2*p.q) return 4;
            }
            cache[i] = canonical(p,z);
        }
        if (std::fwrite(cache+83,sizeof(Digits),13,stdout)!=13) return 5;
        plan.roots.recover(p,cache,0,1);
        if (std::fwrite(cache+82,sizeof(Digits),77,stdout)!=77) return 6;
    }
    return std::feof(stdin) && !std::fflush(stdout) ? 0 : 7;
}
"""


def check_starts(folder, plan, seeds, products):
    binary = compile_host(folder, "starts", CONTROL)
    cases = list(wave.inverse.cases(seeds))
    assert len(cases) == 34

    def probe(data, positions):
        request = data+b"".join(pack("<Q", t) for t in positions)
        result = run([binary], input=request, stdout=PIPE, check=True, timeout=10)
        for a, b, c in iter_unpack("<III", result.stdout):
            assert max(a, b, c) < 1 << 29
            yield a+(b << 29)+(c << 58)

    raw = sha256()
    powers = sha256()
    above = 0
    stream = probe(plan, cases)
    for t in cases:
        q = (t << 24)+1
        assert next(stream) == 1 << 23
        for product in products:
            value = next(stream)
            u = -R*pow(q, -1, product) % product
            assert product*value == R+q*u and value**2 < R*q
            above += value > q
            raw.update(value.to_bytes(12, "little"))
        for product in products:
            value = next(stream)
            assert value == R*pow(product, -(1 << 23), q) % q
            powers.update(value.to_bytes(12, "little"))
        for p in seeds[:77]:
            assert next(stream) == R*pow(p, -(1 << 23), q) % q
    assert next(stream, None) is None and above == 104
    assert (raw.hexdigest(), powers.hexdigest()) == (STARTS, POWERS)
    # A wrong digit in the first group must alter a real powered input.
    damaged = bytearray(plan)
    damaged[len(plan)-2*13882+2*(cases[0] % seeds[1])] ^= 1
    bad = run([binary], input=damaged+pack("<Q", cases[0]), stdout=PIPE, timeout=10)
    assert bad.returncode == 4 and len(bad.stdout) == 24  # first odd group's square
    print("Group starts, over q, inverse leaves", 13*len(cases), above, 77*len(cases))


def schedule():
    for arm in (0, 1):
        yield -1, 3 << 57, arm
    for panel in range(8, 12):
        for bits, start, first in windows(panel):
            assert (1+(start << 24)).bit_length() == bits+2
            for arm in (first, 1-first, 1-first, first):
                yield panel, start, arm


def compare(folder, original, base, plan):
    baseline = _replace(original, "namespace four_wave {", """namespace baseline {
using four_wave::inverse128;
using four_wave::tag;
using four_wave::confirm;""")
    (folder/"baseline.cuh").write_text(baseline)
    binary = compile_host(folder, "timed", TIMER.read_text(), sanitize=False)
    order = list(schedule())
    request = base+plan+b"".join(pack("<QI", t, arm) for _, t, arm in order)
    result = run([binary], input=request, stdout=PIPE, check=True, timeout=50)
    lines = iter(result.stdout.decode().splitlines())
    print("Host reads and masks CPU and wall", next(lines))
    panels = {}
    counts = {}
    times = {}
    for (panel, start, arm), line in zip(order, lines, strict=True):
        fields = line.split()
        cpu, wall = map(float, fields[:2])
        masked, used, probes = map(int, fields[2:5])
        assert min(cpu, wall) > 0
        if start not in counts:
            expected, positions = wave.passing(start, 24)
            counts[start] = expected, positions, probes
        expected, positions, original_probes = counts[start]
        assert (masked, used, probes) == (expected, len(positions), original_probes)
        assert list(map(int, fields[5:])) == positions
        if panel < 0:
            continue
        panels.setdefault(panel, []).append(start)
        pair = times.setdefault(start, [[0., 0.], [0., 0.]])
        pair[arm][0] += cpu
        pair[arm][1] += wall
    del counts[3 << 57]
    assert len(counts) == len(times) == 64
    print("Timed windows, positions, probes", len(counts),
          sum(len(v[1]) for v in counts.values()), sum(v[2] for v in counts.values()))
    groups = [set(starts) for starts in panels.values()]
    assert len(groups) == 4 and all(len(s) == 16 for s in groups)
    for label, starts in [*zip(range(8, 12), groups), ("first", groups[0] | groups[1]),
                          ("second", groups[2] | groups[3]), ("all", set(times))]:
        for index, kind in enumerate(("CPU", "wall")):
            old, new = [sum(times[t][arm][index] for t in starts) for arm in (0, 1)]
            wins = sum(times[t][1][index] < times[t][0][index] for t in starts)
            print(label, kind, "seconds, wins, reduction %, speedup",
                  old, new, wins, 100*(1-new/old), old/new)


def main():
    check_lattices()
    count_work()
    data = wave.configuration(0).payload()
    assert wave.manifest(data) == wave.PRIMARY
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        start = process_time()
        base, x, y = wave.graph.build(folder)
        plan, seeds, products = build(base)
        print("Plan construction and checks CPU", process_time()-start)
        sources = wave.headers(data, fast=True)
        original = sources[wave.HEADER_WAVE.name]
        sources[SOURCE.name] = SOURCE.read_text()
        sources[wave.HEADER_WAVE.name] = grouped(original, len(plan))
        for name, body in sources.items():
            (folder/name).write_text(body)
        device_check(folder)
        check_starts(folder, plan, seeds, products)
        replay = compile_host(folder, "replay", wave.HOST.read_text())
        wave.replay(replay, plan, x, y)
        compare(folder, original, base, plan)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    main()
