"""Five matched screens, direct powers and the previously certified 40-bit census."""
from array import array
from collections import defaultdict
from hashlib import sha256
from itertools import chain
from pathlib import Path
from subprocess import PIPE, run
from sys import byteorder
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

import gfn_family_four_mark as mark
import gfn_family_four_twist_host as host
from gfn_family_four_even_census import REFERENCE
from gfn_five_sources import _replace
from structure import progression_primes

ARMS = ("incumbent", "original", "shared", "wide-shared", "wide-original")
PLAN = list(range(len(ARMS)))
SOURCE = Path(__file__).with_suffix(".hpp")


def prepare(folder):
    """Reuse the original program as control. Specialize only temporary files."""
    host.prepare(folder)
    marked, x, y = mark.build(folder)
    (folder/"twist_shape.hpp").rename(folder/"marked_shape.hpp")
    old, x_old, y_old = host.build_graph(folder, even=True)
    assert len(old)==80428 and (x, y)==(x_old, y_old)
    header = folder/"incumbent.hpp"
    body = header.read_text()
    body = _replace(body, "template<class Visit>\n    bool probe",
                    "template<U radius=12, class Visit>\n    bool probe")
    body = _replace(body, "const U lo = r-12;", "const U lo = r-radius;")
    body = _replace(body, "if (r-stored<=12)", "if (r-stored<=radius)")
    body = _replace(body, "void boundaries()", "template<U radius=12>\nvoid boundaries()")
    body = _replace(body, "r-(v&~3u)<=12", "r-(v&~3u)<=radius")
    header.write_text(body.replace("table.probe(", "table.probe<radius>("))

    source = Path(host.__file__).with_suffix(".cpp").read_text()
    source = _replace(source, '#include "incumbent.hpp"', '#include <incumbent.hpp>')
    layout = source[source.index("struct Graph {"):source.index("struct Report {")]
    plan = layout.replace("struct Graph {", "template<U Products, U Extra>\nstruct Plan {")
    plan = plan.replace("steps", "Products").replace("seeds+left", "seeds+left+Extra")
    source = _replace(source, layout, plan+"using Graph = Plan<steps,0>;\n")
    # Lift exactly the same inverse loop to both representations. The shared
    # scale has a separate slot and does not participate in the prefix tree.
    inverse = source[source.index("void inverse_batch"):source.index("template<bool Audit, U Scale")]
    inverse = _replace(inverse, "void inverse_batch(const Position& p, W t, Digits* node) {",
                       "template<class Op>\nvoid invert_axis(const Op& p, W t, typename Op::Value* node) {\n"
                       "    using Digits = typename Op::Value;")
    inverse = _replace(inverse, "p.multiply(root,inverse).value()==p.one.value()",
                       "canonical(p.value(p.multiply(root,inverse)),p.p.q)==p.p.one.value()")
    extra = SOURCE.read_text()
    extra = _replace(extra, "template<class Arithmetic>\nauto ladder",
                     inverse+"template<class Arithmetic>\nauto ladder")
    (folder/"variants.hpp").write_text(extra)
    source = _replace(source, "// The driver supplies", '#include "variants.hpp"\n\n// The driver supplies')
    assert source.count("graph.read();")==2
    source = source.replace("graph.read();", "load_plans();")
    source = _replace(source, "void census()", "void census(U arm)")
    source = _replace(source, "twist<false,4>(t,report,false);",
                      "run_arm<false,4>(t,report,false,arm);")
    source = _replace(source, "twist<Audit>(positions[i],result,i==0);",
                      "run_arm<Audit,20>(positions[i],result,i==0,arm);")
    source = _replace(source, "require(arm<2", "require(arm<5")
    source = _replace(source, "if constexpr (Audit) boundaries();",
                      "if constexpr (Audit) { boundaries(); arithmetic_checks(); }")
    source = _replace(source, 'argc==2 && std::strcmp(argv[1],"--census")==0) census();',
                      'argc==3 && std::strcmp(argv[1],"--census")==0) census(std::stoul(argv[2]));')
    (folder/"benchmark.cpp").write_text(source)
    return old, marked, x, y


def compile_host(folder, audit):
    flags = ["-fsanitize=undefined", "-fno-sanitize-recover=all"] if audit else []
    binary = folder/("audit" if audit else "timer")
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror", *flags,
         "-isystem", folder, folder/"benchmark.cpp", "-o", binary], check=True, timeout=45)
    return binary


def census(binary, graph):
    primes = [q for q in progression_primes(1<<24, (1<<40)-1) if q>1<<32]
    assert len(primes)==4858 and byteorder=="little"
    payload = graph+"".join(f"{q>>24}\n" for q in primes).encode()
    for arm in PLAN[1:]:
        begin = perf_counter()
        result = run([binary, "--census", str(arm)], input=payload, stdout=PIPE,
                     cwd=binary.parent, timeout=50, check=True)
        records = np.frombuffer(result.stdout, dtype="<u4").reshape(-1,3)
        pos = seen = checks = hits = 0
        digest = sha256()
        for bits in (36,40):
            while seen<len(primes) and primes[seen]<1<<bits:
                t, probes, count = map(int,records[pos])
                assert (t<<24)+1==primes[seen] and count<=probes<=2675**2
                seen += 1
                checks += probes
                hits += count
                digest.update(records[pos+1:pos+1+count])
                pos += 1+count
            prime_hash = sha256(np.asarray(primes[:seen],dtype="<u8")).hexdigest()
            assert (prime_hash,digest.hexdigest())==REFERENCE[bits][:2]
            assert hits=={36:760010,40:1505438}[bits]
            print("Certified", ARMS[arm], bits, "primes, hits, false probes", seen,hits,checks-hits)
        assert seen==len(primes) and pos==len(records)
        print("Census verification wall", ARMS[arm], round(perf_counter()-begin,4))
        del records, result


def negative_control(binary, old, marked, expected):
    words = array("I")
    words.frombytes(marked)
    # Remove the mark from one right-hand terminal by replacing its raw
    # operand with the plain 2^(4N) slot. Keep all references in bounds.
    first_right = 82+5350+2*1672+2*2675
    assert words[first_right+1]!=0
    words[first_right+1] = 0
    bad = old+words.tobytes()
    order = [(host.SHALLOW, arm) for arm in (2,3)]
    for _, _, sample, _, _ in host.invoke(binary,bad,order,True):
        assert sample!=expected
    print("Missing mark detected by both key audits")


def verify(binary, old, marked, x, y, panels):
    expected = host.shallow(x,y)
    assert len(expected)==461
    order = [(host.SHALLOW, arm) for arm in PLAN[1:]]
    order.extend((t, arm) for _,t,_ in panels for arm in PLAN)
    samples = {}
    reference = {}
    for (t,arm), summary, sample, hits, _ in host.invoke(binary,old+marked,order,True):
        pair = (t,bool(arm))
        if pair not in samples:
            s = host.passing(t,24 if arm else 22)[1][0]
            if arm:
                q = 1+(s<<24)
                values = chain(*host.direct(x,y,s))
                samples[pair] = host.key_hash(host.RADIX*v % q for v in values)
            else:
                samples[pair] = host.key_hash(host.keys(s,5))
        assert sample==samples[pair], (arm,t,sample,samples[pair])
        if t==host.SHALLOW:
            assert hits==expected and summary[0]==552
            print("Shallow passes, probes, hits, digest", ARMS[arm], *summary)
        else:
            assert not hits
            reference[t,arm] = summary
    assert len(reference)==len(panels)*len(PLAN)
    for arm in PLAN:
        print("Target passes and false probes", ARMS[arm],
              *(sum(reference[t,arm][j] for _,t,_ in panels) for j in (0,1)))
    negative_control(binary,old,marked,samples[host.SHALLOW,True])
    return reference


def timing(binary, graph, panels, reference):
    order = [(host.WARM,arm) for arm in PLAN]
    for n,(_,t,first) in enumerate(panels):
        k = n%len(PLAN)
        row = PLAN[k:]+PLAN[:k]
        if bool(first) ^ (n>=32):
            row.reverse()
        order.extend((t,arm) for arm in row+row[::-1])
    clock = defaultdict(float)
    visits = defaultdict(int)
    for (t,arm), summary, _, _, elapsed in host.invoke(binary,graph,order,False):
        if t==host.WARM:
            continue
        assert reference[t,arm]==summary
        visits[t,arm] += 1
        for j,seconds in enumerate(elapsed):
            clock[t,arm,j] += round(seconds*1e9)
    assert visits.keys()==reference.keys() and set(visits.values())=={2}

    def totals(group, j):
        return [int(sum(clock[t,arm,j] for _,t,_ in group)) for arm in PLAN]

    print("Arm order", ARMS)
    for j, unit in enumerate(("CPU","wall")):
        groups = [totals(panels[i:i+16],j) for i in range(0,len(panels),16)]
        bands = [totals([p for p in panels if p[0]==bits],j) for bits in range(71,84)]
        pooled = totals(panels,j)
        print(unit,"panel ns",groups)
        print(unit,"width ns",bands)
        print(unit,"pooled ns",pooled)
        for a,b in ((2,1),(3,4),(3,2),(4,1),(1,0),(2,0),(3,0)):
            ratio = lambda row: row[a]/row[b]
            halves = [ratio(totals(panels[i:i+32],j)) for i in (0,32)]
            print(unit, ARMS[a], "/", ARMS[b], "first, repeat, pooled, max panel, max width",
                  *halves, ratio(pooled), max(map(ratio,groups)), max(map(ratio,bands)))


def main(folder):
    old, marked, x, y = prepare(folder)
    panels = list(chain.from_iterable(host.windows(i) for i in range(4,8)))
    starts = sorted(t for i in range(8) for _,t,_ in host.windows(i))
    assert len(panels)==64 and host.WARM not in starts and starts[-1]+host.WIDTH<=1<<61
    assert all(b-a>=host.WIDTH for a,b in zip(starts,starts[1:]))
    audit = compile_host(folder, True)
    reference = verify(audit,old,marked,x,y,panels)
    census(audit,old+marked)
    timer = compile_host(folder, False)
    timing(timer,old+marked,panels,reference)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable host checks")
    with TemporaryDirectory() as tmp:
        main(Path(tmp))
