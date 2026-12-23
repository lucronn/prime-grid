"""Reuse the audited 73-bit arithmetic and compare longer paired sieve blocks."""
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import counts

here = Path(__file__).resolve().parent
prior = here.parent/"b73"
spec = spec_from_file_location("previous", prior/"build.py")
previous = module_from_spec(spec)
spec.loader.exec_module(previous)
from prepare import change, m
from measure import require
import controller

def bundle():
    files = previous.bundle()
    recorded = json.loads((prior/"checked.json").read_bytes())
    require(controller.hashes(files) == recorded["sources"], "baseline changed")
    files["common.hpp"] = change(files["common.hpp"], "constexpr U width = 8192, wheel = 4620;",
                                  "U width = 8192;\nconstexpr U wheel = 4620;")
    verify = files["verify.hpp"].split("    // Check every candidate")[0]
    verify = change(verify, "std::array<unsigned char, width> seen{};",
                    "std::vector<unsigned char> seen(length, 0);")
    files["verify.hpp"] = verify + (here/"sample.inc").read_text()

    schedule = change(files["schedule.hpp"], "W last, bool paired) {",
                      "W last, bool paired, bool subset=false) {\n    W classes = 0;")
    files["schedule.hpp"] = change(schedule, "            for (W start=r;",
        "            if (subset && classes++ % 64 != 0) continue;\n            for (W start=r;")

    # The original 8192-wide screen is the baseline. Keep identical strike
    # arithmetic and replace compaction and output for the longer screens.
    code = files["engine.cu"]
    prefix, screen = code.split("template<bool Packed>")
    baseline = change(screen, "    static_assert(width", "    constexpr U width=8192;\n    static_assert(width")
    long = screen.split("    // Compact before")[0]
    long = change(long, "void screen(", "void screen_long(")
    long = change(long, '    static_assert(width == 256 * 32, "one bitmap word per thread");',
                  '    static_assert(Width == 32768 || Width == 65536);')
    long = change(long, "marked[width / 32]", "marked[Width / 32]")
    long = change(long, "offsets[width]", "offsets[4096+255]")
    long = change(long, "    marked[lane] = 0;",
                  "    for (U i=lane; i<(length+31)/32; i+=256) marked[i]=0;")
    files["engine.cu"] = (prefix+"template<bool Packed>"+baseline+"\ntemplate<U Width>"+
                          long+(here/"compact.cuh").read_text())

    source = files["run.cu"].split("int main(int argc")[0]
    source = change(source, "    bool packed=true;\n", "")
    source = change(source, "checks{8*width}", "checks{8*65536}")
    start = source.index("            if (packed) screen")
    end = source.index("            success(cudaGetLastError());", start)
    call = source[start:source.index(";", start)+1].split("screen<true>",1)[1]
    source = source[:start] + "\n".join([
        "            if (width==8192) screen<true>"+call,
        "            else if (width==32768) screen_long<32768>"+call,
        "            else if (width==65536) screen_long<65536>"+call,
        '            else throw std::runtime_error("invalid width");\n']) + source[end:]
    source = change(source, "0,31,32,255,256,4175,8191", "0u,31u,32u,255u,256u,width-32,width-1")
    source = change(source, "2200000ULL*2200000", "3100000ULL*3100000")
    source = change(source, "composite(2200001)", "composite(3100001)")
    source = change(source, "keys.reserve(6000000)", "keys.reserve(11000000)")
    source = change(source, "(Big(1)<<72)+(Big(i)<<68)", "(Big(1)<<73)+(Big(i)<<69)")
    files["run.cu"] = source + (here/"compare.inc").read_text()
    return files


def check(files):
    # Build a host version without CUDA kernel launch syntax, as for b73.
    # Check the actual power function and the representative schedule.
    with tempfile.TemporaryDirectory() as tmp:
        wd = Path(tmp)
        for name, data in files.items():
            (wd/name).write_text(data)
        (wd/"cuda_runtime.h").write_text(previous.prepare.stub)
        source = change(re.sub("<<<.*?>>>","",files["run.cu"]), "int main(int argc", "int cuda_main(int argc")
        test = previous.host_test.replace('    std::cout<<total', """
    for (U size : {8192,32768,65536}) {
        width = size;
        const auto blocks = schedule(target,edge(0),edge(1)-1,true,true);
        W sum = 0;
        for (auto b : blocks) {
            W m = b.packed>>32;
            U n = U(b.packed);
            require(n && n<=size && b.start*m>=edge(0) &&
                    (b.start+W(n-1)*wheel)*m<edge(1), "schedule mismatch");
            sum += n;
        }
        std::cout << blocks.size() << " " << sum << std::endl;
    }
    std::cout<<total""")
        (wd/"check.cpp").write_text(source+test)
        subprocess.run(["clang++", "-std=c++17", "-O2", "-I.", "-fsanitize=undefined",
                        "-fno-sanitize-recover=all", "check.cpp", "-o", "check"],
                       cwd=wd, check=True, timeout=20)
        out = subprocess.check_output(["./check"], cwd=wd, text=True, timeout=10).splitlines()
    require(len(out)==4, "incomplete preflight")
    for size, row in zip(counts.WIDTHS, out):
        require(tuple(map(int,row.split()))==counts.representative(size)[:2], "sample schedule discrepancy")
    n, hits, first, last = map(int,out[-1].split())
    require(n==71408 and hits>=8 and (first,last)==counts.interval(1<<73,1<<74),
            "bad power reference or interval")
    return dict(sources=controller.hashes(files), comparisons=n, matches=hits, first=first, last=last)


if __name__=="__main__":
    value = check(bundle())
    if sys.argv[1:]==["--record"]:
        with (here/"checked.json").open("x") as out:
            json.dump(value, out, indent=2)
    require(value==json.loads((here/"checked.json").read_bytes()), "preflight changed")
    print({k:v for k,v in value.items() if k!="sources"})
