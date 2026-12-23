"""Compare the previous streaming queue, one reservation per lane and fixed powers."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import ledger
from ledger import HERE as here, PRIOR as prior, require

sys.path.insert(0, str(prior))
import build
from build import controller, change, m


def read(path):
    return json.loads(path.read_bytes())


def special(power):
    # Generate a separate copy to keep the baseline arithmetic byte-for-byte.
    body = power[power.index("__device__ __forceinline__ ulonglong2 inverse_power28"):]
    body = change(body, "inverse_power28(uint32_t p, uint64_t k) {",
                  "specialized_power(uint64_t k) {\n    constexpr uint32_t p = target;")
    body = change(body, "const int left = 26-__clz(code);",
                  "constexpr int left = 24;\n    static_assert((p+83)>>left == 59);")
    return change(body, "    for (int i=left-1;", "    #pragma unroll\n    for (int i=left-1;")


def bundle():
    files = build.bundle()
    require(controller.hashes(files) == read(prior/"checked.json")["sources"], "baseline changed")
    engine = files["engine.cu"]
    # Both algorithms use the same strike table, indexing, and shared bitmap.
    head = engine[engine.index("template<U Width>"):engine.index("    // Stream a long sieve")]
    head = change(head, "template<U Width>", "template<bool Fixed>")
    head = change(head, "void screen_long", "void grouped")
    head = change(head, "    static_assert(Width == 32768 || Width == 65536);",
                  "    constexpr U Width = 65536;")
    head = change(head, "offsets[4096+255]", "offsets[Masks::page]")
    files["engine.cu"] = "\n".join([engine, special(files["mersenne_tf28.cuh"]),
                                    (here/"group.cuh").read_text(), head,
                                    (here/"queue.inc").read_text()])

    source = files["run.cu"].split("struct Choice {")[0]
    source = change(source, "struct Scan {", "U mode = 0;\n\nstruct Scan {")
    a = source.index("            if (width==8192)")
    b = source.index("            success(cudaGetLastError());", a)
    args = source[a:source.index(";",a)+1].split("screen<true>",1)[1]
    # Historical positive controls have different exponents. They always
    # execute the variable-exponent path with the selected queue.
    source = source[:a] + "\n".join([
        "            if (mode == 0) screen_long<65536>"+args,
        "            else if (mode == 1 || p != target) grouped<false>"+args,
        "            else grouped<true>"+args+"\n"]) + source[b:]
    source = change(source, "3100000ULL*3100000", "4400000ULL*4400000")
    source = change(source, "composite(3100001)", "composite(4400001)")
    source = change(source, "keys.reserve(11000000)", "keys.reserve(22000000)")
    source = change(source, "(Big(1)<<73)+(Big(i)<<69)", "(Big(1)<<74)+(Big(i)<<70)")
    files["run.cu"] = source+(here/"experiment.inc").read_text()
    return files


def controls(files):
    with tempfile.TemporaryDirectory() as tmp:
        wd = Path(tmp)
        for name,data in files.items():
            (wd/name).write_text(data)
        (wd/"cuda_runtime.h").write_text(build.previous.prepare.stub)
        code = re.sub("<<<.*?>>>", "", files["run.cu"])
        code = change(code, "int main(int argc", "int cuda_main(int argc")
        code += (here/"host.inc").read_text()
        (wd/"test.cpp").write_text(code)
        subprocess.run(["clang++","-O2","-std=c++17","-I.","-fsanitize=undefined",
                        "-fno-sanitize-recover=all","test.cpp","-o","test"],
                       cwd=wd, check=True, timeout=35)
        rows = subprocess.check_output(["./test"],cwd=wd,text=True,timeout=15).splitlines()
    tests, history, sample = [tuple(map(int,s.split())) for s in rows]
    require(tests == (65536,128,ledger.interval(0)[0],ledger.interval(15)[1]), "incomplete controls")
    require(history == ledger.historical(65536) and sample == ledger.representative(65536),
            "representative schedule differs")
    return dict(sources=controller.hashes(files), test=sha256(code.encode()).hexdigest(),
                powers=tests[0], queues=tests[1], first=tests[2], last=tests[3],
                historical=list(history), current=list(sample), counts=ledger.EXPECTED)


if __name__ == "__main__":
    require(sys.argv[1:] in ([],["--record"]), "usage: assemble.py [--record]")
    data = controls(bundle())
    if sys.argv[1:]:
        with (here/"checked.json").open("x") as output:
            json.dump(data,output,indent=2)
            output.write("\n")
    require(read(here/"checked.json") == data, "changed preflight")
    print({k:v for k,v in data.items() if k != "sources"})
