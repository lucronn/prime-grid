"""Compile scratch-only specializations of the existing carry kernels."""
from hashlib import sha256
import json
from math import isqrt, prod
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
PROJECT = Path.home()/"Projects/eff-prime-search"
INPUTS = [79200457, 80621093, 81669959, 82057549, 82375531, 82752047, 82775777, 82780523]
N = 1 << 22
R = 1 << 32
REF = [2130706433, 2113929217, 2088763393, 2013265921, 1811939329, 1711276033]
LAZY = [998244353, 985661441, 943718401, 935329793, 918552577, 897581057]
SHIFTS = [0, 27, 53, 80, 106, 133]
COUNT = 4096


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def columns(x):
    return [(x >> start) & ((1 << (stop-start))-1)
            for start, stop in zip(SHIFTS, SHIFTS[1:]+[192])]


def crt(primes, factor):
    q = prod(primes)
    return dict(primes=primes, product=q, modulus_columns=columns(q),
                quotient_divisor=q >> 165, input_divisor=factor,
                crt_weights=[(R*factor*pow(q//p, -1, p)) % p for p in primes],
                weight_columns=[columns(q//p) for p in primes])


def analyze(d):
    b = d << 53
    bound = b + (1 << 24)
    centered = b//2 + (1 << 24) + 1
    p, q = prod(REF), prod(LAZY)
    a, c = 3*N*bound**2, N*centered**2
    check(2*a < p and 1000*c < 999*q, "CRT range")
    check(2*bound < prod(REF[:3]) and 2*centered < prod(LAZY[:3]), "decode")
    check((bound >> 64) < 1 << 16, "digit output range")
    check((1 << 58) + 2*d*d < d*(1 << 32), "reciprocal estimate")
    check((1 << 58)//d < R, "reciprocal range")
    bias = ((b*b+b)//2) + ((b*b) << 24)
    check(0 < bias-a and ((a+bias) >> 159) < d, "unsigned division")
    check((a+bias)//(b*b) < 1 << 25, "quotient")
    partial = (d*d >> 1) + (1 << 24)
    calculated = [0, 1 << 25, d//2, 1 << 25, partial % (1 << 27), (d*d >> 3)+(partial >> 27)]
    check(columns(bias) == calculated, "bias reconstruction")
    return dict(d=d, b=b, reciprocal=(1 << 58)//d, bias_words=calculated,
                reference_fraction=a/p, lazy_fraction=c/q, division_error=2**26/d+2*d/R)


def replace_once(source, old, new):
    check(source.count(old) == 1, old)
    return source.replace(old, new)


def adapt(name):
    # Replay the exact headers whose hashes are in validation.json even if
    # a later project build changes the original source.
    if (HERE/name).exists():
        return (HERE/name).read_text()
    source = (PROJECT/name).read_text()
    out = replace_once(source, "#include <stdint.h>", '#include <stdint.h>\n#include "quartet_radix.h"')
    out = replace_once(out, "constexpr U D = 79200457;", "using quartet_radix::D;")
    out = replace_once(out, "39600228", "D/2")
    out = replace_once(out, "98356968", "quartet_radix::bias106")
    out = replace_once(out, "784089071993780LL", "quartet_radix::bias133")
    out = out.replace("79,200,457 * 2^53", "D * 2^53")
    out = out.replace("0.11*Q", "0.15*Q").replace("0.746Q", "0.984Q")
    (HERE/name).write_text(out)
    return out


def clean(source):
    return re.sub(r"^#(?:include|pragma once).*", "", source, flags=re.M)


def host_code():
    setup = """
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <cassert>
#include <memory>
#include <cstdint>
#define __device__
#define __forceinline__ inline
#define __global__
#define __shared__ static
#define __syncthreads() ((void)0)
struct { unsigned x; } threadIdx,blockIdx;
inline unsigned __umulhi(unsigned a,unsigned b) { return ((unsigned long long)a*b)>>32; }
"""
    reference = clean(adapt("quartet_carry.cuh").split("inline void carry_square")[0])
    lazy = clean(adapt("quartet_lazy_carry.cuh").split("inline void carry_lazy")[0])
    radix = clean((HERE/"quartet_radix.h").read_text())
    invocations = []
    parts = [setup]
    for d in INPUTS:
        parts.append(f"#define QUARTET_ODD {d}")
        for family, code, file in [("ref", reference, "carry-lab/host.cpp"),
                                    ("fold", reference, "carry-lab/fold.cpp"),
                                    ("lazy", lazy, "lazy-carry/host.cpp")]:
            ns = f"{family}_{d}"
            checktext = clean((HERE.parent/file).read_text())
            checktext = replace_once(checktext, 'const Z B("713374297265545983033344");',
                                     'const Z B = Z(D)<<53;')
            checktext = replace_once(checktext, "constexpr U num=32768;", f"constexpr U num={COUNT};")
            checktext = replace_once(checktext, "int main()", "void execute()")
            parts += [f"namespace {ns} {{", radix, code, checktext, "}"]
            invocations.append(f'std::cout<<"{ns}\\n"; {ns}::execute();')
        parts.append("#undef QUARTET_ODD")
    return "\n".join(parts+["int main(){", *invocations, "}"])


def main():
    constants = [analyze(d) for d in INPUTS]
    edges = [analyze(d) for d in (75000001, 90999999)]
    check(edges[-1]["reference_fraction"] < 0.15 and edges[-1]["lazy_fraction"] < 0.984, "bound")
    # Outward bound valid for every allowed D, using each summand's maximum.
    check(2**26/75000000+2*91000000/2**32 < 1, "interval bound")
    source = host_code()
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        output = Path(tmp)/"control"
        subprocess.run(["clang++","-std=c++17","-O1","-Wall","-Wextra","-isystem","/opt/homebrew/include",
                        "-L/opt/homebrew/lib","-x","c++","-","-lgmpxx","-lgmp","-o",output],
                       input=source, text=True, check=True)
        lines = subprocess.check_output([output], text=True).splitlines()
    check(len(lines) == len(INPUTS)*9, "missing test cases")
    rows = {}
    for i in range(0, len(lines), 3):
        kind = lines[i]
        values = []
        for multiplier, line in zip((1,3), lines[i+1:i+3]):
            row = {k:int(v) for k,v in re.findall(r"(\w+)=(\d+)",line)}
            check(line.startswith("PASS") and row["digits"] == COUNT and row["multiplier"] == multiplier
                  and row["splits"] == COUNT+2 and row["residues"] == COUNT*6, "bad result")
            values.append(row)
        rows[kind] = values
    totals = {key:sum(row.get(key,0) for tests in rows.values() for row in tests)
              for key in ("digits","splits","residues","crossings","corrections")}
    sources = [HERE/f for f in ("quartet_radix.h","quartet_carry.cuh","quartet_lazy_carry.cuh","validate.py")]
    maximum_digit = isqrt((999*prod(LAZY)-1)//(1000*N))
    maximum_d = (maximum_digit-(1<<24)-1)>>52
    info = dict(totals=totals, parameters=constants, reference=crt(REF,1), lazy=crt(LAZY,2048),
                bound_checks=edges, lazy_max_odd_safe=maximum_d-(maximum_d%2 == 0),
                results=rows, host_sha256=sha256(source.encode()).hexdigest(),
                files={p.name:sha256(p.read_bytes()).hexdigest() for p in sources})
    out = HERE/"validation.json"
    if out.exists():
        check(json.loads(out.read_bytes()) == info, "control result differs")
    else:
        out.write_text(json.dumps(info, indent=2)+"\n")
    print(totals)
    print(constants[-1])


if __name__ == "__main__":
    main()
