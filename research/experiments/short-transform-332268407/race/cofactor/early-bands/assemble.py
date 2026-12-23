"""Adapt the earlier paired GPU sieve to an ordinary Mersenne factor search."""
import csv
import gzip
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import re
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
archive = here.parent
cuda = archive/"wide/cuda"
sys.path.insert(0,str(cuda))
import controller
from prepare import change, m, require, stub
targets = {500000009:67, 339589931:68}
positive = [(335064689,47920467739), (335064853,55324855248),
            (335065603,157232036540), (335071171,437895693024)]

def recorded():
    output = {}
    for p,exp in targets.items():
        require(all(p % d for d in range(2,isqrt(p)+1)), "composite p")
        data = archive/"remainder-depth"/f"M{p}.html.gz"
        raw = gzip.decompress(data.read_bytes())
        text = " ".join(re.sub("<.*?>"," ",raw.decode(),flags=re.S).split())
        require(f"TF: {exp}-" in text and "Proof certified good" in text,"unexpected prior history")
        with (archive/f"M{p}.csv").open() as f:
            qs = sorted(int(r["Factor"]) for r in csv.DictReader(f))
        require(all(pow(2,p,q)==1 and str(q) in text and (q-1)%(2*p)==0 for q in qs),
                "unverified published factor")
        output[p] = [(q-1)//(2*p) for q in qs]
    require(output=={500000009:[12391,102660,119979],339589931:[1,440283496]},"factor list changed")
    for i,(p,k) in enumerate(positive):
        q=2*p*k+1
        require(q.bit_length()==65+i and pow(2,p,q)==1,"historical divisor error")
    return output

def bundle():
    files = controller.bundle()
    require(controller.hashes(files)==json.loads((cuda/"result.json").read_bytes())["sources"],
            "unknown baseline")
    source = (m.project/"mersenne_tf28.cuh").read_text()
    require(sha256(source.encode()).hexdigest()==json.loads(
        (cuda.parent/"b73/checked.json").read_bytes())["sources"]["mersenne_tf28.cuh"],"changed reference")
    files["mersenne_tf28.cuh"] = source
    del files["power.cuh"]
    files["residue.cuh"] = (here/"residue.cuh").read_text()
    code = files["engine.cu"].split("__global__ void exceptions(")[0]
    code = change(code,'#include "power.cuh"','#include "residue.cuh"')
    code = change(code,"__global__ void screen(","template<int Mode>\n__global__ void screen(")
    # Only q must be free of small factors. k may contain any prime.
    start = code.index("        for (U j = first + offset;")
    end = code.index("        if (row.z",start)
    code = code[:start]+code[end:]
    files["engine.cu"] = change(code,"residue(p, k)","power<Mode>(p, k)")
    header = files["verify.hpp"]
    header = change(header," &&\n            std::gcd(U(b.start % wheel), wheel) == 1","")
    files["verify.hpp"] = change(header,"r % s == 0 || ","")
    cases = ",\n".join(f"    {{{p},{k}ULL}}" for p,k in positive)
    files["schedule.hpp"] = (files["schedule.hpp"].split("constexpr W controls")[0]+
        "constexpr W witnesses[][2]={\n"+cases+"\n};\n")
    run = files["run.cu"].split("void positive(")[0]
    run = change(run,"struct Scan {","struct Scan {\n    U mode=0;")
    low = run.index("            screen<<<")
    high = run.index(";",low)+1
    launch = run[low:high].strip()
    lines = ["            switch (mode) {"]
    for i in range(6):
        lines.append(f"            case {i}: "+launch.replace("screen<<<",f"screen<{i}><<<")+" break;")
    lines.extend(['            default: throw std::logic_error("bad arithmetic mode");','            }'])
    run = run[:low]+"\n".join(lines)+run[high:]
    run = change(run, '<<" paired=1 blocks="', '<<" mode="<<mode<<" blocks="')
    files["run.cu"] = run+(here/"experiment.cu").read_text()
    files["remote.py"] = change(files["remote.py"],'["./run","0","12"]','["./run"]')
    return files

host_test = r"""
#include <random>
int main() {
    std::mt19937_64 gen(68);
    U n=0;
    for (auto [p,k]:witnesses) {
        auto v=power<0>(p,k);
        require(v.x==1 && v.y==0,"missing reference factor");
        audit_power(p,{k,v.x,v.y});
    }
    for (U p:{500000009,339589931}) {
        auto test = [&](W k) {
            Big q=2*Big(p)*k+1;
            if (q<(Big(1)<<64)) {
                auto a=power<1>(p,k);
                auto b=p==500000009 ? power<4>(p,k) : power<5>(p,k);
                require(a.x==b.x && a.y==b.y,"narrow mismatch");
                audit_power(p,{k,a.x,a.y});
            }
            // The largest 28-bit seed for these p is 2^43; extend the
            // tested range downward only when the seed is below q.
            if (q>=(Big(1)<<44)) {
                auto a=power<0>(p,k);
                auto b=p==500000009 ? power<2>(p,k) : power<3>(p,k);
                require(a.x==b.x && a.y==b.y,"wide mismatch");
                audit_power(p,{k,a.x,a.y});
            }
            ++n;
        };
        for (U i=0; i<5; ++i) test(input_keys[p==500000009 ? 0:1][i]);
        for (U bit=30;bit<68;++bit) {
            W start=boundary(p,bit),end=boundary(p,bit+1);
            test(start);
            test(end-1);
            for (U j=0;j<1024;++j) test(start+gen()%(end-start));
        }
    }
    std::cout<<n<<std::endl;
}
"""

def check(files):
    keys=recorded()
    lists=[(values+[1]*5)[:5] for values in keys.values()]
    arrays="constexpr W input_keys[2][5]="+str(lists).replace("[","{").replace("]","}")+";\n"
    with tempfile.TemporaryDirectory(dir=here) as tmp:
        wd=Path(tmp)
        for name,data in files.items():
            (wd/name).write_text(data)
        (wd/"cuda_runtime.h").write_text(stub+
            "\nuint64_t __umul64hi(uint64_t a,uint64_t b) {return (__uint128_t(a)*b)>>64;}\n")
        run=re.sub("<<<.*?>>>","",files["run.cu"])
        run=change(run,"int main() try","int gpu_main() try")
        (wd/"check.cpp").write_text(run+arrays+host_test)
        subprocess.run(["clang++","-std=c++17","-I.","-O1","-fsanitize=undefined",
                        "-fno-sanitize-recover=all","check.cpp","-o","check"],check=True,cwd=wd,timeout=20)
        n=int(subprocess.check_output(["./check"],cwd=wd,text=True,timeout=10))
    require(n==2*(5+38*1026),"missing host checks")
    return dict(input_cases=n,positive_controls=len(positive),sources=controller.hashes(files))

if __name__=="__main__":
    result=check(bundle())
    if sys.argv[1:]==["--record"]:
        with (here/"checked.json").open("x") as f:
            json.dump(result,f,indent=2)
    require(result==json.loads((here/"checked.json").read_bytes()),"preflight changed")
    print(result)
