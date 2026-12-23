"""Replay both 30-bit GPU arithmetic paths over every coefficient on one CPU core."""
import hashlib
import json
from math import isqrt, prod
from pathlib import Path
import re
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parent
project = root/"cuda-lazy/source"
source = (project/"quartet_bench.cu").read_text()
lazy = (project/"quartet_lazy.cuh").read_text()
qs = list(map(int,re.search(r"primes\[\] = \{(.*?)\}", lazy)[1].split(",")))
for p in qs:
    assert p < 1<<30 and p % (1<<22) == 1
    assert all(p % d for d in range(2,isqrt(p)+1))
prefix = json.loads((root/"proof-prefix/prefix.json").read_bytes())
bound = prefix["L"]*(prefix["B"]//2 + (1<<24) + 1)**2
assert 4*bound < 3*prod(qs)
head = bin(int(prefix["exponent_head_1024"],16))[2:]
assert int(head[:29],2) == 0x14e6a47d
blocks = [int(head[i:i+64],2) for i in range(29,29+6*64,64)]
assert blocks == [int(v,16) for v in re.findall(r"0x([\da-f]+)ULL",lazy)]
body = source[source.index("namespace transform"):source.index("void check(cudaError_t")]
body += source[source.index("U power("):source.index("struct Field")]
body += "}\nnamespace lazy {\nusing namespace transform;\n"
body += lazy[lazy.index("constexpr int length"):lazy.index("template<class Field, bool Inverse>")]
code = r"""
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <algorithm>
#include <vector>
#define __device__
#define __constant__
#define __forceinline__ inline
using std::min;
struct uint2 {uint32_t x,y;};
uint2 make_uint2(uint32_t x,uint32_t y) {return {x,y};}
int __mulhi(int a, int b) {return (int64_t(a)*b)>>32;}
uint32_t __umulhi(uint32_t a, uint32_t b) {return (uint64_t(a)*b)>>32;}
""" + body + r"""
template<int Levels, int Start, bool Inverse, class Field>
void stage(std::vector<U>& data, Field f, const typename Field::Root* w) {
    constexpr int base = 1<<Start;
    constexpr int stride = size/(base*16);
    for (int group=0; group<base; ++group) {
        for (int lane=0; lane<stride; ++lane) {
            U x[16];
            int pos = group*16*stride + lane;
            for(int j=0; j<16; ++j) x[j] = data[pos+j*stride];
            run<Levels,Inverse,base>(x,f,w,base+group);
            if (Start==18 && !Inverse) fold(x,f,w,base+group);
            for(int j=0; j<16; ++j) data[pos+j*stride] = x[j];
        }
    }
}

template<class Field> void verify(int field) {
    std::vector<U> data(size);
    std::vector<typename Field::Root> table(length);
    U q = lazy::primes[field];
    Field f(q);
    auto* w = table.data();
    prepare<Field>(w,field);
    const W a = q-1, b = (q/2)+3727639;
    std::fill(data.begin(), data.end(), b);
    data[0] = a;
    stage<2,0,false>(data,f,w);
    stage<4,2,false>(data,f,w);
    stage<4,6,false>(data,f,w);
    stage<4,10,false>(data,f,w);
    stage<4,14,false>(data,f,w);
    stage<3,18,false>(data,f,w);
    stage<3,18,true>(data,f,w);
    stage<4,14,true>(data,f,w);
    stage<4,10,true>(data,f,w);
    stage<4,6,true>(data,f,w);
    stage<4,2,true>(data,f,w);
    stage<2,0,true>(data,f,w);
    for (int i=0; i<size; ++i) {
        W term = (i ? 2*a*b : a*a) % q;
        int k = (i ? 2*i-size : 1-size);
        W expected = ((b*b%q)*(q+k)+term)%q;
        U actual = f.canonical(data[i]);
        if (actual >= q || W(actual)*2048%q != expected)
            throw std::runtime_error("coefficient mismatch");
    }
}
}
int main() {
    for(int i=0; i<transform::fields; ++i) {
        lazy::verify<lazy::Signed>(i);
        lazy::verify<lazy::Shoup>(i);
        std::printf("PASS %u %d x 2\n",lazy::primes[i],transform::size);
    }
}
"""
with tempfile.TemporaryDirectory() as temp:
    path = Path(temp)/"host"
    subprocess.run(["clang++","-std=c++17","-O3","-Wno-pass-failed","-x","c++","-","-o",path],
                   check=True, input=code.encode(),timeout=20)
    log = subprocess.check_output([path],text=True,timeout=30)
    doc = dict(control_sha256=hashlib.sha256(code.encode()).hexdigest(),
               source=hashlib.sha256(lazy.encode()).hexdigest(),bound=bound,
               product=prod(qs),output=log.splitlines())
    print(log,end="")
    result = root/"host-lazy.json"
    if sys.argv[1:] == ["--record"]:
        with result.open("x") as f:
            json.dump(doc,f,indent=2)
    elif json.loads(result.read_bytes()) != doc:
        raise RuntimeError("different control result")
