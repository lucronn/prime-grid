"""Full-size CPU replay of the device's 16-way butterflies and shared-memory maps."""
from pathlib import Path
import subprocess
import tempfile
from hashlib import sha256
import json
import sys

folder = Path(__file__).resolve().parent
project = folder/"cuda-fold/source"
source = (project/"quartet_bench.cu").read_text()
body = source[source.index("namespace transform"):source.index("void check(cudaError_t")]
body += source[source.index("U power("):source.index("template<int From, int To")]
code = r"""
#include <cstdio>
#include <cstdint>
#include <stdexcept>
#include <algorithm>
#include <vector>
#define __device__
#define __forceinline__ inline
using std::min;
uint32_t __umulhi(uint32_t a, uint32_t b) { return (uint64_t(a)*b)>>32; }
""" + body + r"""
template<int Stride, int Width>
void slots(int n) {
    std::vector<int> seen(n,0);
    for(int lane=0; lane<n/16; ++lane) {
        for(int i=0; i<16; ++i) {
            int idx = slot<Stride,Width>(lane,i);
            if (idx < 0 || idx >= n || seen[idx]++) throw std::runtime_error("collision");
        }
    }
}

template<int Levels, int Start, bool Inverse>
void stage(std::vector<U>& data, Field f, const U* w) {
    constexpr int base = 1<<Start;
    constexpr int stride = size/(base*16);
    for (int group=0; group<base; ++group) {
        for (int lane=0; lane<stride; ++lane) {
            U x[16];
            int pos = group*16*stride + lane;
            for(int j=0; j<16; ++j) x[j] = data[pos+j*stride];
            butterfly<Levels,Inverse,(Start>=10)>(x,f,w,base+group,base);
            if (Start == 18 && !Inverse) fold(x,f,w,base+group);
            for(int j=0; j<16; ++j) data[pos+j*stride] = x[j];
        }
    }
}

void run(int field) {
    std::vector<U> data(size), table(size);
    U q = primes[field];
    Field f{q};
    U* w = table.data();
    make_table(w,q,roots[field]); pack(w);
    // (a+bX+...+bX^(L-1))^2 has a direct formula in the negacyclic ring.
    const W a=12000123, b=12345678;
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
        const W term = (i ? 2*a*b : a*a) % q;
        const int k = (i ? 2*i-size : 1-size);
        const W expected = ((b*b%q)*(q+k)+term)%q;
        if((W(data[i])*1024)%q!=expected) throw std::runtime_error("coefficient mismatch");
    }
    std::printf("PASS %u %d\n",q,size);
}
}
int main() {
    for (int lane=0;lane<64; ++lane)
        for(int item=0;item<16;++item) {
            int output=item*64+lane;
            if((output%64)*16+output/64 != lane*16+item) return 1;
        }
    using namespace transform;
    slots<64,8>(8192); slots<16,8>(8192); slots<1,8>(8192);
    slots<256,1>(4096); slots<16,1>(4096); slots<1,1>(4096);
    for(int i=0; i<fields; ++i) run(i);
}
"""
with tempfile.TemporaryDirectory() as temp:
    exe = Path(temp)/"direct"
    subprocess.run(["clang++","-O3","-std=c++17","-Wno-pass-failed","-x","c++","-","-o",exe],
                   check=True, input=code.encode(),timeout=20)
    log = subprocess.check_output([exe],text=True,timeout=30)
    print(log,end="")
    doc = dict(code_sha256=sha256(code.encode()).hexdigest(), output=log.splitlines())
    dest = folder/"host-fast.json"
    if sys.argv[1:] == ["--record"]:
        with dest.open("x") as out:
            json.dump(doc,out,indent=2)
    elif json.loads(dest.read_bytes()) != doc:
        raise RuntimeError("host control differs")
