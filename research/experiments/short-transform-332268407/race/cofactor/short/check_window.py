"""Check the C++ endpoint calculation against whole-integer signed digit sums."""
from ctypes import CDLL, c_int64, c_uint32, c_uint64, POINTER
from pathlib import Path
from random import Random
import subprocess
import tempfile

from words import require, WORD, here

head="""
#include <vector>
#include <optional>
#include <stdexcept>
#include "state.h"
static void check(bool ok,const char* why) {
    if (!ok) throw std::runtime_error(why);
}
"""

tail="""
extern "C" int partial(Word* window, u32 n, u32 p, u64* out) {
    vector<Word> digits(window,window+128);
    auto value=fromWindow(digits,n,p);
    if (!value) return 0;
    *out=*value;
    return 1;
}
"""


def test(function):
    rng=Random(1000000007)
    checked=ambiguous=0
    for n in (128,256,512):
        for width in (25,30,34,39):
            p=n*width+1
            modulus=(1<<p)-1
            starts=[(i*p+n-1)//n for i in range(n)]
            patterns=[[0]*n,[1]*n,[-1]*n,[-(1<<63)]*n,[(1<<63)-1]*n]
            for _ in range(64):
                patterns.append([rng.randrange(-(1<<63),1<<63) for _ in range(n)])
            for digits in patterns:
                x=sum(d<<s for d,s in zip(digits,starts,strict=True))%modulus
                view=(c_int64*128)(*digits[-32:],*digits[:96])
                out=c_uint64(0)
                if function(view,n,p,out):
                    require(out.value==x%WORD,"partial read mismatch")
                    checked+=1
                else:
                    ambiguous+=1
    require(ambiguous>=12 and checked>750,"control cases missing")
    return checked,ambiguous


if __name__=="__main__":
    core=(here/"low.cpp").read_text().split("}  // namespace")[0]
    code=head+core[core.index("std::optional<u64> fromWindow"):]+tail
    with tempfile.TemporaryDirectory(dir=here) as temp:
        binary=Path(temp)/"partial.dylib"
        inc=here.parents[1]/"checked-prpll/src"
        subprocess.run(["clang++","-O2","-std=c++20","-dynamiclib","-I"+str(inc),
                        "-x","c++","-","-o",binary],text=True,input=code,check=True)
        function=CDLL(str(binary)).partial
        function.argtypes=(POINTER(c_int64),c_uint32,c_uint32,POINTER(c_uint64))
        exact,fallback=test(function)
        print(exact,"exact words,",fallback,"ambiguous windows requiring full read")
