"""Compare the literal five-limb kernels to arbitrary-precision signed REDC."""
import ctypes
import hashlib
import json
from pathlib import Path
from random import Random
import subprocess
import tempfile


root = Path(__file__).resolve().parent
radix = 1 << 14
R = radix**5
UInt = ctypes.c_uint32
Digits = UInt*5
prefix = """
#include <stdint.h>
#include <bit>
using uint = uint32_t;
constexpr uint MASK = 16383;
int as_int(uint a) {return std::bit_cast<int32_t>(a);}
extern "C"
"""


def limbs(number):
    x = [number >> (14*i) & 16383 for i in range(4)]
    return Digits(*x,number >> 56)


def run(bits, temp):
    src = root.parent/f"b{bits}"/"signed.cl"
    shader = src.read_text()
    body = shader[shader.index("inline void square"):shader.index("inline ulong2 residue")]
    dylib = temp/f"reduce{bits}.dylib"
    subprocess.run(["clang++","-std=c++20","-dynamiclib","-O3","-x","c++","-","-o",dylib],
                   check=True,input=prefix+body.replace("inline void square","void square"),text=True)
    kernel = ctypes.CDLL(str(dylib)).square
    kernel.argtypes = (Digits,Digits,UInt,UInt)
    kernel.restype = None
    rng = Random(1000000007)
    limit = 1 << bits
    offsets = [1,3,5,radix-1,radix+1,radix**2-1,radix**4-1]
    moduli = [v for a in offsets for v in (limit-a,limit//2+a)]
    moduli.extend(rng.randrange(limit//2+1,limit,2) for _ in range(2048))
    checked = 0
    signs = [0,0]
    for q in moduli:
        inverse = pow(-q,-1,4*R)
        qdigits = limbs(q)
        values = {0,1,-1,q-1,1-q,q-2,2-q,q//2,-(q//2),rng.randrange(1-q,q)}
        for x in values:
            for h in (bits-69,bits-68):
                modulus = R << h
                digit = (x*x*inverse + modulus//2) % modulus - modulus//2
                expected, rem = divmod(x*x+q*digit,modulus)
                assert not rem and abs(expected)<q
                data = limbs(x)
                kernel(data,qdigits,inverse & 0xffffffff,h)
                assert all(d<radix for d in data[:4])
                actual = sum(d << (14*i) for i,d in enumerate(data[:4]))
                actual += ctypes.c_int32(data[4]).value << 56
                assert actual==expected,(bits,q,x,h,actual,expected)
                checked += 1
                signs[int(actual<0)] += 1
    return dict(bits=bits,checks=checked,negative=signs[1],moduli=len(moduli),
                shader_sha256=hashlib.sha256(src.read_bytes()).hexdigest())


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with tempfile.TemporaryDirectory() as tmp:
        print(json.dumps([run(bits,Path(tmp)) for bits in (69,70)],indent=2))
