"""Host replay of packed_carry.cuh using the exact Python carry as reference."""
from array import array
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from random import Random
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import packed

HEIGHT = 256  # Two full blocks and a partial block at 125 effective rows.
RADIX = packed.RADICES[0]
BOUND = packed.bound(RADIX, packed.M)
QS = [q for q, _, _ in packed.FIELDS]
HEADER = HERE/"packed_carry.cuh"
HOST = r"""
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#define __device__
#define __forceinline__ inline
uint32_t __umulhi(uint32_t a, uint32_t b) {return uint32_t((uint64_t(a)*b)>>32);}
#include "packed_carry.cuh"

using namespace phi10_carry;
constexpr U n = 4*HEIGHT;
U src[6*n], dst[6*n];

template<U multiplier> void run() {
    bool written[HEIGHT] = {};
    for (U base=0; base<HEIGHT; base+=threads-3) {
        Shared shared;
        Digit digits[threads][4];
        for (U lane=0; lane<threads; ++lane)
            load<multiplier,HEIGHT>(src,(base+lane-3)&(HEIGHT-1),lane,shared,digits[lane]);
        for (U lane=2; lane<threads; ++lane)
            center((base+lane-3)&(HEIGHT-1),lane,shared,digits[lane]);
        for (U lane=3; lane<threads && base+lane-3<HEIGHT; ++lane) {
            U r = base+lane-3;
            if (written[r]) abort();
            written[r] = true;
            store<HEIGHT>(dst,r,lane,shared,digits[lane]);
        }
    }
    for (bool seen : written) if (!seen) abort();
    if (fwrite(dst, sizeof(U), 6*n, stdout)!=6*n) abort();
}

int main() {
    while (fread(src, sizeof(U), 6*n, stdin)==6*n) {
        run<1>();
        run<11>();
    }
    return ferror(stdin) ? 1 : 0;
}
"""


def cases():
    # Force repeated cuts and ties including zero, the half radix, and
    # the partial block. All digits here have zero incoming split for 1.
    h = RADIX//2
    values = (-h, -h+1, -h//2, -1, 0, 1, h//2, h-1)
    rows = list(product(values, repeat=4))
    for start in range(0, len(rows), HEIGHT):
        yield [v for column in zip(*rows[start:start+HEIGHT]) for v in column]
    edges = [0, 1, h, RADIX, RADIX*h, RADIX**2, BOUND]
    stress = [sign*(v-d) for v in edges for sign in (-1, 1)
              for d in (-1, 0, 1) if v-d <= BOUND]
    for direction in (1, -1):
        y = [direction*BOUND]*(4*HEIGHT)
        yield y
        # Every column's last two coefficients feed a cyclotomic wrap.
        for row in (0, 1, 122, 123, 124, 125, 126, 249, 250, 254, 255):
            for j in range(4):
                y[row+j*HEIGHT] = direction*stress[(row*4+j) % len(stress)]
        yield y
    rng = Random(1531)
    for _ in range(16):
        yield [rng.choice(stress) if rng.randrange(4) == 0 else rng.randint(-BOUND, BOUND)
               for _ in range(4*HEIGHT)]


def evaluate():
    raw, expected = array("I"), array("I")
    for y in cases():
        for q in QS:
            scale = 5*pow(128, -1, q) % q
            raw.extend(v*scale % q for v in y)
        for a in (1, 11):
            x = packed.carry(y, RADIX, a)
            for q in QS:
                expected.extend(v % q for v in x)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"carry"
        subprocess.run(["clang++", "-std=c++17", "-O2", "-fsanitize=undefined",
                        "-fno-sanitize-recover=all", "-I", HERE, f"-DHEIGHT={HEIGHT}",
                        "-x", "c++", "-", "-o", exe], input=HOST.encode(), check=True, timeout=12)
        out = subprocess.run([exe], input=raw.tobytes(), stdout=subprocess.PIPE,
                             check=True, timeout=5).stdout
    actual = array("I", out)
    packed.check(len(actual) == len(expected), "short host output")
    if actual != expected:
        i = next(i for i, (a,b) in enumerate(zip(actual, expected)) if a != b)
        case, idx = divmod(i, 2*6*4*HEIGHT)
        mult, idx = divmod(idx, 6*4*HEIGHT)
        field, pos = divmod(idx, 4*HEIGHT)
        raise ValueError((case, (1, 11)[mult], field, pos, actual[i], expected[i]))
    return dict(radix=RADIX, height=HEIGHT, multipliers=[1, 11],
                batches=len(raw)//(6*4*HEIGHT), compared_words=len(expected),
                header_sha256=sha256(HEADER.read_bytes()).hexdigest(),
                output_sha256=sha256(out).hexdigest())


if __name__ == "__main__":
    packed.check(sys.argv[1:] in ([], ["--record"]), "usage: check_carry.py [--record]")
    result = evaluate()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as dest:
            json.dump(result, dest, indent=2)
            dest.write("\n")
    packed.check(result == json.loads(path.read_bytes()), "carry control changed")
    print(result)
