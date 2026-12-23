"""Audit all three unsigned limbs of the opt-in 85-bit Euler gate."""

from hashlib import sha256
from pathlib import Path
from random import Random
from struct import iter_unpack, pack
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gmpy2 import powmod

from gfn_discovery_grid_t4 import arithmetic


HEADER = Path(__file__).with_suffix(".cuh")
LOW, HIGH = 1 << 60, 1 << 61
B = 1 << 30
R = B**3
SIZE = 8192
SEED = 202612239041
REFERENCE = "5e7d999e079bad3bdba1bfbaddde40ee414248d0e9cff90b1e2e51afc59912c1"

DRIVER = r"""
#include <cassert>
#include <cstdio>
#define __device__
#define __forceinline__ inline
#include "gfn_family_four_gate90.cuh"

using namespace four_gate90;
static_assert(sizeof(Limbs)==12);

template<class T>
T read() {
    T v;
    assert(std::fread(&v,sizeof(v),1,stdin)==1);
    return v;
}

template<class T>
void write(const T& v) {
    assert(std::fwrite(&v,sizeof(v),1,stdout)==1);
}

int main() {
    for (U n=read<U>(); n; --n) {
        const W t = read<W>();
        assert(t >= (W(1)<<60) && t < (W(1)<<61));
        const Limbs z = inverse_power(t);
        write(z);
        write(U(passes(t)));
    }
    for (U n=read<U>(); n; --n) {
        const Limbs x = read<Limbs>();
        const Limbs q = read<Limbs>();
        const U bit = read<U>();
        write(square(x,q,bit));
    }
    for (U n=read<U>(); n; --n) {
        const W t = read<W>();
        const Limbs z = read<Limbs>();
        write(U(is_one(t,z)));
    }
    assert(std::getchar()==EOF);
}
"""


def limbs(value):
    assert 0 <= value < R
    return value % B, value//B % B, value//(B*B)


def join(a, b, c):
    assert max(a,b,c) < B
    return a+B*(b+B*c)


def positions():
    cases = [*range(LOW, LOW+SIZE), *range(HIGH-SIZE, HIGH)]
    cases.extend(Random(SEED).sample(range(LOW+SIZE, HIGH-SIZE), SIZE))
    assert len(set(cases)) == 3*SIZE
    return cases


def reductions(cases):
    """Whole-word Montgomery steps plus an independent unsigned column audit."""
    assert 9*B*B + 10*B < 1 << 64
    inputs = bytearray()
    expected = []
    peak = 0

    def step(x, bit):
        nonlocal peak
        assert 0 <= x < 2*q
        inputs.extend(pack("<7I", *limbs(x), *limbs(q), bit))
        product = x*x << bit
        correction = (product*negative_inverse) % R
        y, rem = divmod(product+correction*q, R)
        assert rem == 0 and 4*y < 5*q
        columns = [0]*5
        for i, (a, m) in enumerate(zip(limbs(x), limbs(correction), strict=True)):
            for j, (b, p) in enumerate(zip(limbs(x), limbs(q), strict=True)):
                columns[i+j] += (a*b << bit)+m*p
        carry = 0
        for i, column in enumerate(columns):
            total = column+carry
            peak = max(peak, total)
            assert total < 9*B*B+10*B
            carry, digit = divmod(total, B)
            assert carry < 10*B and (i >= 3 or digit == 0)
        expected.append(y)
        return y

    for t in cases:
        q = (t << 24)+1
        negative_inverse = -pow(q, -1, R)
        prefix = -(-t // (1 << 55))
        x = R >> prefix
        for i in reversed(range(55)):
            x = step(x, (-t >> i)&1)
        for _ in range(23):
            x = step(x, 0)
        assert x % q == R*powmod(2, -(t << 23), q) % q
        for x in (0, 1, q-1, q, 2*q-1):
            for bit in (0, 1):
                step(x, bit)
    print("Intermediate and boundary squares, peak column with carry", len(expected), peak)
    return inputs, expected


def comparator(cases):
    inputs = bytearray()
    answers = []
    for t in cases:
        q = (t << 24)+1
        one = R % q
        # Two valid lazy representatives. Corrupt a low bit, a high bit that
        # preserves the low 64 bits, or the expected power of two itself.
        for z in (one, one+q, one^1, one^(1 << 64), (R+(1 << 88)) % q):
            assert 0 <= z < 2*q
            inputs.extend(pack("<Q3I", t, *limbs(z)))
            answers.append(z % q == one)
        assert answers[-5:] == [True, True, False, False, False]
    return inputs, answers


def verify(binary):
    cases = positions()
    sample = [*cases[::128], HIGH-1]
    requests, expected = reductions(sample)
    controls, answers = comparator(sample)
    payload = b"".join((pack("<I", len(cases)), pack(f"<{len(cases)}Q", *cases),
                        pack("<I", len(expected)), requests, pack("<I", len(answers)), controls))
    output = run([binary], input=payload, stdout=PIPE, check=True, timeout=20).stdout
    stop = 16*len(cases)
    passes = [0, 0, 0]
    for i, (t, record) in enumerate(zip(cases, iter_unpack("<4I", output[:stop]), strict=True)):
        q = 1+(t << 24)
        z = join(*record[:3])
        assert 4*z < 5*q and z % q == R*powmod(2, -(t << 23), q) % q
        assert record[3] == (powmod(2, t << 23, q) == 1)
        passes[i//SIZE] += record[3]
    end = stop+12*len(expected)
    assert [join(*row) for row in iter_unpack("<3I", output[stop:end])] == expected
    assert [v for v, in iter_unpack("<I", output[end:])] == answers
    assert sha256(output[:stop]).hexdigest() == REFERENCE
    print("GMP comparisons, passes low/high/random, comparator groups", len(cases), passes, len(sample))
    print("Ordered residue/pass and complete response SHA-256",
          sha256(output[:stop]).hexdigest(), sha256(output).hexdigest())


def main():
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/"gfn_progression.cuh").write_text(arithmetic()["gfn_progression.cuh"])
        (folder/HEADER.name).write_text(HEADER.read_text())
        (folder/"check.cpp").write_text(DRIVER)
        binary = folder/"check"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "check.cpp", "-o", binary],
            cwd=folder, check=True, timeout=20)
        verify(binary)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
