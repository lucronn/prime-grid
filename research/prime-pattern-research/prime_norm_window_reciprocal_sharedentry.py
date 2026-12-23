"""Check one-read three-field entry groups against independent radix-two DFTs."""

from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from prime_norm_window_reciprocal_slabcheck import PREAMBLE, translated_source
from prime_norm_window_reciprocal_sixteenpass import FIELDS, LIVE, N, R, W, primitive


def shared_body():
    body = Path(__file__).with_suffix(".metal").read_text()
    body = re.sub(r"\s*\[\[.*?\]\]", "", body)
    body = re.sub(r"device uint \*(slab[012]?)\b", r"Buffer<uint>& \1", body)
    body = body.replace("device const long *digits", "Digits& digits")
    body = body.replace("threadgroup uint scratch[", "static uint scratch[")
    body = body.replace("threadgroup_barrier(mem_flags::mem_threadgroup);",
                        "co_await std::suspend_always{};")
    body = body.replace("kernel void", "Lane")
    body = re.sub(r"inline void (sharedFinish|sharedField)\b", r"Lane \1", body)
    calls = r"(?:slabBinary<.*?>|sharedFinish|field[012]::sharedField)"
    return re.sub(rf"(?m)^ +({calls}\(.*?\));$",
                  r"    for (Lane nested = \1; nested.step();) co_await std::suspend_always{};", body)


INPUT = r"""
template<class T, class V> T as_type(V x) { return __builtin_bit_cast(T, x); }
struct Digits {
    Buffer<long> row;
    uint reads[8*2048] = {};
    long operator[](uint i) {
        long value = row[i];
        assert(++reads[8*(i/4096)+i%8] == 1);
        return value;
    }
};
"""


REFERENCE = r"""
// Ordinary residues, bit-reversed input, and twelve radix-two stages.
void compare(const Digits& digits, const Buffer<uint>& slab, uint p, uint omega) {
    uint rho = power(omega, 4096, p);
    uint invR = power(1ul << 32, p-2, p);
    for (uint b = 0; b < 8; ++b) {
        ulong a[4096];
        for (uint i = 0; i < 4096; ++i) {
            uint rev = 0;
            for (uint bit = 0; bit < 12; ++bit) rev = 2*rev + ((i >> bit)&1);
            long d = digits.row.data[i*8+b];
            a[rev] = (d%p+p)%p;
        }
        for (uint length = 2; length <= 4096; length *= 2) {
            uint root = power(rho, 4096/length, p);
            for (uint i = 0; i < 4096; i += length) {
                ulong phase = 1;
                for (uint j = i; j < i+length/2; ++j) {
                    ulong x = a[j], y = a[j+length/2]*phase%p;
                    a[j] = (x+y)%p;
                    a[j+length/2] = (x+p-y)%p;
                    phase = phase*root%p;
                }
            }
        }
        for (uint u = 0; u < 4096; ++u) assert(slab.data[u*8+b] == a[u]*invR%p);
    }
}

int main() {
    uint table[3][4096];
    for (uint f = 0; f < 3; ++f) {
        ulong p = primes[f], rho = power(omegas[f], 4096, p), v = (1ul << 32)%p;
        for (uint i = 0; i < 4096; ++i) {
            table[f][i] = v;
            v = v*rho%p;
        }
    }
    uint reads = 0, outputs = 0;
    ulong seed = 7;
    for (uint group : {0u, 277u, 278u, 279u, 511u}) {
        Digits digits{{Row, group, 4096, live}};
        Buffer<uint> x{Width, group, 4096, 1u << 24};
        Buffer<uint> y{Width, group, 4096, 1u << 24};
        Buffer<uint> z{Width, group, 4096, 1u << 24};
        long edges[] = {-(1l << 40), (1l << 40)-1, -(1l << 32), 1l << 32, -1, 0, 1, -129};
        for (uint i = 0; i < 2048*8; ++i) {
            uint pos = (i/8)*4096+group*8+i%8;
            if (pos >= live) break;
            seed = seed*6364136223846793005ul+1;
            long digit = long(seed >> 23)-(1l << 40);
            digits.row.data[i] = i < 8 ? edges[i] : digit;
        }
        dispatch([&](uint tid) {
            return sharedEnter(digits, x, y, z, table[0], table[1], table[2], group, tid);
        });
        for (uint i = 0; i < 2048*8; ++i) {
            uint pos = (i/8)*4096+group*8+i%8;
            assert(digits.reads[i] == uint(pos < live));
            reads += digits.reads[i];
        }
        compare(digits, x, primes[0], omegas[0]);
        compare(digits, y, primes[1], omegas[1]);
        compare(digits, z, primes[2], omegas[2]);
        outputs += 3*8*4096;
    }
    printf("single reads %u, DFT outputs %u\n", reads, outputs);
}
"""


def cpu_source():
    assert N == W**2 == 1 << 24
    prefix = PREAMBLE.split("#define SCALAR_PRIME")[0]
    prefix = prefix.replace("1024", "512").replace("1023-i", "511-i")
    flags = ("SIXTEEN", "MATCHED_CENTER", "PRUNE_PHASE", "PRUNE_OCTET")
    code = [prefix, INPUT, *(f"#define {name} 1" for name in flags)]
    scalar = translated_source().split("Lane slabEnter")[0]
    helpers, kernel = shared_body().split("Lane sharedEnter")
    roots = [primitive(p) for p in FIELDS]
    for i, (p, root) in enumerate(zip(FIELDS, roots)):
        w = pow(root, N//8, p)
        alpha = (w+w**3)*(R//2) % p
        beta = (w-w**3)*(R//2) % p
        code.extend([f"namespace field{i} {{", f"#define SCALAR_PRIME {p}u",
                     f"#define PRUNE_ALPHA {alpha}u", f"#define PRUNE_BETA {beta}u",
                     scalar, helpers, "#undef SCALAR_PRIME", "#undef PRUNE_ALPHA",
                     "#undef PRUNE_BETA", "}"])
    code.extend(["Lane sharedEnter"+kernel, f"const uint live = {LIVE};"])
    for name, values in (("primes", FIELDS), ("omegas", roots)):
        code.append("const uint "+name+"[] = {"+", ".join(f"{x}u" for x in values)+"};")
    return "\n".join([*code, REFERENCE])


if __name__ == "__main__":
    with TemporaryDirectory() as temp:
        exe = str(Path(temp)/"sharedentry")
        run(["clang++", "-std=c++20", "-O0", "-x", "c++", "-", "-o", exe],
            text=True, input=cpu_source(), check=True)
        run([exe], check=True)
