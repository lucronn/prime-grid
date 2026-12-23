"""Generate the 44–61 bit CUDA trial sieve for seven new fixed-shift survivors."""
from hashlib import sha256
from math import prod
from pathlib import Path
import gzip
import json
import struct
import sys

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from screen import PROJECT, L, check, compare_old, digits, fixed

MASK_WIDTH = 640
CONTROL = (7, 113, 223, 449)


def survivors():
    metadata = json.loads((ROOT / "fixed.json").read_bytes())
    raw = gzip.decompress((ROOT / "fixed.u32le.gz").read_bytes())
    check(metadata["limit"] == 1 << 44 and metadata["trial_primes"] == 142214,
          "unexpected trial bound")
    check(sha256(raw).hexdigest() == metadata["ledger_sha256"], "ledger changed")
    check(sha256((ROOT / "pairs.cpp").read_bytes()).hexdigest() == metadata["source_sha256"],
          "44-bit sieve source changed")
    primes, rows = fixed()
    factors = struct.unpack(f"<{len(rows)}I", raw)
    overlap = compare_old(primes, rows, factors, metadata["limit"])
    cases = []
    for rank, (d, *indices) in enumerate(rows):
        if factors[rank] or rank in overlap:
            continue
        p = [primes[i] for i in indices]
        check(len(set(p)) == 4 and prod(p) == d and max(p) <= MASK_WIDTH, "invalid factors")
        b = d << 53
        cases.append(dict(rank=rank, B=b, D=d, primes=p, digits=digits(b),
                          completed_bits=44, checked=0, powers=0))
        if len(cases) == 7:
            break
    check([c["rank"] for c in cases] == [0, 1, 3, 4, 5, 6, 10], "survivors changed")
    check(all(cases[0][key] == value for key, value in metadata["leading"].items()
              if key != "index") and metadata["leading"]["index"] == cases[0]["rank"],
          "leading case differs")
    return cases


def build():
    cases = survivors()
    source = (PROJECT / "quartet_tf.cu").read_text()

    def replace(old, new):
        nonlocal source
        check(source.count(old) == 1, f"unexpected source near {old[:50]}")
        source = source.replace(old, new)

    replace("above 46 bits.", "above 44 bits.")
    replace("constexpr W lower = W(1)<<23;", "constexpr W lower = W(1)<<21;")
    # Slot zero remains the old positive control. Ledger index zero is a live target.
    entries = ["    {UINT32_MAX, " + ", ".join(map(str, CONTROL)) + "},"]
    for case in cases:
        values = [case["rank"], *case["primes"]]
        entries.append("    {" + ", ".join(map(str, values)) + "},")
    start = source.index("struct Candidate {")
    stop = source.index("constexpr U capacity", start)
    replace(source[start:stop], """struct Candidate {
    U rank, a, b, c, d;
    constexpr U odd() const { return a*b*c*d; }
};
constexpr Candidate targets[] = {
""" + "\n".join(entries) + "\n};\n")
    # The masks live in device global memory. Only the four-prime specs are constant.
    replace("__device__ U characters[capacity+1][2][512];",
            f"constexpr U mask_width = {MASK_WIDTH};\n"
            "__device__ U characters[capacity][4][mask_width];")
    replace("U masks[capacity+1][2][512]", "U masks[capacity][4][mask_width]")
    replace("require(p <= 512,", "require(p <= mask_width,")
    start = source.index("        fill(0,0,7);")
    stop = source.index("        check(cudaMemcpyToSymbol(specs", start)
    replace(source[start:stop], """        for (U i=0; i<capacity; ++i) {
            Candidate t = targets[i];
            fill(i,0,t.a);
            fill(i,1,t.b);
            fill(i,2,t.c);
            fill(i,3,t.d);
            lookup[i] = make_uint4(t.a,t.b,t.c,t.d);
        }
""")
    start = source.index("    return 0xaaaaaaaau ^ characters")
    stop = source.index("\n}", start)
    replace(source[start:stop], """    return 0xaaaaaaaau
        ^ characters[index][0][k%spec.x] ^ characters[index][1][k%spec.y]
        ^ characters[index][2][k%spec.z] ^ characters[index][3][k%spec.w];""")
    replace("odd = spec.z;", "odd = spec.x*spec.y*spec.z*spec.w;")
    return {"run.cu": source, "quartet_tf_power.cuh": (PROJECT / "quartet_tf_power.cuh").read_text()}, cases


def check_masks(cases):
    q = (14258339 << 23) + 1
    check(pow(prod(CONTROL) << 53, L, q) == q-1, "missing old control")
    # Compare masks to direct Jacobi signs across the 46-bit and 32-bit boundaries.
    for origin in (1 << 21, (1 << 23)-32, 1 << 23, 1 << 32, (1 << 38)-32):
        for case in cases:
            rejected = 0xaaaaaaaa
            for p in case["primes"]:
                for j in range(32):
                    q = ((origin % p + j) << 23) + 1
                    if pow(q, (p-1)//2, p) == p-1:
                        rejected ^= 1 << j
            for j in range(32):
                q = ((origin + j) << 23) + 1
                symbols = [pow(q, (p-1)//2, p) for p in case["primes"]]
                if 0 not in symbols:
                    negative = sum(x != 1 for x in symbols) % 2
                    check((rejected >> j) & 1 == negative ^ (j & 1), "mask mismatch")


if __name__ == "__main__":
    files, cases = build()
    check_masks(cases)
    print([(c["rank"], c["D"], c["digits"]) for c in cases])
    print({name: sha256(data.encode()).hexdigest() for name, data in files.items()})
