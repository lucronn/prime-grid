"""Carry signed differences across adjacent wide Shoup butterflies inside a tile."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_family_four_repack_tiles as tiles
from gfn_five_sources import _replace
from structure import progression_primes


PAIRS = r"""
// All operations on register words are unsigned. For an encoded difference
// -q < v < q, min(v,v+q) in unsigned order gives the representative in [0,q).
// reduce(v,-q) computes that minimum, using the already prepared negative q.
template<bool SignedInput, bool SignedOutput>
PAIR_INLINE void forward_sign(U& a, U& b, uint2 w, U q, U negative_q) {
    using dither_transform::detail::reduce;
    const U x = reduce(a,SignedInput ? negative_q : q);
    const U y = reduce(fused_times(b,w,negative_q),q);
    a = x+y;
    b = SignedOutput ? x-y : x+q-y;
}

// A negative weighted child supplies the canonical residue of -x or -y.
// Add the two words for the Shoup argument and subtract to obtain the
// unweighted sum. Reversing which child is negative reverses the root sign.
template<bool SignedInput, bool SignedOutput, bool NegateProduct>
PAIR_INLINE void inverse_sign(U& a, U& b, uint2 w, U q, U negative_q) {
    using dither_transform::detail::reduce;
    const U x = reduce(a,SignedInput ? negative_q : q);
    const U y = reduce(b,SignedInput ? negative_q : q);
    if constexpr (SignedOutput) {
        a = NegateProduct ? x-y : y-x;
        b = fused_times(x+y,w,negative_q);
    } else {
        a = x+y;
        b = fused_times(NegateProduct ? x+q-y : y+q-x,w,negative_q);
    }
}
"""


def inverse_requests(levels):
    """Propagate desired signs from the last inverse layer towards the leaves."""
    negate = set()
    for depth in range(1, levels-1):
        half = 8 >> depth
        for group in range(1 << depth):
            # The second half of each child group contains weighted results.
            for lane in range(half//2, half):
                left = 2*group*half + lane
                right = left + half
                child = right if (depth, right) in negate else left
                negate.add((depth+1, child))
    return negate


def schedule(original, inverse, levels, *, damaged=False):
    """Specialize each pair at generation time, retaining the original table loads."""
    name = "damaged" if damaged else "signs"
    source = _replace(original, "void fused_", f"void {name}_")
    negate = inverse_requests(levels) if inverse else set()
    signed = set()
    savings = 0
    for step in range(levels):
        depth = levels-1-step if inverse else step
        half = 8 >> depth
        outgoing = set()
        for group in range(1 << depth):
            slot = (1 << depth) + group
            for lane in range(half):
                left = 2*group*half + lane
                right = left + half
                if inverse:
                    assert (left in signed) == (right in signed)
                    emit = 0 < depth < levels-1 and lane >= half//2
                    flip = (depth, right) in negate
                    if emit:
                        assert ((depth+1, left) in negate) != flip
                        assert ((depth+1, right) in negate) == flip
                        outgoing.add(left)
                    if damaged and step == 0:
                        flip = False  # Omit the requested child sign.
                    call = "inverse_sign"
                    flags = (left in signed, emit, flip)
                else:
                    # Only an unweighted input may carry a signed difference.
                    assert right not in signed
                    emit = step+1 < levels and lane < half//2
                    if emit:
                        outgoing.add(right)
                    call = "forward_sign"
                    flags = (left in signed and not damaged, emit)
                savings += int(emit)
                template = ",".join(str(flag).lower() for flag in flags)
                args = f"(x[{left}],x[{right}],w{slot},q,negative_q);"
                old = f"fused_pair<{str(inverse).lower()}>" + args
                source = _replace(source, old, f"{call}<{template}>" + args)
        signed = outgoing
    assert not signed and "fused_pair<" not in source
    assert savings == 4*max(0, levels-1-int(inverse))
    return source


def source(*, faults=False):
    """Generate the reference and proposed tiles from the same unrolled accesses."""
    parts = [PAIRS]
    for original in tiles.wide_tiles():
        if "void fused_" not in original:
            continue
        _, direction, count = original.split("void ")[1].split("(")[0].split("_")
        inverse, levels = bool(int(direction)), int(count)
        parts.extend((original, schedule(original, inverse, levels)))
        if faults and levels == 4:
            parts.append(schedule(original, inverse, levels, damaged=True))
    return "\n".join(parts)


FAULT_CHECK = r"""
                    if (levels==4) {
                        Words damaged;
                        const auto bad = inverse ? damaged_1_4 : damaged_0_4;
                        bad(damaged.data(),x.data(),table[inverse],q);
                        for (int i=0; i<16; ++i)
                            errors[inverse] += damaged[i]%q!=expected[inverse][i];
                    }
"""


def check(folder):
    """Reuse the polynomial, round-trip, quotient and root-sign oracles under UBSan."""
    fields = progression_primes(1 << 18, (1 << 31)-1)[-21:]
    assert len(fields) == 21 and min(fields) > 1 << 30
    tables = []
    for variant in ("fused", "signs"):
        names = []
        for inv in (0, 1):
            group = [f"{variant}_{inv}_{depth}" for depth in range(1, 5)]
            names.append("{" + ",".join(group) + "}")
        tables.append("{" + ",".join(names) + "}")
    harness = _replace(tiles.CHECKS, "TILES", "{" + ",".join(tables) + "}")
    harness = _replace(harness, "FIELDS", "{" + ",".join(map(str, fields)) + "}")
    harness = _replace(harness, "int main() {", "int main() {\n    int errors[2]{};")
    skip = "if (sample<8) continue;"
    harness = _replace(harness, skip, skip + FAULT_CHECK)
    harness = _replace(harness, "    assert(checked[0]", r"""
    assert(errors[0]>0 && errors[1]>0);
    std::printf("Signed input and inverted child mismatches %d %d\n",errors[0],errors[1]);
    assert(checked[0]""")
    binary = folder / "repack_signs"
    run(["clang++", "-std=c++17", "-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all",
         "-I", tiles.ROOT, "-x", "c++", "-", "-o", binary],
        input=tiles.HOST + tiles.FUSED + source(faults=True) + harness,
        text=True, check=True, timeout=30)
    run([binary], check=True, timeout=15)


def counts(folder):
    """Return measured SM75 PTX sites (arithmetic including preparation, low, high)."""
    rows = tiles.compile_tiles(folder, source())
    result = {}
    for inverse in (0, 1):
        for levels in range(1, 5):
            original = rows["fused", inverse, levels]
            proposed = rows["signs", inverse, levels]
            assert proposed[1:] == original[1:]
            assert original[0]-proposed[0] == 4*max(0, levels-1-inverse)
            result[inverse, levels] = proposed[:3]
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    with TemporaryDirectory() as temporary:
        directory = Path(temporary)
        check(directory)
        results = counts(directory)
        print("Levels 1 to 4, arithmetic including prep, low and high products")
        for direction in (0, 1):
            print("inverse" if direction else "forward",
                  *(results[direction, level] for level in range(1, 5)))
