"""Bit-identical radix-2^32 arithmetic for the signed terminal octets."""

from argparse import ArgumentParser
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace


MODES = ("wide", "fused", "both")


def transform(layout, mode="both", *, unsigned=False, runtime=False):
    assert mode in MODES
    if runtime:
        assert mode in ("wide", "both")
        layout = _replace(layout, "    const S d = oriented::rounded_high(x,4);",
                          "    const S d = oriented::rounded_high(x,nq & 4);")
    if mode in ("wide", "both"):
        factor = "nq & 4" if runtime else "4"
        layout = _replace(layout, "    return S(U(x)+U((x+(1<<29))>>30)*U(nq));",
                          f"""    const S d = oriented::rounded_high(x,{factor});
    return S(U(x)+U(d)*U(nq));""")
    if mode in ("fused", "both"):
        layout = _replace(layout, """        const S z = oriented::finish(value,q);
        return z;""", """        // The correction times q has the same low word as value.
        const S correction = S(U(value)*(2u-U(q)));
        return S((value+I(correction)*nq)>>32);""")
        if unsigned:
            assert "using oriented::W;" in layout
            layout = _replace(layout, "return S((value+I(correction)*nq)>>32);",
                              "return S((W(value)+W(I(correction)*nq))>>32);")
    return layout


def addresses(layout):
    """Share each masked group base and leave only constant offsets within it."""
    for load, width in ((True, 4), (False, 8)):
        mask = "forward_mask(row)" if load else "inverse_mask(row)"
        access = f"data[pos+(i^{mask})*256]"
        body = f"x[i] = S({access});" if load else f"{access} = U(x[i]);"
        original = "    #pragma unroll\n    for (int i=0; i<16; ++i) "+body
        lines = []
        for j in range(0, 16, width):
            label = f"input{j}" if load else f"output{j}"
            kind = "const U*" if load else "U*"
            lines.append(f"    {kind} {label} = data+pos+({j}^{mask})*256;")
            for k in range(width):
                word = f"{label}[{k}*256]"
                statement = f"x[{j+k}] = S({word});" if load else f"{word} = U(x[{j+k}]);"
                lines.append("    "+statement)
        layout = _replace(layout, original, "\n".join(lines))
    return layout


def address_check():
    # The lane map is a permutation. Its entire range is below the stride.
    lanes = [(i & 215) | ((i & 8) << 2) | ((i & 32) >> 2) for i in range(256)]
    assert sorted(lanes) == list(range(256))
    count = damaged = 0
    for physical in range(512):
        row = 512+16*(physical % 32)+physical//32
        for width, mask in ((4, (row & 3)*4), (8, (row & 1)*8)):
            groups = set()
            for i in range(16):
                base = (i//width*width) ^ mask
                groups.add(base)
                assert base+i%width == (i ^ mask)
                # Grouping by eight on the load side or by sixteen on the
                # store side would mistakenly discard one mask bit.
                bad_base = (i//width*width) ^ (mask & ~width)
                damaged += bad_base+i%width != (i ^ mask)
                count += 1
            assert sorted(groups) == list(range(0, 16, width))
    assert count == 512*16*2 and damaged == count//2
    print("Global address groups, all lanes and corrupted indices", count, count*len(lanes), damaged)


def arithmetic():
    from gfn_skip_layers import FIELDS, K, R, half, layers

    rng = Random(131072)
    checks = folds = damaged = 0
    peaks = []
    for q in FIELDS:
        assert (q-1) % (1 << 19) == 0 and q*(2-q) % R == 1
        assert (-q & 4) == 4
        pre = layers(q, False)[-1]
        x = half.folded_bound(pre, q)
        z = (q*(R//2)+x*(q//2))//R
        # A wrapped term uses x*z. Count the symmetric ordered pairs.
        cap = max((k+1)*x*x+(7-k)*x*z for k in range(8))
        mac = cap+(R//2)*q
        raw = mac//R
        assert mac < 1 << 63 and raw == max(half.raw_bounds(q, x, 0xff))
        peaks.append((pre, x, z, cap, mac, raw))
        for limit in (pre, raw):
            assert limit < 3*K//2
            samples = [-limit, 0, limit]
            samples.extend(t+d for t in (-K//2, K//2) for d in (-1, 0, 1))
            samples.extend(rng.randint(-limit, limit) for _ in range(512))
            for value in samples:
                assert abs(value) <= limit
                old = half.half_fold(value, q)
                d = (4*value+R//2) >> 32
                assert half.signed(value-d*q) == old
                folds += 1

        # Force low-word carry, sign and exact midpoint boundaries including
        # correction = INT_MIN. A negated low-word correction differs there.
        totals = [-cap, cap, -R, -1, 0, 1, R]
        for corr in (-R//2, -R//2+1, -1, 0, 1, R//2-1):
            low = corr*q % R
            for top in (-cap//R+1, -1, 0, cap//R-1):
                totals.append(top*R+low)
        totals.extend(rng.randint(-cap, cap) for _ in range(1024))
        for value in totals:
            assert abs(value) <= cap
            corr = half.signed(value*(2-q))
            old = (value >> 32)-((corr*q) >> 32)
            fused = value+corr*(-q)
            assert abs(fused) <= mac and fused == old*R and abs(old) <= raw
            assert half.signed((fused % (R*R)) >> 32) == old
            wrong = (value+half.signed(value*(q-2))*q) >> 32
            assert (wrong != old) == (corr == -R//2)
            damaged += wrong != old
            checks += 1
        for bits in (0, 1, (1 << 63)-1, 1 << 63, (1 << 63)+(1 << 31), (1 << 64)-1):
            corr = half.signed(bits*(2-q))
            expected = half.signed((bits >> 32)-((corr*q) >> 32))
            assert half.signed(((bits-corr*q) % (R*R)) >> 32) == expected
    assert damaged >= 4*len(FIELDS)
    print("Input, folded, wrapped, partial, fused, raw maxima", *map(max, zip(*peaks, strict=True)))
    print("Fold, finish and detected midpoint damage checks", folds, checks, damaged)


def host(reference):
    """Exercise the exact generated C++ octets under undefined-behavior checks."""
    layout = (reference/"gfn_pair_transform.cuh").read_text()
    variants = {
        "original": layout,
        "wide": transform(layout, "wide"),
        "fused": transform(layout, "fused", unsigned=True),
        "signed_both": transform(layout),
        "both": transform(layout, unsigned=True),
        "dynamic": transform(layout, unsigned=True, runtime=True),
    }
    source = ['#include <gfn_oriented.cuh>', '#include <cstdio>', '#define PAIR_INLINE inline',
              'using namespace oriented;']
    for name, body in variants.items():
        begin = body.index("PAIR_INLINE S half_fold(")
        end = body.index("PAIR_INLINE S wide_fold(", begin)
        source.extend(["namespace "+name+" {", body[begin:end], "}"])
    calls = ", ".join(name+"::square8<Negative>" for name in variants)
    source.append(HOST.replace("OCTETS", calls))
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"octets"
        run(["clang++", "-std=c++17", "-O1", "-fsanitize=undefined", "-fno-sanitize-recover=all",
             "-I", str(reference), "-x", "c++", "-", "-o", str(binary)],
            input="\n".join(source), text=True, check=True)
        run([str(binary)], check=True)


HOST = r"""
template<bool Negative>
int check(const S* inputs, Root w, S q) {
    using Square = void(*)(S*, Root, S, S);
    Square squares[] = {OCTETS};
    S expected[8];
    int count = 0;
    for (Square fn : squares) {
        S x[8];
        for (int i=0; i<8; ++i) x[i] = inputs[i];
        fn(x,w,q,-q);
        for (int i=0; i<8; ++i) {
            if (fn == squares[0]) expected[i] = x[i];
            else if (x[i] != expected[i]) return -1;
            else ++count;
        }
    }
    return count;
}

int main() {
    constexpr S cap = 1408639919;
    constexpr S edge[] = {-cap, -(1<<29)-1, -(1<<29), -1, 0, (1<<29)-1, 1<<29, cap};
    U state = 131072;
    auto next = [&]() { return state = state*1664525u+1013904223u; };
    int count = 0;
    for (U q : primes) {
        for (int j=0; j<1024; ++j) {
            S x[8];
            for (int i=0; i<8; ++i)
                x[i] = j<8 ? edge[(i+j)&7] : S(I(next()%(2u*cap+1))-cap);
            const Root root = encode(next()%q,q);
            const int a = check<false>(x,root,q);
            const int b = check<true>(x,root,q);
            if (a != 40 || b != 40) return 1;
            count += a+b;
        }
    }
    std::printf("Exact generated C++ signed output checks %d\n", count);
}
"""


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--host", type=Path, help="directory containing a reference woven build")
    args = cli.parse_args()
    arithmetic()
    address_check()
    if args.host:
        host(args.host)
