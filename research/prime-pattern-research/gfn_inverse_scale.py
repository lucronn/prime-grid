"""Test raw final inverse outputs and two CRT weight rows on the signed GFN grid."""

from fractions import Fraction
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_pair_envelope as envelope
import gfn_rounded as rounded
from gfn_disjoint_grid import RANKS
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_pair_envelope import FIELDS, N, R, center
from gfn_shift_four import ENDS


paired = rounded.paired
CASES = ((4, ENDS[6]), (1, RANKS[0]))


def fourth_root(q):
    # Same least non-residue as root_of_order(N,q), raised to (q-1)/4.
    for base in range(2, q):
        root = pow(base, (q-1)//4, q)
        if root*root % q == q-1:
            return root
    raise ValueError("missing fourth root")


def scales():
    weights = envelope.SignedCarry(envelope.SMALL, 1).weights
    second = [center(-fourth_root(q)*w, q) for w, q in zip(weights, FIELDS, strict=True)]
    return weights, second


def bounds():
    envelope.word_bounds()
    for half, weights in enumerate(scales()):
        # All eleven inputs to a lift have the same half. The preceding
        # slope and quotient may come from the other half at either seam.
        limits = [(2*q*R+7*q*abs(w))//(4*R) for q, w in zip(FIELDS, weights, strict=True)]
        total = sum(Fraction(t, q) for t, q in zip(limits, FIELDS, strict=True))
        assert total < 7 and sum(limits)+7 <= 8_093_105_671
        assert 6*max(limits)**2 < 1 << 63
        assert max(limits)+max(max(FIELDS)//2, envelope.UNIT//2+1) < R//2
        for q, t in zip(FIELDS, limits, strict=True):
            # Apply the previous worst quotient on both sides of a seam.
            value = t*(q//2)+1_766_268_217*(1+q//2)
            assert value < min(1 << 63, R//2*q)
        print("Half, mass, normalized bound, max weight product", half,
              sum(limits)+7, float(total), max(limits))


def layout():
    source = rounded.layout()
    return _replace(source, "                    if (direct) {", """                    if constexpr (Base==1) {
                        static_assert(Levels==1);
                        const S sum = a+b;
                        b = a-b;
                        a = sum;
                    } else if (direct) {""")


def carry_source(source):
    rows = []
    for weights in scales():
        rows.append(initializer(initializer([w, f"{w*(2-q)%R}u"])
                                for w, q in zip(weights, FIELDS, strict=True)))
    table = """struct alignas(8) RecoveryWeight { S value; U folded; };
#if defined(__CUDA_ARCH__)
static __device__ __constant__ const RecoveryWeight recovery[2][fields] =
#else
static constexpr RecoveryWeight recovery[2][fields] =
#endif
"""+initializer(rows)+";\n\n"
    source = _replace(source, "struct Slope {", table+"struct Slope {")
    source = _replace(source, "// Its canonical range and centered weight bound the result by 3q/4.",
                      "// The top inverse emits raw signed values with magnitude below 7q/4.")
    return _replace(source,
                    "        x.t[j] = recover(src[j*n+i],p.weights[j],p.folded[j],p.q[j]);",
                    """        const RecoveryWeight w = recovery[i/(size/2)][j];
        x.t[j] = recover(src[j*n+i],w.value,w.folded,p.q[j]);""")


def host_source():
    source = rounded.host_source()
    start = source.index("        for (int i=0; i<size; ++i) {", source.index("replay(work.data(),w);"))
    end = source.index("        if (field == 0)", start)
    return source[:start]+r"""        const U root = dither_ntt::detail::root_of_order(size,q);
        const W inverse = dither_ntt::detail::power(root,3*size/4,q);
        int omitted = 0, reversed = 0, enlarged = 0;
        for (int i=0; i<size; ++i) {
            const int64_t result = S(work[i]);
            assert(-7LL*q < 4*result && 4*result < 7LL*q);
            enlarged += result < -int64_t(q) || result > q;
            const W raw = (result+2LL*q)%q;
            const W expected = scale*source[i]%q;
            const W adjusted = i<length ? raw : raw*inverse%q;
            assert(adjusted==expected);
            omitted += raw!=expected;
            reversed += i>=length && raw*(q-inverse)%q!=expected;
        }
        assert(omitted>0 && reversed>0 && enlarged>0);
        std::cout << "Field " << field << " omitted, reversed, enlarged "
                  << omitted << " " << reversed << " " << enlarged << '\n';
"""+source[end:]


def instruction_count(folder, flags):
    counts = {}
    for name, ops in paired.kernels(folder, paired.ARITHMETIC, *flags):
        if "pair_transform" in name:
            assert ops["bar.sync"] == (8 if "middle" in name else 4)
            counts[name] = sum(ops.values())*11*(N//16)
        elif "dither_carry" in name:
            assert ops["bar.sync"] == 2
            multiplier = next(a for a in (1, 3) if f"Li{a}E" in name)
            counts[multiplier] = sum(ops.values())*((N+253)//254)*256
            print("Carry, virtual ops, constant loads", multiplier, sum(ops.values()),
                  {key: value for key, value in ops.items() if "ld.const" in key})
    assert len(counts) == 5 and 1 in counts and 3 in counts
    transform = sum(v for k, v in counts.items() if isinstance(k, str))
    return [transform+counts[multiplier] for multiplier in (1, 3)]


def check(folder):
    (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
    layout_path = folder/rounded.LAYOUT
    layout_path.write_text(layout())
    host = folder/paired.TRANSFORM.name
    host.write_text(host_source())
    compiler = [*paired.COMPILER, "-I", folder, "-I", rounded.ROOT]
    run([*compiler, host, "-o", folder/"square"], check=True, timeout=40)
    run([folder/"square"], check=True, timeout=60)
    obj = folder/"layout.o"
    run([*compiler, "-DDITHER_COMBINED", "-c", host, "-o", obj], check=True, timeout=40)
    connected = folder/paired.CONNECTED.name
    connected.write_text(paired.CONNECTED.read_text())
    (folder/"cuda_runtime.h").write_text(paired.RUNTIME+paired.EXTRA)
    for shift, d in CASES:
        flags = [f"-DPACKED_D={d}ULL", f"-DGFN_BASE_SHIFT={shift}"]
        rounded.stage_grid(folder, d, shift)
        layout_path.write_text(rounded.layout())
        reference = instruction_count(folder, flags)
        layout_path.write_text(layout())
        carry = folder/paired.carry.KERNEL
        carry.write_text(carry_source(carry.read_text()))
        run([*compiler, *flags, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             connected, obj, "-lgmpxx", "-lgmp", "-o", folder/"connected"],
            check=True, timeout=40)
        run([folder/"connected"], check=True, timeout=60)
        revised = instruction_count(folder, flags)
        for a, old, new in zip((1, 3), reference, revised, strict=True):
            print("Shift, multiplier, prior, revised, virtual reduction %", shift,
                  a, old, new, 100*(1-new/old))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all arithmetic and corruption checks")
    bounds()
    with TemporaryDirectory() as temp:
        check(Path(temp))
