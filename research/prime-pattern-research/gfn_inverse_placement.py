"""Count moving both signed CRT recoveries from the carry into the last inverse."""

from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_inverse_scale as inv
from gfn_inverse_scale import paired, rounded, _replace


def early_layout():
    # Use two of the ten unused entries between the first inverse section and the next.
    source = inv.layout()
    pairs = []
    for q, lower, upper in zip(inv.FIELDS, *inv.scales(), strict=True):
        pairs.append(f"        case {q}u: low = {lower}; high = {upper}; break;")
    source = _replace(source, "    for (int i=0; i<10*deep; ++i) {", """    static_assert(inverse_start(32)-length>=8);
    S low, high;
    switch (q) {
"""+"\n".join(pairs)+"""
        default: throw std::invalid_argument("unknown recovery field");
    }
    bank->inverse[6] = {low,S(U(low)*(2u-q))};
    bank->inverse[7] = {high,S(U(high)*(2u-q))};
    for (int i=0; i<10*deep; ++i) {""")
    source = _replace(source, "// For a run beginning", """PAIR_INLINE S recover_value(S x, Root weight, S q) {
    const S correction = S(U(x)*U(weight.quotient));
    return oriented::high(x,weight.value)-oriented::high(correction,q);
}

// For a run beginning""")
    return _replace(source, """                        const S sum = a+b;
                        b = a-b;
                        a = sum;""", """                        const S sum = a+b;
                        b = recover_value(a-b,table->inverse[7],q);
                        a = recover_value(sum,table->inverse[6],q);""")


def early_carry(source):
    return _replace(source, "        x.t[j] = recover(src[j*n+i],p.weights[j],p.folded[j],p.q[j]);",
                    "        x.t[j] = S(src[j*n+i]);")


def compare(folder):
    shift, d = inv.CASES[0]
    flags = [f"-DPACKED_D={d}ULL", f"-DGFN_BASE_SHIFT={shift}"]
    (folder/"cuda_runtime.h").write_text(paired.RUNTIME+paired.EXTRA)
    (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
    rounded.stage_grid(folder, d, shift)
    kernel = folder/paired.carry.KERNEL
    original = kernel.read_text()
    for label, layout, carry in (("carry", inv.layout(), inv.carry_source(original)),
                                 ("inverse", early_layout(), early_carry(original))):
        (folder/rounded.LAYOUT).write_text(layout)
        kernel.write_text(carry)
        print(label, "full counts", inv.instruction_count(folder, flags))
        for name, ops in paired.kernels(folder, paired.ARITHMETIC, *flags):
            if "pair_transform" in name or "dither_carry" in name:
                loads = {k: v for k, v in ops.items() if k.startswith(("ld.global", "ld.const"))}
                print(name.split("EEE")[0], sum(ops.values()), loads)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all count checks")
    with TemporaryDirectory() as temporary:
        compare(Path(temporary))
