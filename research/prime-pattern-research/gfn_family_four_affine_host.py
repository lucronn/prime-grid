"""Compile both table-free screens offline and replay the full affine join."""

from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_family_four_filter_model as model
from gfn_family_four_filter_model import wave
from gfn_five_sources import _replace
from gfn_fourth_codegen import audit


SEEDS = {
    "affine": """    const U byte = 0x54834231u >> (8*(c>>4));
    const U slope = 2*(c&15u)+1;
    const U a = (2*slope*byte)&31u, b = (2*slope*(byte>>4))&31u;
    const U seed = 1u | (1u<<slope) | (1u<<a) | (1u<<b);""",
    "progression": """    const U x = c&7u, y = c>>3;
    const U seed = 1u | (0x1000000u<<x) | (2u<<(2*y)) | (4u<<(2*(x^y)));""",
}


def filtered(source, rule):
    code = model.filtered(source)
    code = _replace(code, """    return (1u << ((value>>19)&7)) | (0x100u << ((value>>16)&7))
           | (0x10000u << ((value>>12)&15));""",
                    """    const U c = (value>>16)&63u, shift = (value>>11)&31u;
""" + SEEDS[rule] + """
    return (seed<<shift) | (seed>>((0u-shift)&31u));""")
    code = _replace(code, "atomicOr(bitmap+h,signature(value));",
                    """const U mask = signature(value);
        const U next = (mask<<1) | (mask>>31);
        atomicOr(bitmap+h,(value&2047u)>=2036u ? mask|next : mask);""")
    return _replace(code, """// A zero mask admits both lists across a 4096-cell boundary.
        const U required = (r&4095u)<12u ? 0u : signature(r);""",
                    """// The inserted mask includes the next cell, except across classes.
        const U required = (r&65535u)<12u ? 0u : signature(r);""")


def compare(folder, sources):
    for name, body in sources.items():
        (folder/name).write_text(body)
    original = sources[wave.HEADER_WAVE.name]
    code = wave.gate.DEVICE
    variants = {"four_wave": model.filtered(original)}
    for rule in SEEDS:
        name = rule+"_mask"
        variants[name] = _replace(filtered(original, rule), "namespace four_wave {",
                                  "namespace "+name+""" {
using four_wave::inverse128;
using four_wave::tag;
using four_wave::confirm;""")
    for name, body in variants.items():
        (folder/(name+".cuh")).write_text(body)
        code += f'#include "{name}.cuh"\nnamespace {name} {{\n'
        code += ("template __global__ void screen<320>(const W*,const Plan*,U,"
                 "Output*,Hit*,U,W,Digits*);\n}\n")
    (folder/"compare.cu").write_text(code)
    records = audit(folder, "compare.cu")
    assert len(records) == 4
    fields = ("total", "integer_products", "atomic", "loads", "stores", "barriers",
              "shuffles", "local", "shared", "min_blocks", "max_threads")
    print("Static comparisons", *fields)
    for name in variants:
        prefix = f"_ZN{len(name)}{name}6screen"
        record, = [data for kernel, data in records.items() if kernel.startswith(prefix)]
        values = tuple(record[key] for key in fields)
        print("Arm", name, *values)
        if name == "four_wave":
            baseline = values
        else:
            print("Delta", name, *(a-b for a, b in zip(values, baseline, strict=True)))
            assert values[2:] == baseline[2:]


def main():
    if not __debug__:
        raise RuntimeError("enable all arithmetic checks")
    data = wave.configuration(0).payload()
    assert wave.manifest(data) == wave.PRIMARY
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        sources = wave.headers(data, fast=True)
        compare(folder, sources)
        plan, x, y = wave.graph.build(folder)
        sources[wave.HEADER_WAVE.name] = filtered(sources[wave.HEADER_WAVE.name], "affine")
        binary = wave.prepare(folder, sources)
        wave.replay(binary, plan, x, y)


if __name__ == "__main__":
    main()
