"""Derive a register-input scaled CRT split and carry from the archived arithmetic."""

import re
from textwrap import indent

from gfn_five_sources import _replace


def scaled_source(source):
    begin = source.index("template<U a>\n__device__ __forceinline__ Split split")
    end = source.index("// Evaluate a signed three-word digit", begin)
    split = source[begin:end]
    weights = re.findall(r"weight<(\d+),\s*(\d+)>\(src\[([^]]+)\]\)", split)
    if len(weights) != 6:
        raise ValueError("expected six archived weights")
    indices = ["i", "N+i", "2*N+i", "3*N+i", "4*N+i", "5*N+i"]
    if [index for _, _, index in weights] != indices:
        raise ValueError("unexpected field order")
    args = ", ".join(f"U r{j}" for j in range(6))
    split = _replace(split, "split(const U* src, const uint8_t* parity, U i)",
                     f"scaled_split({args}, const uint8_t* parity, U i)")
    for j, (q, scale, _) in enumerate(weights):
        constant = f"gfn_scaled_digit::scale<{q},{scale}>()"
        split, count = re.subn(rf"weight<{q},\s*{scale}>\(src\[[^]]+\]\)",
                               f"weight<{q},{constant}>(r{j})", split)
        if count != 1:
            raise ValueError("bad scaled field")

    begin = source.index("template<U a>\n__global__ void carry")
    carry = source[begin:source.index("} // namespace quartet_lazy", begin)].rstrip()
    carry = _replace(carry, "template<U a>\n__global__ void carry",
                     "template<U a, bool ScaledInput, bool ScaledOutput>\n__global__ void scaled_carry")
    values = ", ".join(f"src[{index}]" for index in indices)
    carry = _replace(carry, "const Split parts = split<a>(src, parity, i);",
                     f"const Split parts = ScaledInput ? scaled_split<a>({values}, parity, i)\n"
                     "                                    : split<a>(src, parity, i);")
    start = carry.index("    high += S(low >> 53);")
    canonical = carry[start:carry.rindex("\n}")]
    stores = "\n".join(
        f"        dst[{index}] = gfn_scaled_digit::encode<{q},53>(low,high);"
        for q, _, index in weights)
    carry = (carry[:start] + "    if constexpr (ScaledOutput) {\n"
             "        next[i] = U(low) & 1;\n" + stores + "\n    } else {\n"
             + indent(canonical, "    ") + "\n    }\n}")
    return ('#pragma once\n#include "gfn_scaled_digit.cuh"\n'
            'namespace quartet_lazy {\n' + split + carry + '\n} // namespace quartet_lazy\n')
