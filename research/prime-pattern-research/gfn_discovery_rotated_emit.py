"""Generate the rotated five-by-six carry and check its actual emitted words."""

from collections import Counter
from math import prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_even_one as one
from gfn_discovery_parity_check import GUARD, HIGH, LOW, Plan, R, RATIO, center
from gfn_discovery_rotated_carry import FIXED, RADICES, SQUARE, T, VARIABLE
from gfn_dither_device import initializer, row
from gfn_five_sources import _replace


PLAN = "gfn_even_plan.h"
CARRY = "gfn_even_carry.cuh"


def plan(radix, variable=VARIABLE):
    """The matrix and inverse scales only depend on the ordered eleven fields."""
    s = prod(variable)
    if len(variable) != 5 or len(set(variable+FIXED)) != 11:
        raise ValueError("expected five distinct variable fields")
    if not LOW <= radix <= HIGH or radix % 2 or not radix % 3 or s*T < RATIO*radix**2:
        raise ValueError("unsupported rotated radix")
    # Initialize the field-only matrix at a legal multiple of this product.
    d = (LOW+s-1)//s
    while d % 2 or d % 3 == 0:
        d += 1
    p = one.OnePlan(Plan(variable, FIXED, d, Counter()), bits=15)
    p.radix = radix
    del p.d  # C/S need not be integral.
    return p


def parameters(p, a):
    """Pair the local and preceding h on every plane and keep alpha separate."""
    assert a in (1, 3) and p.bits == 15
    whole, frac, psi = p.projection(a)
    outputs, alpha = [], []
    for i, (q, _, _, scale) in enumerate(p.fields):
        weights = p.output_weights(a, i)
        if i < 5:
            alpha.append(weights[6])
            weights[6] = center(-p.radix*R*scale, q)
        outputs.append(row(weights, 8 if i < 5 else 2))
    values = [initializer(q for q, *_ in p.fields), "{}", "{}", "true", "{}",
              initializer(center(p.radix, q) for q in p.fixed),
              initializer(row(w, 4) for w in p.matrix),
              row(p.k, 6), row(psi, 6), 0, whole, frac, initializer(outputs), initializer(alpha)]
    return f"""template<>
DIRECT_STEP constexpr Plan parameters<{a}>() {{
    return {initializer(values)};
}}
"""


def carry():
    """Keep the six exchanged words, parity bit and fixed-plane corrections."""
    source = one.carry(bits=15).replace("namespace direct", "namespace short_carry")
    source = _replace(source, one.parity.kernel.PLAN, PLAN)
    source = _replace(source, "    Row output[11];", "    Row output[11];\n    S alpha[5];")
    start = source.index("    x.terms[7] = previous;")
    end = source.index("    #pragma unroll\n    for (int i=5;", start)
    return source[:start]+"""    const S alpha = x.terms[6];
    x.terms[6] = x.h;
    x.terms[7] = previous;
    const S correction[2] = {x.h,previous};
    const W cross = W(I(x.h)*previous);
    const W common = x.common+cross;
    #pragma unroll
    for (int i=0; i<5; ++i) {
        const W value = paired<8>(x.terms,plan.output[i],common)+W(I(alpha)*plan.alpha[i]);
        output[i*stride] = U(reduce(value,plan.q[i]));
    }
"""+source[end:]


def samples(p, a, rng):
    """Start from an exact CRT integer D. Invert the projection's input scaling."""
    limit = int(GUARD*T)
    values = [limit, -limit, 0, -1, 2, 1]+[rng.randint(-limit, limit) for _ in range(26)]
    draws = [4, 65532]+[8*rng.randrange(8192)+4 for _ in values[2:]]
    for i in range(0, len(values), 2):
        values[i] -= values[i] % 2
    slopes = [(a*d*65536+u*p.radix)//(65536*p.radix) for d, u in zip(values, draws, strict=True)]
    for i, (d, u, h) in enumerate(zip(values, draws, slopes, strict=True)):
        previous = slopes[i-1] if i else -slopes[-1]
        e = a*d-p.radix*h+previous
        assert abs(e) <= p.radix
        # A zero first projection makes the incoming words alone encode D.
        incoming = [center(R*d*pow(f, -1, q), q) for f, q in zip(p.cofactors, FIXED, strict=True)]
        expected = [(e*scale) % q for q, _, _, scale in p.fields]
        yield initializer([initializer(incoming), d & 1, u, h, previous, e & 1, initializer(expected)])


VERIFY = """
struct Sample {
    int32_t incoming[6], beta, draw, h, previous, bit, expected[11];
};
template<int A>
void verify(const Sample& s) {
    using namespace short_carry;
    First input{};
    input.beta = s.beta;
    auto x = project<A>(input,s.incoming,s.draw);
    assert(x.h == s.h);
    U out[22]{};
    const auto bit = emit<A>(x,s.previous,out,2);
    assert(bit == s.bit);
    constexpr auto params = parameters<A>();
    for (int j=0; j<11; ++j) {
        const S q = params.q[j], word = S(out[2*j]);
        assert(-q < word && word < q && out[2*j+1] == 0);
        assert((word < 0 ? word+q : word) == s.expected[j]);
    }
}
"""


def check(plans=None):
    """Compile all private plans once and exercise the same inline code as CUDA."""
    rng = Random(20261222918)
    units = ["#include <cassert>\n#include <stdint.h>"]
    calls = []
    count = 0
    if plans is None:
        plans = (plan(radix) for radix in (*RADICES, SQUARE))
    for i, p in enumerate(plans):
        params = "".join(parameters(p, a) for a in (1, 3))
        body = _replace(carry().removeprefix("#pragma once\n"), f"#include <{PLAN}>", params)
        units.append(f"namespace fixture{i} {{\n"+body+VERIFY)
        for a in (1, 3):
            rows = list(samples(p, a, rng))
            units.append(f"const Sample samples{a}[] = "+initializer(rows)+";")
            calls.append(f"for (const auto& s : fixture{i}::samples{a}) fixture{i}::verify<{a}>(s);")
            count += len(rows)
        units.append("}")
    units.extend(["int main() {", *calls, "}"])
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"emit"
        run(["/usr/bin/clang++", "-std=c++17", "-fsanitize=undefined",
             "-fno-sanitize-recover=all", "-x", "c++", "-", "-o", binary],
            input="\n".join(units), text=True, check=True, timeout=30)
        run([binary], check=True, timeout=5)
    print("Rotated projections, parity bits and checked field words", count, count, 11*count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    check()
