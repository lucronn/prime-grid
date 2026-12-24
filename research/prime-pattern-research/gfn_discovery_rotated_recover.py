"""Exercise generated rotated recover, project and emit on connected short squares."""

from pathlib import Path
from random import Random
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from typing import NamedTuple

from gfn_discovery_parity_check import GUARD, LIMIT, N, R, center, output_limit
from gfn_discovery_rotated_carry import FIXED, RADICES, T, VARIABLE
from gfn_discovery_rotated_emit import PLAN, carry, parameters, plan
from gfn_five_sources import _replace


LENGTH = 16


class Row(NamedTuple):
    first: list[int]
    sent: list[int]
    beta: int
    v: list[int]
    alpha: int
    h: int
    bit: int
    words: list[int]


DRIVER = r"""
template<int A>
void step() {
    using namespace short_carry;
    U raw[11*n], draws[n], output[11*n]{};
    // Keep the generated parity lookup at its physical half-plane offset.
    static uint8_t parity[(1u<<20)+n/2];
    for (auto& word : raw) word = U(read_word());
    for (int i=0; i<n; ++i)
        parity[i < n/2 ? i : (1u<<20)+i-n/2] = uint8_t(read_word());
    for (auto& draw : draws) draw = U(read_word());
    const bool wrong_wrap = read_word();
    First rows[n];
    Projection projected[n];
    for (int i=0; i<n; ++i)
        rows[i] = recover<A>(raw+i,n,parity,i);
    for (int i=0; i<n; ++i) {
        auto prev = rows[(i+n-1)%n];
        if (i==0 && !wrong_wrap)
            for (auto& x : prev.sent) x = -x;
        projected[i] = project<A>(rows[i],prev.sent,draws[i]);
    }
    for (int i=0; i<n; ++i) {
        const auto previous = i ? projected[i-1].h : -projected[n-1].h;
        auto x = projected[i];
        const auto bit = emit<A>(x,previous,output+i,n);
        for (auto word : rows[i].p) printf("%d ",word);
        for (auto word : rows[i].sent) printf("%d ",word);
        printf("%d ",rows[i].beta);
        for (int j=0; j<7; ++j) printf("%d ",projected[i].terms[j]);
        printf("%d %d",projected[i].h,bit);
        for (int j=0; j<11; ++j) printf(" %d",S(output[j*n+i]));
        printf("\n");
    }
}
"""


def compile_driver(plans, binary):
    source = ["#include <stdint.h>\n#include <stdio.h>\n#include <stdlib.h>",
              f"constexpr int n = {LENGTH};",
              'int read_word() { int x; if (scanf("%d",&x)!=1) exit(2); return x; }']
    calls = []
    for index, p in enumerate(plans):
        params = "".join(parameters(p, a) for a in (1, 3))
        header = _replace(carry().removeprefix("#pragma once\n"), f"#include <{PLAN}>", params)
        source.extend([f"namespace endpoint{index} {{", header, DRIVER, "}"])
        for a in (1, 3):
            calls.append(f"case {4*index+a}: endpoint{index}::step<{a}>(); break;")
    source.extend(["int main() { switch (read_word()) {", *calls, "default: return 1; } }"])
    run(["/usr/bin/clang++", "-std=c++17", "-fsanitize=undefined",
         "-fno-sanitize-recover=all", "-x", "c++", "-", "-o", binary],
        input="\n".join(source), text=True, check=True, timeout=30)


def generated(binary, selector, raw, bits, draws, wrong_wrap=False):
    inputs = [selector, *(x for plane in raw for x in plane), *bits, *draws, int(wrong_wrap)]
    result = run([binary], input=" ".join(map(str, inputs)), text=True,
                 stdout=PIPE, check=True, timeout=5)
    rows = []
    for line in result.stdout.splitlines():
        x = list(map(int, line.split()))
        assert len(x) == 33
        rows.append(Row(x[:6], x[6:12], x[12], x[13:19], *x[19:22], x[22:]))
    assert len(rows) == LENGTH
    return rows


def convolve(digits):
    full = [0]*(2*LENGTH)
    for i, x in enumerate(digits):
        for j, y in enumerate(digits):
            full[i+j] += x*y
    return [full[i]-full[i+LENGTH] for i in range(LENGTH)]


def inverse_planes(p, image):
    """Invert 1-C/J by its finite geometric sum in the five variable fields."""
    raw = []
    for plane, (q, _, _, _) in zip(image, p.fields, strict=True):
        c = convolve(plane)
        scale = (N//8)*pow(R, -1, q) % q
        if q not in FIXED:
            powers = [pow(p.radix, j, q) for j in range(LENGTH)]
            scale = scale*pow(1+pow(p.radix, LENGTH, q), -1, q) % q
            signed = c+[-x for x in c]
            c = [sum(w*signed[i+j] for j, w in enumerate(powers)) for i in range(LENGTH)]
        words = [center(x*scale, q) for x in c]
        assert 0 < min(map(abs, words)) and max(map(abs, words)) <= output_limit(q)
        raw.append(words)
    return raw


def signed_limits(variable=VARIABLE):
    u = max(map(output_limit, variable))
    bounds = []
    for q in FIXED:
        first = (5*u*(q//2)+LIMIT*q)//R
        sent = first+output_limit(q)
        v = (first*(q//2)+sent+LIMIT*q)//R
        assert max(first, sent, v) < LIMIT
        bounds.append((first, sent, v))
    return bounds


def verify(p, a, digits, raw, draws, rows, limits, *, zero_last=False):
    c = convolve(digits)
    assert max(map(abs, c)) <= GUARD*p.s*T
    k = [sum(w*raw[j][i] for j, w in enumerate(p.parts)) for i in range(LENGTH)]
    assert all(x % 2 == 0 for x in k)
    assert {r.beta for r in rows} == {0, 1} and (rows[-1].h == 0) == zero_last
    output = []
    for i, r in enumerate(rows):
        sign = 1 if i else -1
        d, rem = divmod(p.radix*k[i]+sign*(c[i-1]-k[i-1]), p.s)
        assert rem == 0 and d % 2 == r.beta == c[i-1] % 2
        for j, (q, f) in enumerate(zip(FIXED, p.cofactors, strict=True)):
            first_max, sent_max, v_max = limits[j]
            assert 0 < abs(r.first[j]) <= first_max
            assert (r.first[j]*p.s*f-R*k[i]) % q == 0
            assert r.sent[j] == raw[5+j][i]-r.first[j]
            assert abs(r.sent[j]) <= sent_max and abs(r.v[j]) <= v_max
            assert (r.v[j]*f-d) % q == 0
        residual = sum(w*x*(T//q) for w, x, q in zip(p.k, r.v, FIXED, strict=True))
        assert abs(r.alpha) <= 32_618 and r.alpha*T-residual == p.divisor*d
        # These fixtures avoid the fixed-point error interval around a tie.
        h, remainder = divmod(65536*a*d+draws[i]*p.radix, 65536*p.radix)
        assert 4*p.radix < remainder < 65532*p.radix
        assert h == r.h and abs(h) <= 10_801_059
        e = a*d-p.radix*h+sign*rows[i-1].h
        assert abs(e) <= p.radix and e % 2 == r.bit
        for word, (q, _, _, scale) in zip(r.words, p.fields, strict=True):
            assert abs(word) < q and (word-e*scale) % q == 0
        output.append(e)
    return output


def replay(binary, index, p, factors, rng, limits, *, zero_steps=()):
    radix = p.radix
    modulus = radix**LENGTH+1
    decode = radix*pow(p.s, -1, modulus) % modulus

    def value(digits):
        return decode*sum(d*radix**i for i, d in enumerate(digits)) % modulus

    digits = [rng.randrange(-radix//2, radix//2) for _ in range(LENGTH)]
    image = [[center(d*scale, q) for d in digits] for q, _, _, scale in p.fields]
    bits = [x & 1 for x in digits]
    expected = value(digits)
    rejected = 0
    for step, a in enumerate(factors):
        draws = [8*rng.randrange(8192)+4 for _ in digits]
        raw = inverse_planes(p, image)
        selector = 4*index+a
        rows = generated(binary, selector, raw, bits, draws)
        zero_last = step in zero_steps
        next_digits = verify(p, a, digits, raw, draws, rows, limits, zero_last=zero_last)
        expected = a*expected**2 % modulus
        assert value(next_digits) == expected
        if step:
            bad_bits = bits.copy()
            bad_bits[LENGTH//2] ^= 1
            parity = generated(binary, selector, raw, bad_bits, draws)
            assert parity[1].beta != rows[1].beta and parity[1].bit != rows[1].bit
            wrap = generated(binary, selector, raw, bits, draws, wrong_wrap=True)
            assert wrap[0].v != rows[0].v
            assert any((x-y) % q for x, y, (q, *_) in
                       zip(wrap[0].words, rows[0].words, p.fields, strict=True))
            for bad in (parity, wrap):
                try:
                    verify(p, a, digits, raw, draws, bad, limits, zero_last=zero_last)
                except AssertionError:
                    rejected += 1
                else:
                    raise AssertionError("Accepted corrupted carry")
        digits = next_digits
        image = list(zip(*(r.words for r in rows)))
        bits = [r.bit for r in rows]
    return rejected


def check():
    rng = Random(20261222919)
    plans = [plan(min(RADICES)), plan(max(RADICES))]
    limits = signed_limits()
    rejected = 0
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"recover"
        compile_driver(plans, binary)
        for index, p in enumerate(plans):
            for factors in ((1, 3), (3, 1)):
                rejected += replay(binary, index, p, factors, rng, limits)
    squares = len(plans)*2*2
    print("Connected squares, nonzero first projections, emitted words, rejected faults",
          squares, squares*LENGTH*6, squares*LENGTH*11, rejected)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    check()
