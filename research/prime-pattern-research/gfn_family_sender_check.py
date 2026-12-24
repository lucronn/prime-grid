"""Compare generated sender variants with exact short-ring carry under host UBSan."""

from collections import Counter
from itertools import product
from pathlib import Path
from random import Random
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import gfn_discovery_parity_check as oracle
import gfn_discovery_parity_kernel as parity
import gfn_discovery_rotated_recover as ref
import gfn_family_sender as sender
from gfn_discovery_compact_price import fixture
from gfn_discovery_parity_check import LIMIT, R, center
from gfn_five_sources import _replace


MODES = ("base", "dots", "sent", "both", "plain", "full", "five", "six", "add2", "add8")
ENCODED = {"sent", "both", "full"}

# Exercise project directly at signed endpoints that cannot all arise in recover.
EDGES = r"""
void edges() {
    using namespace direct;
    int count = read_word();
    for (int i=0; i<count; ++i) {
        First x{};
        S previous[6];
        for (auto& word : x.p) word = read_word();
        for (auto& word : previous) word = read_word();
        auto y = project<1>(x,previous,4);
        for (int j=0; j<6; ++j) printf("%d ",y.terms[j]);
    }
}
"""


def compile_driver(plans, binary):
    driver = _replace(ref.DRIVER, "using namespace short_carry;", "using namespace direct;")
    driver = _replace(driver, "rows[i].beta", "projected[i].terms[7]")
    driver = _replace(driver, "x = -x;", "x = S(0u-U(x));")
    source = ["#include <stdint.h>\n#include <stdio.h>\n#include <stdlib.h>",
              f"constexpr int n = {ref.LENGTH};",
              'int read_word() { int x; if (scanf("%d",&x)!=1) exit(2); return x; }']
    calls = []
    for i, (p, mode) in enumerate(product(plans, MODES)):
        params = "".join(parity.parameters(p, a) for a in (1, 3))
        header = sender.header(mode).removeprefix("#pragma once\n")
        header = _replace(header, "#include <gfn_discovery_direct_plan.h>", params)
        source.extend([f"namespace test{i} {{", header, driver, EDGES, "}"])
        calls.append(f"case {4*i}: test{i}::edges(); break;")
        for a in (1, 3):
            calls.append(f"case {4*i+a}: test{i}::step<{a}>(); break;")
    source.extend(["int main() { switch (read_word()) {", *calls, "default: return 1; } }"])
    run(["/usr/bin/clang++", "-std=c++17", "-fsanitize=undefined",
         "-fno-sanitize-recover=all", "-x", "c++", "-", "-o", binary],
        input="\n".join(source), text=True, check=True, timeout=30)


def encode(words, fixed):
    return [center(w*pow(q, -1, R), R) for w, q in zip(words, fixed, strict=True)]


def check_edges(binary, offset, p, counts):
    signed = (-LIMIT, 1-LIMIT, -1, 0, 1, LIMIT-1)
    raw, coded, expected = [], [], []
    missing_inverse = dropped_bias = 0
    for x, end, force_low in product(signed, signed, (False, True)):
        words = []
        for q in p.fixed:
            numerator = x*center(p.radix, q)
            inverse = pow(q, -1, R)
            assert (2-q) % R == inverse
            f = center(q*end-numerator, R) if force_low else end
            z = center(inverse*(numerator+f), R)
            assert not force_low or z == end
            exact = oracle.mont(numerator+f, q)
            assert (numerator+LIMIT-1-q*z)//R == exact
            bad = center(inverse*numerator+f, R)
            missing_inverse += (numerator+LIMIT-1-q*bad)//R != exact
            dropped_bias += (numerator-q*z)//R != exact
            words.append(f)
            expected.append(exact)
        raw.extend([x]*6+words)
        coded.extend([x]*6+encode(words, p.fixed))
    assert missing_inverse and dropped_bias
    for i, mode in enumerate(MODES):
        inputs = [4*(offset+i), len(expected)//6, *(coded if mode in ENCODED else raw)]
        result = run([binary], input=" ".join(map(str, inputs)), text=True,
                     stdout=PIPE, check=True, timeout=5)
        assert list(map(int, result.stdout.split())) == expected, (p.d, mode)
        counts["signed projections"] += len(expected)


def replay(binary, offset, p, start, rng, counts):
    n = ref.LENGTH
    stats = Counter()
    modulus = p.radix**n+1
    limit = int(oracle.GUARD*p.s*p.t)
    bounds = {q: oracle.output_limit(q) for q, *_ in p.fields}
    coefficients = [0]*n
    coefficients[::2] = [limit, -limit, limit-1, 1-limit, 0, 1, -1, rng.randint(-limit, limit)]
    coefficients[1::2] = [2*rng.randint(-(limit//2), limit//2) for _ in range(n//2)]
    bits = [x & 1 for x in coefficients[::2]]+[0]*(n//2)
    raw = [[center(x*target*pow(base, -1, q), q) for q, base, target, _ in p.fields]
           for x in coefficients]
    for step, a in enumerate((start, 1, 3, 3, 1)):
        if step:
            before = p.d*oracle.value(digits, p.radix) % modulus
            coefficients = oracle.square(digits)
            raw = oracle.recover(coefficients, image, p.fields, bounds, rng, stats)
        assert max(map(abs, coefficients)) <= limit
        diagonal = [0 if i & 1 else bits[i//2] ^ bits[i//2+n//2] for i in range(n)]
        assert diagonal == [x & 1 for x in coefficients]
        draws = [4, 65532]+[8*rng.randrange(8192)+4 for _ in range(n-2)]
        data = [p.transport(row, bit, stats) for row, bit in zip(raw, diagonal, strict=True)]
        outputs = p.project(data, coefficients, draws, a, stats)
        digits, next_bits, image = p.emit(outputs, a, stats)
        if step:
            assert (p.d*oracle.value(digits, p.radix)-a*before**2) % modulus == 0
            counts["distinct squares"] += 1
        else:
            assert (oracle.value(digits, p.radix)-a*p.d*oracle.value(coefficients, p.radix)) % modulus == 0
        expected, coded = [], []
        for j, (_, first, sent) in enumerate(data):
            _, v, level, h, beta = outputs[j]
            row = ref.Row(first, sent, beta, v, level, h, next_bits[j], [w[j] for w in image])
            expected.append(row)
            transferred = encode(sent, p.fixed)
            assert transferred[0] % 2 == sent[0] % 2 and -LIMIT not in transferred
            coded.append(row._replace(sent=transferred))
        planes = list(zip(*raw))
        for i, mode in enumerate(MODES):
            selector = 4*(offset+i)+a
            rows = ref.generated(binary, selector, planes, bits, draws)
            assert rows == (coded if mode in ENCODED else expected), (p.d, mode, start, step)
            counts["rows"] += n
            if step == 1:
                bad_bits = bits.copy()
                bad_bits[n//2] ^= 1
                bad = ref.generated(binary, selector, planes, bad_bits, draws)
                assert bad[1].beta != rows[1].beta and bad[1].bit != rows[1].bit
                wrap = ref.generated(binary, selector, planes, bits, draws, wrong_wrap=True)
                assert wrap[0].v != rows[0].v
                assert any((x-y) % q for x, y, (q, *_) in
                           zip(wrap[0].words, rows[0].words, p.fields, strict=True))
                counts["rejected faults"] += 2
        bits = next_bits


def check():
    assert set(MODES) == set(sender.MODES) and ENCODED == set(sender.CONTROLS)
    plans = [fixture(d) for d in (484, 538)]
    rng = Random(20261224405)
    counts = Counter()
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"sender"
        compile_driver(plans, binary)
        for index, p in enumerate(plans):
            offset = index*len(MODES)
            check_edges(binary, offset, p, counts)
            for start in (1, 3):
                replay(binary, offset, p, start, rng, counts)
    print(dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    check()
