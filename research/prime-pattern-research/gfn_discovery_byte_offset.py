"""Check producer-side unsigned offsets for the two three-level K matrices."""
from itertools import product
from pathlib import Path
from random import Random
import re
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_byte_projection import centered, physical_forward, root, staged
from gfn_discovery_parity_check import K, LIMIT, R, mont, output_limit
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_parity_kernel import carry, parameters, plan
from gfn_discovery_tiles import balanced
from gfn_family_column_middle import sources
from gfn_half_fold_check import encode, signed
from gfn_skip_compact_sets import dictionary, labels


OFFSET = 0x80808080
WIDE = R*R
RAW = 32*128**2
CHUNK = 257*RAW


def weighted_bound(m, q):
    return (LIMIT*q+m*(q//2))//R


def bounds(q):
    # At d=3 a corrected fold or floor product lies in [-pad,q+pad].
    fold_pad = max(q-K, 2*(K-q))
    product_pad = (LIMIT*(q//2)+R-1)//R
    pad = max(fold_pad, product_pad)
    # The d=2 sum subtracts q, and its difference has this same bound.
    inverse = q+2*pad
    assert weighted_bound(inverse, q) <= inverse < R-OFFSET < LIMIT
    assert RAW+16*255*128 < LIMIT and CHUNK*LIMIT+LIMIT < 1 << 63
    result = CHUNK+weighted_bound(CHUNK, q)
    assert result <= output_limit(q) < q
    return pad, inverse, result


def reduce_word(value, q):
    """Unsigned output bits of direct::reduce, including wrap at 64 bits."""
    value %= WIDE
    low = signed(value*(2-q))
    return (value//R-low*q//R) % R


def forward_rows(rng):
    """Use the actual generated weights, shifting only the last eleven cross terms."""
    p = plan()
    trials = 0
    for a in (1, 3):
        rows = re.findall(r"\{\{([^{}]+)\}, (-?\d+)LL\}", parameters(p, a))[-11:]
        for i, ((q, *_), (values, cross)) in enumerate(zip(p.fields, rows, strict=True)):
            weights = list(map(int, values.split(",")))
            count = 8 if i < 5 else 2
            assert int(cross) == sum(weights[j]*weights[j+1] for j in range(0, count, 2))
            adjusted = (int(cross)-OFFSET*R+WIDE//2) % WIDE-WIDE//2
            limits = [q//2]*6+[13, 10_800_829] if i < 5 else [10_800_829]*2+[q//2]
            for trial in range(16):
                words = [rng.randint(-m, m) for m in limits]
                if trial < 2:
                    words = [(2*trial-1)*m for m in limits]
                total = 0
                for j in range(0, count, 2):
                    x, y = words[j:j+2]
                    u, v = weights[j:j+2]
                    total += (x+v)*(y+u)-x*y
                if count == 2:
                    total += words[2]*weights[2]
                direct = sum(x*w for x, w in zip(words, weights, strict=True))
                assert total-int(cross) == direct
                old = mont(direct, q)
                assert abs(old) < q and reduce_word(total-int(cross), q) == old % R
                assert reduce_word(total-adjusted, q) == old+OFFSET
                assert reduce_word(total+adjusted-2*int(cross), q) != old+OFFSET
                trials += 1
    return trials


def inverse_pair(a, b, q, swap, factor):
    """Apply the d=2 offset to the sum addend and to the low product addend."""
    w, t = factor
    delta = (a-b) if swap else (b-a)
    high = (delta*t+LIMIT)//R
    partial = (delta*w+OFFSET) % R
    weighted = (partial-high*q) % R
    plain = (a+b+(OFFSET-q)) % R
    return (weighted, plain) if swap else (plain, weighted)


def inverse_rows(q, pad, rng):
    bank = dictionary(q)
    edges = (-pad, -1, 0, 1, K//2, q, q+pad)
    pairs = list(product(edges, repeat=2))
    pairs.extend((rng.randint(-pad, q+pad), rng.randint(-pad, q+pad)) for _ in range(16))
    for u in (0, 1):
        for i, label in enumerate(labels(2, u, True)[4:8]):
            w, t = bank[label]
            assert encode(w, q) == (w, t)
            for a, b in pairs:
                delta = a-b if i % 2 else b-a
                # Independent rounding by quotient and nonnegative remainder.
                quotient, remainder = divmod(delta*t, R)
                weighted = delta*w-q*(quotient+int(remainder >= LIMIT))
                plain = a+b-q
                expected = (weighted, plain) if i % 2 else (plain, weighted)
                got = inverse_pair(a, b, q, i % 2, (w, t))
                assert got == tuple(x+OFFSET for x in expected)
    return 8*len(pairs)


def check_tile(q, matrix, radius, rng):
    """Replay 32 independent accumulator columns and the two 16-byte partials."""
    coefficients = np.array([[balanced(centered(m*256**j, q)) for m in row
                              for j in range(4)] for row in matrix], dtype=np.int64)
    weights = coefficients.transpose(1, 0, 2).reshape(32, 32)
    bias = -128*weights.sum(axis=0)
    data = [[rng.randint(-radius, radius) for _ in range(8)] for _ in range(8)]
    data[0] = [0]*8
    data[1] = [-radius, radius, -129, -128, 127, 128, 32768, -32769]
    data[2] = [0, 1, 256, 65536, 16777216, -1, -65536, -16777216]
    packed = (np.array(data, dtype=np.int64)+OFFSET).astype("<u4")
    digits = packed.view(np.uint8).reshape(8, 32).astype(np.int64)
    assert np.array_equal((digits.reshape(8, 8, 4)-128) @ np.array([1, 256, 65536, 16777216]),
                          data)
    partial = bias+digits[:, :16] @ weights[:16]
    raw = partial+digits[:, 16:] @ weights[16:]
    assert np.max(abs(partial)) < LIMIT and np.max(abs(raw)) <= RAW
    assert np.array_equal(raw, (digits-128) @ weights)

    low, high = (part[:, :, 0]+256*part[:, :, 1]
                 for part in np.split(raw.reshape(8, 8, 4), 2, axis=2))
    assert np.max(abs(low)) <= CHUNK and np.max(abs(high)) <= CHUNK
    w, t = encode(65536, q)
    result = low+w*high-q*((high*t+LIMIT)//R)
    assert np.max(abs(result)) <= CHUNK+weighted_bound(CHUNK, q)
    expected = [[sum(x*m for x, m in zip(row, factors, strict=True)) % q
                 for factors in matrix] for row in data]
    assert np.array_equal(result % q, expected)

    # Reject three incorrect encodings at the final field outputs.
    powers = np.array([1, 256, 65536, 16777216], dtype=np.int64)
    wrong_sign = digits.astype(np.int8).astype(np.int64)
    no_carries = (np.array(data, dtype=np.int64) ^ OFFSET).astype("<u4")
    wrong_bytes = no_carries.view(np.uint8).reshape(8, 32).astype(np.int64)
    for bad in (digits @ weights, wrong_sign @ weights+bias, wrong_bytes @ weights+bias):
        assert not np.array_equal((bad.reshape(8, 8, 4) @ powers) % q, expected)
    return int(np.count_nonzero(bias))


def generated_check():
    source = Path(__file__).with_name("gfn_discovery_byte_offset_check.cpp")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, text in sources().items():
            (folder/name).write_text(text)
        p = plan()
        (folder/"gfn_discovery_direct_plan.h").write_text(parameters(p,1)+parameters(p,3))
        (folder/"gfn_discovery_direct_carry.cuh").write_text(carry())
        binary = folder/"producers"
        run(["clang++","-std=c++17","-O2","-DCOLUMN_KERNELS","-fsanitize=undefined",
             "-fno-sanitize-recover=all","-I",folder,"-isystem","/opt/homebrew/include",
             source,"-o",binary],check=True)
        run([binary],input=" ".join(map(str,PRIMES)),text=True,check=True)


def main():
    rng = Random(0x80808080)
    assert len(PRIMES) == 64
    print("Forward carry trials", forward_rows(rng))
    q = PRIMES[0]
    tie = encode(1, q)
    assert tie == (1, 4)
    positive = inverse_pair(0, K//2, q, False, tie)[1]-OFFSET
    negative = inverse_pair(0, K//2, q, True, tie)[0]-OFFSET
    assert positive+negative == -q
    trials = 0
    margins, outputs, inputs, nonzero = [], [], [], []
    for q in PRIMES:
        pad, inverse, result = bounds(q)
        inputs.append(inverse)
        outputs.append(result)
        margins.append(output_limit(q)-result)
        trials += inverse_rows(q, pad, rng)
        rho = root(q, 16)
        nonzero.append(check_tile(q, physical_forward(q, rho), q, rng))
        nonzero.append(check_tile(q, staged(q, rho), inverse, rng))
    print("Inverse pair trials", trials)
    print("Fields, tiles, outputs checked", len(PRIMES), len(nonzero), 64*len(nonzero))
    print("Maximum inverse input bound, output bound, minimum slack",
          max(inputs), max(outputs), min(margins))
    print("Nonzero accumulator seeds per 32 direct columns", min(nonzero), max(nonzero))
    generated_check()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
