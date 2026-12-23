"""Check the emitted C++ carry in reduced rings without fitting a timing model."""

from array import array
from collections import Counter
from contextlib import nullcontext
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from unittest.mock import patch

import gfn_discovery_direct_short as short
from gfn_discovery_direct_gain import GUARD, N, R, T, center
from gfn_discovery_direct_kernel import CASES, CARRY, RING, ROOT, configure, setup
from gfn_five_sources import _replace


ROWS, PITCH = 32, 128
LENGTH = ROWS*PITCH
PLANE = ROWS*32
HOST = "gfn_discovery_direct_host.cpp"


def source(folder):
    text = (ROOT/RING).read_text()
    text = _replace(text, "pitch = 4096, rows = 512", f"pitch = {PITCH}, rows = {ROWS}")
    text = _replace(text, 'asm volatile("barrier.sync 2, 512;" ::: "memory");', 'return;')
    (folder/RING).write_text(text)
    carry = (ROOT/CARRY).read_text()
    carry = _replace(carry, "const W low = paired", "const W low = omit_low ? 0 : paired")
    (folder/CARRY).write_text(carry)


def folded(x, q):
    y = x-(((x >> 29)+1) >> 1)*q
    assert abs(y) <= short.word_limit(q)
    return y


def inputs(p, arm, coefficients, rng):
    if arm == "direct":
        scales = [(N//8)*pow(R, -5, q) % q for q in p.primes]
        rows = []
        for i, c in enumerate(coefficients):
            row = []
            for j, (q, scale) in enumerate(zip(p.primes, scales, strict=True)):
                x = c*scale % q
                if c == 0:
                    x = q*((i+j)%3-1)
                elif x and rng.getrandbits(1):
                    x -= q
                row.append(x)
            rows.append(row)
        return rows
    context = patch.object(short, "correct", folded) if arm == "shift" else nullcontext()
    with context:
        return p.inverse(coefficients, rng, Counter())


def offset(i):
    row, col = divmod(i, PITCH)
    return 11*PLANE*(col//32)+row*32+col%32


def fixture(p, arm):
    rng = Random(20261221403+p.a-1)
    bound = int(GUARD*p.s*T)
    c = [rng.randint(-bound, bound) for _ in range(LENGTH)]
    c[:7] = [bound, -bound, 0, 1, -1, 0, 0]
    draws = array("H", (rng.randrange(8192)*8+4 for _ in range(LENGTH)))
    draws[0] = draws[-2] = 4
    draws[1] = draws[-1] = 65532
    data = array("i", [0])*(11*LENGTH)
    assert data.itemsize == 4 and draws.itemsize == 2
    order = [p.variable.index(q) for q in CASES[p.s][0]]+list(range(5, 11))
    for i, row in enumerate(inputs(p, arm, c, rng)):
        index = offset(i)
        for j, k in enumerate(order):
            data[index+j*PLANE] = row[k]
    return data.tobytes()+draws.tobytes(), (c, order)


def verify(p, arm, data, coefficients, order):
    # Decode the first six residues by successive exact lifts, independently
    # of the device's two projections. Then verify all eleven physical words.
    inverse = [R**2 % q for q in p.primes] if arm == "direct" else [
        pow(w, -1, q) for w, q in zip(p.scale, p.primes, strict=True)]
    product, steps = 1, []
    for k in order[:6]:
        q = p.primes[k]
        steps.append((product, q, pow(product, -1, q)))
        product *= q
    assert product > 2*p.radix
    differences = []
    for i, c in enumerate(coefficients):
        residues = []
        slot = offset(i)
        for j, k in enumerate(order):
            word, q = data[slot+j*PLANE], p.primes[k]
            enlarged = arm in ("raw", "shift") and k < 5
            assert 16*abs(word) < (17 if enlarged else 16)*q
            residues.append(word*inverse[k] % q)
        x = 0
        for j, (m, q, inv) in enumerate(steps):
            x += m*((residues[j]-x)*inv % q)
        x = center(x, product)
        assert abs(x) <= p.radix
        assert all(x % p.primes[k] == residues[j] for j, k in enumerate(order))
        differences.append(512*p.a*c-x)

    # If differences = (B-J)t, then the two lowest equations determine
    # t[-1] modulo B². The prior at zero is the negative of the last term.
    b = p.radix
    assert 2*(max(map(abs, differences))+b) < b*b*(b-1)
    prior = center(-differences[0]-b*differences[1], b*b)
    outgoing = prior
    for delta in differences:
        outgoing, remainder = divmod(delta+outgoing, b)
        assert not remainder
    assert outgoing == -prior
    return tuple(data[-3:])


def check(folder, plans, arm):
    binary = folder/"replay"
    run(["clang++", "-std=c++17", "-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all",
         "-Wall", "-Wextra", "-Werror", "-I", folder, "-I", ROOT, ROOT/HOST, "-o", binary],
        check=True, timeout=30)
    packets, cases = zip(*(fixture(p, arm) for p in plans), strict=True)
    result = run([binary], input=b"".join(packets), capture_output=True, timeout=15)
    if result.returncode:
        raise RuntimeError(result.stderr.decode())
    output = memoryview(result.stdout).cast("i")
    stride = 11*LENGTH+3
    assert len(output) == 2*stride
    for j, (p, case) in enumerate(zip(plans, cases, strict=True)):
        faults = verify(p, arm, output[j*stride:(j+1)*stride], *case)
        assert min(faults) > 0
        print(arm, p.a, "digits, changed words for f, h, low", LENGTH, *faults)


def study():
    for s in CASES:
        print("Grid endpoint", s)
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            layout = setup(folder, s)
            source(folder)
            for arm in ("direct", "three", "raw", "shift"):
                plans = configure(folder, s, layout, arm)
                check(folder, plans, arm)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    study()
