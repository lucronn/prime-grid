"""Two actual-length octet squares with sparse independent integer checks."""

from array import array
from collections import Counter
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_aligned_octet_shift as layout
import gfn_discovery_direct_host as host
import gfn_discovery_direct_kernel as kernel
import gfn_discovery_direct_short as short
from gfn_discovery_direct_gain import BLOCK, FIXED, GUARD, HIGH, N, R, SHIFT, T, TABLE, center
from gfn_five_sources import _replace

ROOT = kernel.ROOT
SEED = 20261221501
ZERO = (0,)*11


def prepare(folder, s):
    kernel.setup(folder, s)
    plans = kernel.configure(folder, s, layout.source(False), "shift")
    source = layout.vector.host_source(layout.octet.host_source()).split("#ifdef DITHER_COMBINED")[0]
    source = _replace(source, "namespace {", "namespace transform {")
    (folder/"octet_host.hpp").write_text(source)

    ring = (ROOT/kernel.RING).read_text()
    ring = _replace(ring, 'asm volatile("barrier.sync 2, 512;" ::: "memory");', 'return;')
    (folder/kernel.RING).write_text(ring)
    emulator = (ROOT/host.HOST).read_text().split("template<int A>\nvoid replay()")[0]
    emulator = _replace(emulator, "std::array<U,fields*length>", "std::vector<U>")
    emulator = _replace(emulator, "std::array<uint16_t,length>", "std::vector<uint16_t>")
    emulator = _replace(emulator, "groups==2 && tiles==4", "groups==32 && tiles==128")
    (folder/"cooperative_host.hpp").write_text(emulator+"} // namespace\n")
    return plans


def build(folder):
    plans = prepare(folder, HIGH)
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         Path(__file__).with_suffix(".cpp"), "-o", folder/"chain"], check=True, timeout=30)
    return plans


def fixture(p, order):
    assert N == 1 << 21 and p.factors[-1] == 29
    rng = Random(SEED)
    b = p.radix
    points = [0, 1, 31, 32, 4095, 4096, 65535, 65536, N//2-1, N//2, N-2, N-1]
    digits = {i: rng.randint(-b, b) for i in points}
    digits[31], digits[4096] = b, -b
    rows = {i: [center(x*z, q) for z, q in zip(p.scale, p.primes, strict=True)]
            for i, x in digits.items()}
    for i, sign in ((33, 1), (N-3, -1)):
        rows[i] = [sign*q for q in p.variable]+[0]*6
    packet = array("i", [len(rows)])
    assert packet.itemsize == 4
    for i in sorted(rows):
        packet.append(i)
        packet.extend(rows[i][j] for j in order)
    return packet.tobytes(), digits


def records(words, order, draws):
    rows = {}
    last = -1
    while (i := next(words)) != -1:
        assert last < i < N
        last = i
        for at in (i, (i+1) % N):
            draw = next(words)
            assert 4 <= draw <= TABLE-4 and draw % 8 == 4
            assert draws.setdefault(at, draw) == draw
        row = list(ZERO)
        for j in order:
            row[j] = next(words)
        assert any(row)
        rows[i] = row
    return rows


def convolution(digits):
    c = Counter()
    for i, x in digits.items():
        for j, y in digits.items():
            k = i+j
            c[k % N] += x*y if k < N else -x*y
    assert max(map(abs, c.values())) < GUARD*HIGH*T
    return {i: x for i, x in c.items() if x}


def inverse_check(p, c, rows):
    assert rows.keys() == c.keys()
    wrong = 0
    for j, q in enumerate(p.primes):
        weight = (N//8)*p.scale[j]**2*pow(R, -1, q) % q
        for i, row in rows.items():
            assert abs(row[j]) <= short.word_limit(q) < q
            assert (row[j]-c[i]*weight) % q == 0
            wrong += (row[j]-4*c[i]*weight) % q != 0
    assert wrong
    return wrong


def decode(p, rows):
    steps = []
    prefix = 1
    for q, z in zip(p.primes, p.scale, strict=True):
        steps.append((q, pow(z, -1, q), prefix, pow(prefix, -1, q)))
        prefix *= q
    group = steps[6][2]
    assert group > 2*p.radix
    digits = {}
    for i, row in rows.items():
        x = 0
        for j, (q, inverse, m, inv_m) in enumerate(steps):
            assert 16*abs(row[j]) < (17 if j < 5 else 16)*q
            if j < 6:
                x += m*((row[j]*inverse-x)*inv_m % q)
        x = center(x, group)
        assert abs(x) <= p.radix and x
        assert all((w*inv-x) % q == 0 for w, (q, inv, _, _) in zip(row, steps, strict=True))
        digits[i] = x
    return digits


def shifted(values, i):
    return values.get(i-1, 0) if i else -values.get(N-1, 0)


def carry_check(delta, b):
    """Exact signed carry, skipping only provably empty interior intervals."""
    assert 2*max(map(abs, delta.values())) < (b-1)*b**2
    prior = center(-delta.get(0, 0)-b*delta.get(1, 0), b*b)
    carry = prior
    position = 0
    for i in sorted(delta):
        while position < i and carry:
            carry, rem = divmod(carry, b)
            assert not rem
            position += 1
        carry, rem = divmod(delta[i]+carry, b)
        assert not rem
        position = i+1
    while position < N and carry:
        carry, rem = divmod(carry, b)
        assert not rem
        position += 1
    assert carry == -prior
    return prior


def reduce_word(x, q):
    low = center(x*pow(q, -1, R), R)
    value, residue = divmod(x-low*q, R)
    assert not residue
    return value


def projection_check(p, c, inverse, digits, draws):
    """Use ordinary products and recover the CRT level by exact division."""
    remainder, projected, sent = {}, {}, {}
    for i, row in inverse.items():
        r = sum(x*m for x, m in zip(row[:5], p.parts, strict=True))
        quotient, residue = divmod(c[i]-r, p.s)
        assert not residue
        remainder[i] = quotient
        projected[i] = [reduce_word(sum(x*w for x, w in zip(row[:5], weights, strict=True)), q)
                        for q, weights in zip(FIXED, p.rows, strict=True)]
        sent[i] = [x-y for x, y in zip(row[5:], projected[i], strict=True)]
    h, levels = {}, []
    support = set(c) | {(i+1) % N for i in c}
    for i in support:
        previous = sent.get((i-1) % N, ZERO[:6])
        v = [reduce_word(x*center(p.radix, q)+(f if i else -f), q)
             for x, q, f in zip(projected.get(i, ZERO[:6]), FIXED, previous, strict=True)]
        d = SHIFT*(c.get(i, 0)-p.s*remainder.get(i, 0))+shifted(remainder, i)
        lift, residual = divmod(d-sum(x*m for x, m in zip(v, p.cofactors, strict=True)), T)
        assert not residual and abs(lift) <= 31
        levels.append(abs(lift))
        scaled = lift*(p.whole*BLOCK+p.frac)*BLOCK
        scaled += sum(x*(u*BLOCK+l) for x, u, l in zip(v, p.hi, p.lo, strict=True))
        assert abs(scaled*p.radix-p.a*d*BLOCK**2)*TABLE < 4*p.radix*BLOCK**2
        h[i] = (scaled+draws[i]*(BLOCK**2//TABLE))//BLOCK**2
        assert abs(h[i]) <= 10_034_966

    t = {i: p.a*remainder.get(i, 0)+h[i] for i in support}
    delta = {i: SHIFT*p.a*c.get(i, 0)-digits.get(i, 0) for i in c.keys() | digits.keys()}
    for i in delta.keys() | support | {(i+1) % N for i in support}:
        assert delta.get(i, 0) == p.radix*t.get(i, 0)-shifted(t, i)
    prior = carry_check(delta, p.radix)
    assert prior == -t[N-1] != 0
    assert remainder[N-1] and h[N-1]
    damaged = delta.copy()
    damaged[0] += 2*prior
    try:
        carry_check(damaged, p.radix)
    except AssertionError:
        return max(levels), len(support)
    raise AssertionError("missing negacyclic edge went undetected")


def restart(p, rows, digits):
    # Preserve physical index zero and the seam. Deletions only shorten
    # zero intervals outside the combined radius of the three local maps.
    active = set(rows) | {0}
    indices = sorted({(i+j) % N for i in active for j in range(-4, 5)})
    image = [rows.get(i, ZERO) for i in indices]
    values = [digits.get(i, 0) for i in indices]
    counts = Counter()
    fresh = short.bridge(p, image, values, Random(SEED+3), counts)
    updated = {i: x for i, x in zip(indices, fresh, strict=True) if x}
    for j, i in enumerate(indices):
        if (i-indices[j-1]) % N > 1:
            assert fresh[j-1] == fresh[j] == 0
    delta = {i: digits.get(i, 0)-updated.get(i, 0) for i in indices}
    carry_check(delta, p.radix)
    assert any(delta.values())
    corrupted = list(image)
    damaged = indices.index(N-1)
    corrupted[damaged] = list(image[damaged])
    corrupted[damaged][-1] ^= 1
    try:
        short.bridge(p, corrupted, values, Random(SEED+3), Counter())
    except ValueError as exc:
        assert str(exc) == "inconsistent residue"
    else:
        raise AssertionError("damaged boundary escaped verification")
    print("Checked halo, fresh nonzero, changed digits, draw counts",
          len(indices), len(updated), sum(x != 0 for x in delta.values()), dict(counts))


def replay(folder):
    plans = build(folder)
    first = plans[0]
    order = [first.primes.index(q) for q in kernel.CASES[HIGH][0]+FIXED]
    payload, digits = fixture(first, order)
    result = run([folder/"chain"], input=payload, stdout=-1, check=True, timeout=60)
    words = iter(memoryview(result.stdout).cast("i"))
    for p in plans:
        draws = {}
        inverse, rows = records(words, order, draws), records(words, order, draws)
        c = convolution(digits)
        wrong = inverse_check(p, c, inverse)
        digits = decode(p, rows)
        peak, projected = projection_check(p, c, inverse, digits, draws)
        print("Multiplier, inverse and emitted supports, projected, peak lift, wrong scale",
              p.a, len(c), len(digits), projected, peak, wrong)
    assert next(words, None) is None
    restart(p, rows, digits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
