"""Decode the first positive inverse-series probe with a 55-read budget."""
from ctypes import CDLL, c_int
from hashlib import sha256
from itertools import islice
from math import comb, factorial, isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, nmod_poly

from grid_run_locator import clean_labels, mixing, response
from grid_run_trigger import MAX_READS as PREVIOUS
from proth_eta import COUNT, LIMIT, POSSIBLE, mask_check, replay_sieve
from proth_interval_budget import YEAR, TEST

BLOCK = 1 << 15
BLOCKS = COUNT // BLOCK
OFFSETS = (10914, 21790, 10874, 10855)
HEIGHT = 768
PERIOD = 1024
WINDOW = 740
TRIGGERS = 45
AFTER = 21
MAX_READS = 55
DIGEST = "e15c244b256759eea0eb7d8fa7e71852e613c1b6105a634c3b053e6a2393ef0f"


def schedule():
    """Return the trigger block, offset, and inclusive range of its response code."""
    for i in range(TRIGGERS):
        regular = (BLOCKS-AFTER)*(i+1)//33-1
        compact = BLOCKS-AFTER-TRIGGERS+i
        p = min(regular, compact)
        width = min(31, MAX_READS-i-1)
        hi = p+min(width, AFTER)
        yield p, OFFSETS[i % len(OFFSETS)], hi-width, hi


def index(p, u):
    """The requested scalar is X_j, at series index (3*j+2)*2^m-16."""
    return (p+1)*BLOCK-1-u


def locate(read, table_for):
    """Call read(j) for exact X_j, and table_for(i) only for the fired trigger."""
    for i, (p, u, lo, hi) in enumerate(schedule()):
        if not read(index(p, u)):
            continue
        key = 1 << (p-lo)
        for q in range(lo, hi+1):
            if q != p:
                key |= read(index(q, u)) << (q-lo)
        codes, labels = table_for(i)
        pos = np.searchsorted(codes, key)
        if pos < len(codes) and int(codes[pos]) == key:
            return int(labels[pos])
        return None
    return None


def build(folder):
    binary = Path(folder) / "scalar.so"
    run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-shared", "-fPIC",
         str(Path(__file__).with_suffix(".cpp")), "-o", str(binary)], check=True)
    native = CDLL(str(binary))
    labels = np.ctypeslib.ndpointer(np.uint32, ndim=1, flags="C_CONTIGUOUS")
    bits = np.ctypeslib.ndpointer(np.uint64, flags="C_CONTIGUOUS")
    native.power.argtypes = [bits, c_int, c_int]
    native.power.restype = None
    native.encode.argtypes = [labels, labels, *([c_int]*6), bits, bits]
    native.encode.restype = None
    return native


def impulse(native, u):
    """Transpose A[age,residue] into a packed vector for each residue."""
    data = np.empty(HEIGHT*BLOCK//64, np.uint64)
    native.power(data, len(data), 3*u+1)
    raw = np.unpackbits(data.view(np.uint8), bitorder="little")
    raw[u:] = raw[:-u].copy()
    raw[:u] = 0
    arr = raw.reshape(HEIGHT, BLOCK)[:, ::-1]
    assert np.array_equal(arr[:2], response(BLOCK, 2, u))
    return np.packbits(arr.T, axis=1, bitorder="little").copy(order="C").view(np.uint64)


def coefficients():
    """Mask bit b at (phase,age) equals [z^(age-b)] R(z)^(-3*(phase+1))."""
    masks = np.empty((PERIOD, HEIGHT, HEIGHT//64), np.uint64)
    for p, shifts in enumerate(mixing(PERIOD)):
        m = 1
        row = bytearray()
        for age in range(HEIGHT):
            if age:
                m = (m << 1) | (age in shifts)
            row.extend(m.to_bytes(HEIGHT//8, "little"))
        masks[p] = np.frombuffer(row, np.uint64).reshape(HEIGHT, -1)
    return masks


def inputs(native):
    raw = replay_sieve(mask_check()).to_bytes(COUNT//8, "little")
    bits = np.unpackbits(np.frombuffer(raw, np.uint8), bitorder="little")
    possible = np.flatnonzero(bits).astype(np.uint32)
    del bits
    clean = clean_labels()[possible].astype(bool)
    assert len(possible) == POSSIBLE
    planes = {u: impulse(native, u) for u in OFFSETS}
    return native, planes, coefficients(), possible, clean


def tables(native, planes, masks, possible, clean):
    """One clean representative per response code and a forbidden-set bound."""
    live = np.ones(len(possible), bool)
    for p, u, lo, hi in schedule():
        start = np.searchsorted(possible, max(0, p-WINDOW+1)*BLOCK)
        end = np.searchsorted(possible, (hi+1)*BLOCK)
        active = np.flatnonzero(live[start:end])+start
        labels = possible[active]
        codes = np.empty_like(labels)
        assert 0 <= lo <= p <= hi < BLOCKS and hi-lo < 32
        assert hi-int(labels[0])//BLOCK < HEIGHT
        native.encode(labels, codes, len(labels), BLOCK, PERIOD, HEIGHT,
                      lo, hi, planes[u], masks)
        # A label with no previous trigger and all response bits zero is
        # harmless on this branch. All labels beyond "end" are harmless too.
        forbidden = int(end)-np.count_nonzero(codes == 0)
        fired = ((codes >> (p-lo)) & 1) != 0
        live[active[fired]] = False
        candidates = fired & clean[active]
        keys, first = np.unique(codes[candidates], return_index=True)
        yield (keys, labels[candidates][first]), forbidden, int(candidates.sum())


def table_for(i, data):
    """Build just the selected table and the earlier trigger exclusions."""
    table, _, _ = next(islice(tables(*data), i, None))
    return table


def plant(planes, i, table, t):
    """Exercise the public decoder with scalar, unpacked mixing at a supplied hit."""
    birth, residue = divmod(t, BLOCK)
    calls = 0

    def read(j):
        nonlocal calls
        calls += 1
        p, r = divmod(j, BLOCK)
        age = p-birth
        if age < 0:
            return 0
        assert age < HEIGHT
        row = int.from_bytes(planes[BLOCK-1-r][residue].tobytes(), "little")
        bit = (row >> age) & 1
        for shift in mixing(PERIOD)[p % PERIOD]:
            if shift > age:
                break
            bit ^= (row >> (age-shift)) & 1
        return bit

    def supplied(which):
        assert which == i
        return table

    assert locate(read, supplied) == t
    assert calls <= MAX_READS
    return calls


def check_mixing():
    """Separate positive-power expansion, including phases after the wrap."""
    theta = np.zeros(HEIGHT, np.uint8)
    for a in range(1, isqrt(3*HEIGHT-2)+1):
        if a % 3:
            theta[a*a//3] = 1
    r = nmod_poly(theta.tolist(), 2)
    phases = {q for _, _, lo, hi in schedule() for q in range(lo, hi+1)}
    for p in sorted(phases):
        direct = r.pow_trunc((-3*(p+1)) % PERIOD, HEIGHT)
        assert direct[0] == 1
        assert tuple(i for i in range(1, HEIGHT) if direct[i]) == tuple(
            i for i in mixing(PERIOD)[p % PERIOD] if i < HEIGHT)
    print("Independently checked mixing blocks", len(phases))


def probability(counts):
    """Disjoint single-designated-hit events in the original 28-bit model."""
    ctx.prec = 144
    low, high = arb(149)/10**9, arb(151)/10**9
    main = sum(c*low*(1-high)**(u-1) for c, u in counts)
    mu = POSSIBLE*high
    loss = mu**13/factorial(12)
    for d in range(0, 12, 2):
        loss += mu**(d+1)*comb(d+1, 2)/(factorial(d)*(LIMIT-d-2))
    risk = arb(POSSIBLE)/(7*LIMIT)
    lower = main-loss-risk
    print("Comparison, joint allowance, square risk, modeled lower",
          *(float(x) for x in (main, loss, risk, lower)))
    assert lower > arb("0.50080679")


def verify(data):
    counts = []
    calls = []
    detected = 0
    for i, (table, forbidden, eligible) in enumerate(tables(*data)):
        codes, representatives = table
        counts.append((len(codes), forbidden))
        detected += eligible
        for pos in (0, len(codes)//2, -1):
            calls.append(plant(data[1], i, table, int(representatives[pos])))
    assert locate(lambda j: 0, None) is None
    assert len(counts) == TRIGGERS
    assert sha256(np.asarray(counts, "<u4").tobytes()).hexdigest() == DIGEST
    assert (detected, sum(c for c, _ in counts)) == (5541330, 5428078)
    assert max(calls) == MAX_READS
    print("Clean triggers, certified representatives", detected, sum(c for c, _ in counts))
    print("Planted labels, maximum observed reads", len(calls), max(calls))
    probability(counts)


def budget():
    probes = []
    path_costs = []
    for p, u, lo, hi in schedule():
        probes.append(3*index(p, u)+2)
        path = probes+[3*index(q, u)+2 for q in range(lo, hi+1) if p != q]
        assert len(path) <= MAX_READS and len(path) == len(set(path))
        assert all(k % BLOCK in (25, 165, 145, 202) for k in path)
        path_costs.append(sum(k.bit_count() for k in path))
    assert (probes[0], max(path_costs)) == (5963801, 595)
    print("Initial k, total set bits on all triggers, worst path", probes[0],
          sum(k.bit_count() for k in probes), max(path_costs))
    print("Old reads, new reads, available seconds per scalar",
          PREVIOUS, MAX_READS, (YEAR-1000-TEST-564000)/MAX_READS)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert np.little_endian and HEIGHT % 64 == 0 and HEIGHT <= PERIOD
    ctx.threads = 1
    start = process_time()
    budget()
    check_mixing()
    with TemporaryDirectory() as folder:
        verify(inputs(build(folder)))
    print("CPU seconds excluding subprocesses", round(process_time()-start, 3))
