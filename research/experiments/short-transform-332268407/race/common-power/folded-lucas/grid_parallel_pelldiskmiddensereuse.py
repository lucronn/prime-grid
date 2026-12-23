"""Project saved divisors onto the dense Proth row and check the exact label overlap."""

import ctypes
import gzip
import zlib
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pelldiskmiddense import (
    SIZE,
    Q,
    R,
    T,
    Z,
    field_and_filter,
    propose,
    read_tags,
    tail_from_remainder,
    word_from_poly,
)
from grid_parallel_pelldiskmiddensecheck import classify
from grid_parallel_pelldiskmiddenseimplicit import EXPECTED
from grid_scalar_double import compile_native
from grid_strip_holdout import small_primes
from proth_cm58wraplogarchive import (
    ARTIN,
    CM,
    SHIFT,
    WALK,
    WITNESSES,
    cyclotomic,
    gfn_tables,
    mersenne,
)
from proth_cm58wraplogreuse import (
    BAND,
    BAND31,
    BAND34,
    COUNT,
    DIGEST31,
    DIGEST34,
    EXPONENT,
    HERE,
    PAIRED_SHA,
    RECORD_DIGEST,
    TAG,
    WIDE,
    clear,
    proth_root,
    survivors,
    wide_mask,
)
from sieve import BASE, prime_stats

TRIAL = "d4ee64fb6dbcdbb485cffbb11f9af1488fe3f835c14ae026c6ed8f4de6f5541b"


def load(name, digest, dtype="<u4"):
    data = (HERE / name).read_bytes()
    assert sha256(data).hexdigest() == digest, name
    return np.frombuffer(data, dtype=dtype)


def nearby():
    """Supply the old coefficient h=-2^(-332192807) from the source label."""
    for path, digest in ((BAND, RECORD_DIGEST), (BAND31, DIGEST31)):
        t, p = load(path, digest).reshape(-1, 2).T
        yield path.stem, p, 2 + 3 * t
    data = load(BAND34, DIGEST34, "<u8")
    yield BAND34.stem, data // COUNT, 2 + 3 * (data % COUNT)
    data = load(
        "grid_joint_diagonals.u64le",
        "1ba8e9e2fac4be002ff345347af2a37509600985fcda1f8b9f6b0fd19c8c00a6",
        "<u8",
    )
    p = data // SIZE
    h = 1 + 3 * (data % SIZE)
    yield "joint", p, (h + (h & 1) * p) >> 1

    data = load("paired_band.u32le", PAIRED_SHA).reshape(-1, 2)
    for first in range(0, len(data), 1 << 17):
        i, p = data[first : first + (1 << 17)].T.astype(np.uint64)
        plus = i >= TAG
        h = p - 2 * (BASE + 6 * i) % p
        h[plus] = proth_root(i[plus] - TAG, p[plus])
        yield "paired", p, h
    data = load(
        "grid_proth_mix31.u64le",
        "88e00b46ee4431abed8b48b8eee8bb70fcc234b43036221f48b408fb1627a895",
        "<u8",
    )
    p = data // SIZE
    yield "Riesel31", p, p - 2 * (BASE + 6 * (data % SIZE)) % p
    old = list(WITNESSES.items()) + ARTIN + SHIFT + WALK + CM
    t, p = np.array(old, dtype=np.uint64).T
    yield "targeted", p, 2 + 3 * t
    path = HERE / "grid_proth_mixdepth.csv"
    assert (
        sha256(path.read_bytes()).hexdigest()
        == "22de840cf26a6151e60fc11416060b9b35ec0c8ed13de4a23c882e08e36ffb4b"
    )
    sign, i, p = np.loadtxt(path, skiprows=1, delimiter=",", dtype=np.int64).T
    h = np.where(sign == 1, 2 + 3 * i, -2 * (BASE + 6 * i)) % p
    yield "depth", p, h


def pixel_archives():
    """Read norms, prime pixels and their independent follow-up records."""
    for name, digest in (
        (
            "grid_record_normhits",
            "1d9e3057a34b9b72a7df959bf988f7a6e733b13a8fedd3a21038c573eec3ddde",
        ),
        (
            "grid_proth_windows",
            "29ce52d915f54376c362c3821c66435bbd50176b192e60298e175535224a81ee",
        ),
        (
            "grid_parallel_sqprune",
            "b98a5dbcfc0e72a5410d7bc502a33ab018a3d8d4c32a0e7113fbf65e8911a97a",
        ),
        (
            "grid_parallel_sqselect",
            "082bb06531761ba1bbb0bdccc238510e1825a4e6963fb7bfa4cc5175ac69288a",
        ),
        (
            "grid_parallel_sqreplicate",
            "3427ba5cbd59e1509b87bc62940ad10e0916b6e8c0b3deee81b96029116720cc",
        ),
        (
            "grid_parallel_sqcomplement",
            "69f39f8d90eda10bad5a42517033db2b04aaf549845a288902730d09ce02aa02",
        ),
    ):
        p = load(name + ".u32le", digest)[1::2]
        yield name, np.unique(p[p > T])
    p = load(
        "grid_eisenstein_150m.bin",
        "10959fe52dd8736ac87b2df1ff4516dfa2495c74b6e47c6d311da390205403c5",
    )[2::3]
    yield "Eisenstein", np.unique(p[p > T])
    p = load(
        "grid_sphere_cross.bin",
        "c2b06683fe232b2db9d588060d69505da20fff2938b26ef412a23007e4f7ccb6",
        [("j", "<i4"), ("prime", "<u8")],
    )["prime"]
    yield "sphere", np.unique(p[p > T])
    for name, digest in (
        (
            "midpoints",
            "70a0db6995d017fa7e4a3544d2dae9adb6be4593cde96e09a3902e06ad800629",
        ),
        (
            "neighbor",
            "1a1e4deaa515c60f70cea6bff9e5a02d23d4cde2ff85fd0dd412f105cf9f6142",
        ),
        (
            "extension",
            "69f746cb0a126762e83f7dcb2eb804dc2be80600c8f6defcda78f4cee0dc762a",
        ),
    ):
        path = HERE / f"grid_record_{name}.csv.gz"
        assert sha256(path.read_bytes()).hexdigest() == digest
        columns = (1,) if name == "extension" else (0, 2)
        with gzip.open(path) as source:
            data = np.loadtxt(
                source, dtype=np.uint32, delimiter=",", usecols=columns, skiprows=1
            )
        yield name, np.unique(data[data > T])


def project(native, mask, p, h=None):
    """Project into the full row, including the possible second position when p<H."""
    p = np.ascontiguousarray(p, dtype=np.uint64)
    if not len(p):
        return []
    assert p.min() > T and p.max() < 1 << 54
    j = np.zeros_like(p) if h is None else np.array(h, dtype=np.uint64, copy=True)
    assert p.shape == j.shape and j.flags.c_contiguous
    native(len(p), p, j)
    assert np.all(j < p)
    pairs = []
    for labels in (j, j + p):
        inside = labels < SIZE
        candidates, primes = labels[inside], p[inside]
        live = ((mask[candidates >> 3] >> (candidates & 7)) & 1) != 0
        if live.any():
            selected = np.column_stack((candidates[live], primes[live]))
            pairs.append(selected)
    return pairs


def verify(pairs):
    """Recheck every credit by direct powering modulo p² and an ordinary parity witness."""
    witnesses = [r for r in small_primes(512) if r > 5]
    powers = {r: pow(2, Q, r) for r in witnesses}
    checked = largest = 0
    for j0, p0 in pairs:
        j, p = int(j0), int(p0)
        assert 0 <= j < SIZE and p > T and fmpz(p).is_prime()
        k = 1 + 30 * j
        residue = (1 + k * pow(2, Q, p * p)) % (p * p)
        assert residue and residue % p == 0
        if p % 120 in (17, 113):
            checked += 1
            r = next(
                r
                for r in witnesses
                if pow(p * (1 + k * powers[r]), (r - 1) // 2, r) == r - 1
            )
            largest = max(largest, r)
    return checked, largest


def overlaps(mask):
    """Check exact label equality with the old 28-bit and joint 34-bit screens."""
    old = np.frombuffer(wide_mask(False), np.uint8)
    t = np.arange(10, WIDE, 320)
    j = np.arange(len(t))
    assert np.all(32 * (1 + 30 * j) == 2 + 3 * t)
    trial_hits = ((old[t >> 3] >> (t & 7)) & 1) == 0
    overlap = j[trial_hits]
    alive = ((mask[overlap >> 3] >> (overlap & 7)) & 1) != 0
    missing = overlap[alive]
    raw = zlib.decompress((HERE / "grid_joint_diagonals.bits.z").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "20ebfb5d31bef79bea18fc1c51037de1ee5c841215366fc195db98b0561ca525"
    )
    u = 2 * t[t < COUNT] + 1
    assert np.all(1 + 3 * u == 64 * (1 + 30 * j[: len(u)]))
    excluded = np.frombuffer(raw, np.uint8)
    joint_hits = ((excluded[u >> 3] >> (u & 7)) & 1) != 0
    extra = np.flatnonzero(joint_hits)
    current = ((mask[extra >> 3] >> (extra & 7)) & 1) != 0
    print("Exact 28-bit overlap, additional archived hits", len(t), len(missing))
    print("Joint 34-bit overlap, additional archived hits", len(u), int(current.sum()))
    return missing, extra


def restore():
    """Replay the original, fixed-limit trial and exact-valuation masks."""
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pelldiskmiddensecheck")
        data = run(["rtk", "proxy", exe], check=True, capture_output=True)
    print(data.stderr.decode().strip())
    initial = np.frombuffer(data.stdout, np.uint8, SIZE // 8)
    roots = [
        tuple(map(int, row.split())) for row in data.stdout[SIZE // 8 :].splitlines()
    ]
    trial, allowed = classify(Q, SIZE, initial, roots)[:2]
    assert sha256(trial).hexdigest() == TRIAL and survivors(trial) == 15_624_622
    assert (
        sha256(allowed).hexdigest()
        == "41eb01c0338059e94f967befe2aa87baafac6853e306a7254c8ca0ab6129e4f3"
    )
    return trial, allowed


def present(mask, labels):
    return ((mask[labels >> 3] >> (labels & 7)) & 1) != 0


def tail_bound():
    """Partial summation with the Rosser–Schoenfeld upper estimate for pi."""
    count = prime_stats(T)[0]
    assert count == 4_205_683
    assert arb(T).log() > arb(1_808_636) / 100_000
    u = Fraction(100_000, 1_808_636)
    first = u - u**2 + 2 * u**3
    second = u**2 - 2 * u**3 + 6 * u**4
    bound = Fraction(T, T - 1) * ((2 * first + 3 * second) / T - Fraction(count, T * T))
    cap = Fraction(7644, 10**13)
    assert bound < cap
    print("Per-label conditional square cap", float(bound))
    return cap


def model(clean, extras):
    """Compare two mean brackets and two pointwise bounds for the eight-mark read."""
    original_cap = Fraction(9_830_185, 10**16)
    tight_cap = tail_bound()
    high = Fraction(180, 10**9)
    second = Fraction(13, 10)
    half = Fraction(1, 2)
    for n in (15_624_622, clean):
        low_mean = n * Fraction(110, 10**9)
        high_mean = n * high
        for cap in (original_cap, tight_cap):
            f_cap = clean * cap
            g_cap = extras * (high + cap)
            flex = cap == tight_cap and n == clean
            if flex:
                a, b, charge = Fraction(26, 51), Fraction(3, 34), Fraction(10, 51)
            else:
                a, b, charge = Fraction(1, 2), Fraction(1, 12), Fraction(5, 24)
            assert a <= 6 * b and charge <= Fraction(1, 4)
            for x in range(1, 7):
                h = a * x - b * x * (x - 1)
                assert h <= (9 - x) * charge
                for f in range(9 - x):
                    assert h - Fraction(f, 4) <= Fraction(x, x + f)

            means = [low_mean, high_mean]
            if flex:
                means.extend(n * Fraction(v, 10**12) for v in (109865, 109866))
            bounds = [
                a * mu - b * second * mu**2 - f_cap / 4 - charge * g_cap for mu in means
            ]
            lower = min(bounds[:2])
            print("Mean population, cap, lower", n, float(cap), float(lower))
            if cap == original_cap:
                assert (lower > half) == (n != clean)
                continue
            assert lower == bounds[0] > half
            if flex:
                assert bounds[2] < half < bounds[3]
            # An equality distribution for the relaxed aggregate moment constraints.
            mu = low_mean
            residual = second * mu**2 - 2 * mu
            if flex:
                w5 = (5 * residual - 4 * g_cap) / 34
                w4 = (10 * g_cap - 4 * residual) / 34
                overflow4 = 5
            else:
                w5 = g_cap / 4
                w4 = (residual - 10 * w5) / 4
                overflow4 = 0
            w3 = (mu - 4 * w4 - 5 * w5) / 3
            assert w3 >= f_cap and min(w4, w5, 1 - w3 - w4 - w5) >= 0
            assert 6 * w3 + 12 * w4 + 20 * w5 == second * mu**2
            assert overflow4 * w4 + 4 * w5 == g_cap
            assert w3 - f_cap / 4 + (0 if flex else w4) == lower


def check_split(clean, possible):
    """Test the square contribution against both masks and the sparse decoder."""
    roots = np.arange(1, isqrt(1 + 30 * (SIZE - 1)) + 1)
    labels = (roots[roots**2 % 30 == 1] ** 2 - 1) // 30
    eligible = labels[present(clean, labels)]
    allowed = labels[present(possible, labels)]
    assert (len(labels), len(eligible), len(allowed)) == (8461, 1184, 1224)
    field = field_and_filter()
    for group in (labels, allowed, eligible):
        residue = sum((Z.pow_mod(int(j), R) for j in group), Z * 0)
        tail = tail_from_remainder(residue, SIZE)
        if group is labels:
            assert word_from_poly(tail) == EXPECTED
        try:
            read_tags(tail, SIZE, field)
        except ValueError:
            print("Rejected partial tail", len(group), hex(word_from_poly(tail)))
        else:
            raise AssertionError("Unexpected sparse decode of a partial answer")

    # The shortened false hit and a synthetic pair exercise the updated screen.
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pelldiskmiddense")
        flags = np.unpackbits(clean[:4], bitorder="little")
        false_hit = tail_from_remainder(Z**10, SIZE)
        pair = tail_from_remainder(Z**10 + Z**24, SIZE)
        assert propose(exe, field, flags, false_hit, Random(1)) is None
        assert propose(exe, field, flags, pair, Random(1)) == 24


def replay():
    assert EXPONENT + 5 == Q and SIZE == 1 << 27
    start = process_time()
    trial, mask = restore()
    print("Python seconds to restore trial mask", process_time() - start)
    start = process_time()
    archived, joint = overlaps(trial)
    with TemporaryDirectory() as folder:
        library = compile_native(
            folder, "grid_parallel_pelldiskmiddensereuse", "-shared", "-fPIC"
        )
        native = ctypes.CDLL(library).dense_roots
        vector = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1, flags="C_CONTIGUOUS")
        native.argtypes = [ctypes.c_uint64, vector, vector]
        native.restype = None
        all_pairs = []

        def process(name, data):
            blocks = []
            total = 0
            for p, h in data:
                blocks.extend(project(native, mask, p, h))
                total += len(p)
            if not blocks:
                print(name, total, 0)
                return
            pairs = np.unique(np.concatenate(blocks), axis=0)
            labels = np.unique(pairs[:, 0])
            clean = int(present(trial, labels).sum())
            clear(mask, labels)
            all_pairs.append(pairs)
            print(
                name,
                total,
                len(pairs),
                clean,
                len(labels) - clean,
                "seconds",
                round(process_time() - start, 3),
            )

        process("Nearby", ((p, h) for _, p, h in nearby()))
        for name, p in pixel_archives():
            process(name, [(p, None)])
        process("Mersenne", ((p, None) for _, p in mersenne(minimum=T)))
        process("Cyclotomic", ((p, None) for _, _, _, p in cyclotomic()))
        process("GFN", [(gfn_tables(), None)])

    pairs = np.concatenate(all_pairs)
    pairs = pairs[np.lexsort((pairs[:, 1], pairs[:, 0]))]
    labels = np.unique(pairs[:, 0])
    trial_pairs = pairs[present(trial, pairs[:, 0])]
    print(
        "Direct zeros, records, possible marks",
        len(labels),
        len(pairs),
        survivors(mask),
    )
    print(
        "First and last trial cases", trial_pairs[0].tolist(), trial_pairs[-1].tolist()
    )
    print("Signed witness checks, largest r", verify(pairs))
    print("Witness SHA-256", sha256(pairs.astype("<u8")).hexdigest())
    print("Remaining possible marks SHA-256", sha256(mask).hexdigest())
    print("Trial witness SHA-256", sha256(trial_pairs.astype("<u8")).hexdigest())
    clean = trial & mask
    print("Direct unresolved, SHA-256", survivors(clean), sha256(clean).hexdigest())
    missing = archived[present(clean, archived)]
    joint_only = joint[present(mask, joint)]
    assert not present(trial, joint_only).any()
    print(
        "Archived-only trial hits, additional joint zeros",
        len(missing),
        len(joint_only),
    )
    clear(mask, joint_only)
    clean = trial & mask
    clear(clean, missing)
    first = next(i for i, byte in enumerate(clean) if byte)
    byte = int(clean[first])
    first = 8 * first + (byte & -byte).bit_length() - 1
    print(
        "Full remaining, first, SHA-256",
        survivors(clean),
        first,
        sha256(clean).hexdigest(),
    )
    print(
        "All possible parity positions, SHA-256",
        survivors(mask),
        sha256(mask).hexdigest(),
    )
    print("Unresolved extras", survivors(mask & ~clean))
    print("Reuse CPU seconds", process_time() - start)
    assert len(labels) == 439_659 and len(pairs) == 441_100
    assert len(missing) == 4778 and len(joint_only) == 193
    assert (survivors(clean), survivors(mask), first) == (15_202_085, 16_008_667, 24)
    assert (
        sha256(pairs.astype("<u8")).hexdigest()
        == "6ca6aa6d4c3e74a2c0e6416b9610c8683042973c295a5afcd7b02cd57e89b3cf"
    )
    assert (
        sha256(clean).hexdigest()
        == "5eacebfe4a528451836a05767bab7d9d38718d7055028fb001e3d2094f9cf331"
    )
    assert (
        sha256(mask).hexdigest()
        == "746fb44a318ed43b4a91fbd08b0d9422e07c46ba3434ab7afbc65ac028507bde"
    )
    return clean, mask


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    clean, mask = replay()
    model(survivors(clean), survivors(mask & ~clean))
    check_split(clean, mask)
