"""Transpose the 31-bit interval over the extended Proth progression."""

from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

from proth_diffusion_extension import (
    COUNT, EXPONENT, FIRST, HERE, QUADRATIC_SHA, WIDE, WIDE_SHA, clear, cross_masks,
    ctx, fmpz, np, prime_stats, quadratic_hits, scan, selected, survivors, update_quadratic,
    verify_quadratic, wide_mask,
)
from proth_eta_band31 import DIGEST, FILE, trial_support


def native(source, mask, *options):
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"probe"
        run(["c++", "-O3", "-std=c++17", "-Wall", "-Wextra", HERE/source, "-o", exe],
            check=True)
        start = perf_counter()
        result = run([exe, *options], input=memoryview(mask), capture_output=True, check=True)
        print("Native", source, options, round(perf_counter()-start, 4), "seconds", flush=True)
        return result.stdout, result.stderr


def sieve30(merge=False):
    raw = wide_mask(False)
    tail, primes = scan(raw)
    trial = np.frombuffer(raw, dtype=np.uint8).copy()
    trial[:COUNT//8] = np.frombuffer(trial_support(), dtype=np.uint8)
    clear(trial, tail)
    assert survivors(trial) == 5_438_811+17_473_554-1_164_410
    if not merge:
        return trial, None, None
    wide, other = cross_masks()
    clear(wide, tail)
    update_quadratic(other, tail, primes)
    assert sha256(wide).hexdigest() == WIDE_SHA and sha256(other).hexdigest() == QUADRATIC_SHA
    assert not (wide & ~trial).any()
    return trial, wide, other


def sieve31(trial):
    raw, stats = native("proth_eta_band34.cpp", trial, "--wide-31")
    counts = tuple(map(int, stats.split()))
    assert counts == tuple(a-b for a, b in zip(prime_stats(1 << 31), prime_stats(1 << 30)))
    assert sha256(raw).hexdigest() == "ae97451c6b773620aa607f62ae8c4f6ea388633bee78908b271815dbc976ab32"
    words = np.frombuffer(raw, dtype="<u8")
    t, p = words % WIDE, words // WIDE
    assert (p[1:] > p[:-1]).all() and 1 << 30 < p[0] and p[-1] < 1 << 31
    assert selected(trial, t).all()
    prefix = t < COUNT
    old = np.column_stack((t[prefix], p[prefix])).astype("<u4")
    assert sha256(old).hexdigest() == DIGEST and old.tobytes() == FILE.read_bytes()
    # Independently check every recorded prime and the original congruence.
    assert all(fmpz(q).is_prime() for q in p.tolist())
    for start in range(0, len(p), 1 << 16):
        piece = slice(start, start+(1 << 16))
        q = p[piece]
        value = np.ones_like(q)
        for bit in bin(EXPONENT)[2:]:
            value = value*value % q
            if bit == "1":
                value = 2*value % q
        assert ((1+(2+3*t[piece])*value) % q == 0).all()
    print("Primes examined, sum", *counts)
    print("All records, prefix, extension, distinct extension hits, SHA",
          len(t), len(old), int((~prefix).sum()), len(np.unique(t[~prefix])), sha256(raw).hexdigest())
    clear(trial, t)
    assert sha256(trial).hexdigest() == "8daf53a7c33b619f70f4ef5122349680eeea67fe93650e2c89f0a9632c88a717"
    print("31-bit trial mask", survivors(trial), sha256(trial).hexdigest())
    return t, p


def merge31(wide, other, t, p):
    present = selected(wide, t)
    assert (t[present] >= COUNT).all()
    hits = np.unique(t[present])
    clear(wide, hits)
    print("New wide records and labels", int(present.sum()), len(hits),
          list(zip(t[present][:3].tolist(), p[present][:3].tolist())))
    # The prefix records were already transferred to this family.
    extra = t >= COUNT
    pairs = quadratic_hits(other, p[extra], 2+3*t[extra])
    verify_quadratic(pairs)
    positions = sorted({i for i, q in pairs})
    other[positions] = 0
    print("New quadratic pairs and labels", len(pairs), len(positions), pairs[:3])
    indices = 29*(FIRST+6*np.arange(367))**2//3
    assert indices[-1] < WIDE <= 29*(FIRST+6*367)**2//3
    assert np.array_equal(selected(wide, indices), other[:367])
    common = int(other[:367].sum())
    total = survivors(wide)+int(other.sum())-common
    assert sha256(wide).hexdigest() == "58629efd084660bfa9951abe9f01aeb29d80be95bddea02af9cffed484fee528"
    assert sha256(other).hexdigest() == "e55612c4de3783b17d85e263e1d89ee9028c5e17fb909da9c6fa5ba0854bb524"
    assert common == 67 and total == 31_757_309
    print("Wide remaining, SHA", survivors(wide), sha256(wide).hexdigest())
    print("Quadratic remaining, SHA", int(other.sum()), sha256(other).hexdigest())
    print("Overlaps, distinct remaining, new distinct eliminations", common, total, 32_284_884-total)
    return wide, other


def merged_masks():
    trial, wide, other = sieve30(merge=True)
    t, p = sieve31(trial)
    return merge31(wide, other, t, p)


if __name__ == "__main__":
    ctx.threads = 1
    merged_masks()
