"""Freeze cofactor diffusion on the extension, then obtain fresh divisor labels."""

from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

from proth_diffusion_cofactor import archive_model, chunks, ctx, extract, fmpz, np, score_actual
from proth_cm58wraplogcross import (
    FIRST, LIMIT, cross_masks, quadratic_hits, verify_quadratic,
)
from proth_cm58wraplogreuse import (
    BAND, COUNT, EXPONENT, HERE, RECORD_DIGEST, WIDE, clear, survivors, wide_mask,
)
from proth_eta_band import UPPER, prime_stats

SHARED = (28, 62, 66, 129, 186, 234, 265)
RANK_SHA = "e83d4a5249e534024e4e56c9f8c9d04b8b46cac20ce8eeb01d4e60f881515135"
PAIR_SHA = "e54fd5b6b055299f06caabf864940344b69786214de7ec686a24d1fb95309ab8"
WIDE_SHA = "43a9bdc4e3956c57ae63d3e5554e1143ff7f51083ee1d60d73c43a55aa799645"
QUADRATIC_SHA = "13b2908e84efbacef8f99499a50f946bfcf551eb5dc9d7ac920408d500e68d69"


def scan(raw):
    """Repeat the old prefix as a control and emit all hits in the extension."""
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"band"
        run(["c++", "-O3", "-std=c++17", "-Wall", "-Wextra",
             HERE/"proth_eta_band34.cpp", "-o", exe], check=True)
        start = perf_counter()
        result = run([exe, "--wide"], input=raw, capture_output=True, check=True)
        print("Native scan seconds", perf_counter()-start)
    stats = tuple(map(int, result.stderr.split()))
    assert stats == tuple(a-b for a, b in zip(prime_stats(UPPER), prime_stats(WIDE)))
    words = np.frombuffer(result.stdout, dtype=np.uint64)
    t, p = words % WIDE, words // WIDE
    assert np.all(p[1:] > p[:-1]) and WIDE < p[0] and p[-1] < UPPER
    prefix = t < COUNT
    prior = np.stack((t[prefix], p[prefix]), axis=1).astype("<u4")
    assert sha256(prior).hexdigest() == RECORD_DIGEST and prior.tobytes() == BAND.read_bytes()
    print("Prime count and sum", stats, "prefix records", len(prior))
    assert sha256(words[~prefix].astype("<u8")).hexdigest() == PAIR_SHA
    print("Extension records", int((~prefix).sum()), "SHA-256", PAIR_SHA)
    return t[~prefix], p[~prefix]


def selected(mask, t):
    return ((mask[t//8] >> (t%8)) & 1).astype(bool)


def verify(raw, t, p):
    """Check every witness by positive binary powering, independent of the lift."""
    packed = np.frombuffer(raw, dtype=np.uint8)
    assert selected(packed, t).all()
    assert all(fmpz(q).is_prime() for q in p.tolist())
    for piece in chunks(len(t)):
        primes = p[piece]
        residue = np.ones_like(primes)
        for bit in bin(EXPONENT)[2:]:
            residue = residue*residue % primes
            if bit == "1":
                residue = 2*residue % primes
        assert np.all((1 + (2 + 3*t[piece])*residue) % primes == 0)
    for i in SHARED:
        index = 29*(FIRST + 6*i)**2//3
        qs = p[t == index].tolist()
        assert qs and all((1+29*(FIRST+6*i)**2*pow(2, EXPONENT, q)) % q == 0 for q in qs)
        print("Shared", i, index, qs)


def update_quadratic(live, t, p):
    large = p > LIMIT
    pairs = quadratic_hits(live, p[large], 2 + 3*t[large])
    verify_quadratic(pairs)
    distinct = sorted({i for i, q in pairs})
    live[distinct] = 0
    assert sha256(live).hexdigest() == QUADRATIC_SHA
    print("Quadratic transferred pairs, new, remaining, SHA-256",
          len(pairs), len(distinct), int(live.sum()), sha256(live).hexdigest())


def extension_masks():
    start = process_time()
    wide, live = cross_masks()
    risk, control = archive_model()
    tail = wide[COUNT//8:]
    labels, codes = extract(tail, survivors(tail), COUNT)
    digest = sha256(labels)
    digest.update(codes.astype("<u2"))
    digest.update(risk.astype("<i8"))
    assert digest.hexdigest() == RANK_SHA
    print("Extension frozen before scanning", len(labels), digest.hexdigest(), flush=True)
    raw = wide_mask(False)
    t, p = scan(raw)
    verify(raw, t, p)
    keep = selected(wide, t)
    hits = np.unique(t[keep]).astype(np.uint32)
    hit = np.zeros(len(labels), dtype=bool)
    destinations = np.searchsorted(labels, hits)
    assert np.array_equal(labels[destinations], hits)
    hit[destinations] = True
    assert len(hits) == 1_109_072 and int(keep.sum()) == 1_146_212
    score_actual(codes, hit, risk, control)
    clear(wide, hits)
    assert sha256(wide).hexdigest() == WIDE_SHA
    for piece in chunks(len(labels)):
        assert np.array_equal(selected(wide, labels[piece]), ~hit[piece])
    print("All extension labels, fresh pairs, fresh labels", len(np.unique(t)),
          int(keep.sum()), len(hits))
    print("Example t, p", [(int(t[j]), int(p[j])) for j in np.flatnonzero(keep)[:3]])
    print("Wide quarters, remaining, proven composite, SHA-256",
          [survivors(block) for block in np.split(wide, 4)], survivors(wide),
          WIDE-survivors(wide), sha256(wide).hexdigest())
    update_quadratic(live, t, p)
    s = FIRST + 6*np.arange(367)
    shared = 29*s*s//3
    assert shared[-1] < WIDE <= 29*(s[-1]+6)**2//3
    assert np.array_equal(selected(wide, shared), live[:len(shared)])
    common = int(live[:len(shared)].sum())
    assert common == 70 and survivors(wide)+int(live.sum())-common == 32_284_884
    print("Common, unique remaining, Python CPU", common,
          survivors(wide)+int(live.sum())-common, process_time()-start)
    return wide, live


if __name__ == "__main__":
    ctx.threads = 1
    extension_masks()

