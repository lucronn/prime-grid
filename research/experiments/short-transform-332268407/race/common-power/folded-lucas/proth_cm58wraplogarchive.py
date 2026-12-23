"""Project previously saved Mersenne and cyclotomic divisors onto the wide list."""

from gzip import open as gzip_open
from hashlib import sha256
from html import unescape
from json import loads
from math import comb, isqrt, prod
import re
from time import process_time
from zipfile import ZipFile

from flint import ctx, fmpz
import numpy as np

from proth_cm58wraplogreuse import (
    COUNT, EXPONENT, HERE, WIDE, clear, refined_mask, survivors, wide_mask,
)
from proth_eta_inverse import WITNESSES
from proth_eta_artin import HITS as ARTIN
from proth_eta_shift_extract import HITS as SHIFT
from proth_diffusion_walk import HITS as WALK
from proth_diffusion_cm import HITS as CM, MASK_SHA
from proth_eta import special_multipliers

RACE = HERE.parents[1]
GIMPS = RACE/"cofactor/reuse/alternate"
FACTOR_LIMIT = 1 << 44


def verify(pairs):
    """Independent primality test and forward powering at the original exponent."""
    for t, q in pairs:
        assert 0 <= t < WIDE and q > WIDE and fmpz(q).is_prime()
        assert (1+(2+3*t)*pow(2, EXPONENT, q)) % q == 0


def base_mask():
    mask = refined_mask(wide_mask(False))
    known = list(WITNESSES.items())+ARTIN+SHIFT+WALK+CM
    assert len({t for t, q in known}) == 93
    verify(known)
    clear(mask, [t for t, q in known])
    prefix = mask[:COUNT//8]
    assert survivors(prefix) == 4_798_585+440
    original = prefix.copy()
    special = special_multipliers()
    clear(original, list(special))
    assert sha256(original).hexdigest() == MASK_SHA
    return mask, special


def project(mask, moduli):
    """Invert a power of two by modular halving after every set bit."""
    hits = []
    assert moduli.dtype == np.uint64
    for start in range(0, len(moduli), 1 << 14):
        q = moduli[start:start+(1 << 14)]
        bits = int(q.max()).bit_length()
        assert WIDE < q.min() and bits <= 44
        x = np.ones_like(q)
        for bit in bin(EXPONENT)[2:]:
            if bits <= 32:
                x = x*x % q
            else:
                # Write x = 2^12 a + b with a < 2^32. Reduce between shifts.
                a = x >> 12
                b = x & 4095
                temp = (((a*a % q) << 12)+2*a*b) % q
                x = ((temp << 12)+b*b) % q
            if bit == "1":
                x = (x+(x & 1)*q) >> 1
        h = q-x
        low = h < 3*WIDE
        h, q = h[low], q[low]
        lift = ((5-h%3)*(q%3)) % 3
        t = (h+lift*q)//3
        valid = t < WIDE
        t, q = t[valid], q[valid]
        keep = (mask[t//8] >> (t%8)) & 1
        hits.extend((int(t[i]), int(q[i])) for i in np.flatnonzero(keep))
    return hits


def cyclotomic():
    """Extract the unique factor multipliers from three compressed tables."""
    quartets = RACE/"quartets"
    paired = RACE/"phi10/paired"
    qinfo = loads((quartets/"through44-summary.json").read_text())["result"]
    phinfo = loads((paired/"summary.json").read_text())["result"]
    rows = [(quartets/"through44-factors.u32le.gz", qinfo, 0,
             qinfo["factor_sha256"], qinfo["example"]["q"])]
    for order in (10, 12):
        item = phinfo["results"][str(order)]
        rows.append((paired/f"phi{order}.u32le.gz", phinfo, order, item["sha256"],
                     item["first_divisor"]["q"]))
    for path, info, order, expected, first in rows:
        stride = 2*(info["m"] if order else info["L"])
        digest = sha256()
        present = np.zeros(FACTOR_LIMIT//stride, dtype=bool)
        with gzip_open(path, "rb") as source:
            while chunk := source.read(1 << 20):
                words = np.frombuffer(chunk, dtype="<u4")
                if source.tell() == len(chunk):
                    assert int(words[np.flatnonzero(words)[0]])*stride+1 == first
                digest.update(chunk)
                present[words] = True
        assert digest.hexdigest() == expected
        present[0] = False
        q = np.flatnonzero(present).astype(np.uint64)*stride+1
        yield path, info, order, q[q > WIDE]


def short_orders():
    """Decode the variable-length base-three recurrence records."""
    with gzip_open(HERE/"proth_divisor_recurrence.factors.gz", "rb") as stream:
        data = stream.read()
    assert sha256(data).hexdigest() == "302881129d6695c03e9567169327d1dea6441744f45d3314231382f7e1e68773"
    pos = 0
    found = set()
    while pos < len(data):
        count = data[pos+4]
        pos += 6
        for _ in range(count):
            found.add(int.from_bytes(data[pos:pos+20], "big"))
            pos += 20
    assert pos == len(data)
    assert len(found) == 78 and max(found) == 56_737_873 < WIDE
    print("Short-order distinct factors and largest", len(found), max(found))


def prime_index(start, stop, divisors):
    """Decode the exponent ranks used as keys by FACTORS.CMP."""
    assert start%2 == stop%2 == 0
    valid = np.ones((stop-start)//2, dtype=bool)
    if not start:
        valid[0] = False
    for p in divisors:
        if p*p >= stop:
            break
        first = max(p*p, (start+p-1)//p*p)
        if first%2 == 0:
            first += p
        valid[(first-start)//2::p] = False
    return 2*np.flatnonzero(valid)+start+1


def decode(chunk, primes, step, minimum=WIDE):
    """Restore exponent and decimal multiplier, omitting factors above the cutoff."""
    raw = np.frombuffer(chunk, dtype=np.uint8)
    stop = np.flatnonzero(raw == 10)
    begin = np.r_[0, stop[:-1]+1]
    commas = np.flatnonzero(raw == 44)
    reset = np.searchsorted(stop, commas)
    assert reset[0] == 0 and stop[-1]+1 == len(raw)
    advance = step[raw[begin]]
    assert advance.min() >= 1
    advance[reset] = 0
    rank = advance.cumsum()
    for r, end, comma in zip(reset, np.r_[reset[1:], len(rank)], commas):
        anchor = int(chunk[begin[r]:comma])
        index = primes.searchsorted(anchor)
        assert primes[index] == anchor
        rank[r:end] += index-rank[r]
    exponent = primes[rank]
    assert np.all(exponent[1:] > exponent[:-1])

    # Empty fields stand for zero. Long fields already exceed 44 bits at p >= 11.
    first = np.minimum(begin+1, stop)
    first[reset] = commas+1
    length = stop-first
    keep = length <= 12
    assert np.all(raw[first[~keep]] != ord("0"))
    p = exponent[keep]
    value = np.zeros_like(p)
    length, stop = length[keep], stop[keep]
    for j in range(12):
        idx = np.flatnonzero(length > j)
        value[idx] += (raw[stop[idx]-1-j].astype(np.int64)-48)*10**j
    small = value <= FACTOR_LIMIT//(4*p)
    p, value = p[small], value[small]
    inc = np.where(value%2, 2, np.where(p%4 == 1, 3, 1))
    factors = 2*p*(2*value+inc)+1
    valid = (factors > minimum) & (factors < FACTOR_LIMIT)
    return p[valid], factors[valid].astype(np.uint64), len(exponent), int(exponent[-1])


def mersenne(minimum=WIDE):
    """Yield factors saved for historical Mersenne numbers, a few blocks at a time."""
    ledger = GIMPS/"factors.zip"
    info = loads((GIMPS/"audit.json").read_text())["archive"]
    assert sha256(ledger.read_bytes()).hexdigest() == info["sha256"]
    with ZipFile(ledger) as archive:
        raw = archive.read("FACTORS.CMP")
    anchors = [raw.rfind(b"\n", 0, i)+1 for i in np.flatnonzero(np.frombuffer(raw, np.uint8) == 44)]
    assert len(anchors) == info["verified_anchors"] == 793
    blocks = len(anchors)
    anchors.append(len(raw))
    step = np.full(256, -1, dtype=np.int64)
    for i, char in enumerate(b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"):
        step[char] = i+1
    step[10] = 1
    base = [p for p in range(3, isqrt(blocks*100_000)+1, 2) if fmpz(p).is_prime()]
    total = 0
    for start in range(0, blocks, 32):
        stop = min(blocks, start+32)
        primes = prime_index(start*100_000, stop*100_000, base)
        piece = raw[anchors[start]:anchors[stop]]
        p, q, rows, last = decode(piece, primes, step, minimum)
        total += rows
        yield p, q
    assert total == info["records"] and last == info["highest_exponent"]


def gfn_tables():
    """Read the small-index rows from Keller's two saved GFN tables."""
    directory = RACE/"gfn-archive"
    summary = loads((directory/"audit.json").read_text())
    factors = set()
    for name in ("OriginalGFNs.html", "GFNfacs.html"):
        with gzip_open(directory/(name+".gz"), "rb") as stream:
            data = stream.read()
        assert sha256(data).hexdigest() == summary["sources"][name]["sha256"]
        table, = re.findall(r"<pre\b[^>]*>(.*?)</pre>", data.decode("latin1"), re.I | re.S)
        for line in unescape(re.sub("<[^>]+>", "", table)).splitlines():
            fields = line.split()
            if len(fields) < 5 or not all(x.isdigit() for x in fields[:5]):
                continue
            a, b, m, k, n = map(int, fields[:5])
            if not m < n < 44 or k <= 0:
                continue
            q = (k << n)+1
            if WIDE < q < FACTOR_LIMIT and q%3 and fmpz(q).is_prime():
                assert (pow(a, 1 << m, q)+pow(b, 1 << m, q)) % q == 0
                factors.add(q)
    return np.array(sorted(factors), dtype=np.uint64)


def validate_sources(path, info, order, pairs):
    """Unrank the first source quartet for each successful target divisor."""
    stride = 2*(info["L"] if order == 0 else info["m"])
    missing = {q for t, q in pairs}
    ranks = {}
    with gzip_open(path, "rb") as stream:
        while missing:
            chunk = stream.read(1 << 20)
            assert chunk
            words = np.frombuffer(chunk, dtype="<u4")
            for q in tuple(missing):
                where = np.flatnonzero(words == (q-1)//stride)
                if len(where):
                    ranks[q] = (stream.tell()-len(chunk))//4+int(where[0])
                    missing.remove(q)
    for q, rank in ranks.items():
        count = len(info["axes"])
        indices = []
        for depth in range(4, 0, -1):
            index = next(i for i in range(count-1, depth-2, -1) if comb(i, depth) <= rank)
            indices.append(index)
            rank -= comb(index, depth)
            count = index
        assert rank == 0
        base = prod(info["axes"][i] for i in indices)
        x = pow(base, stride//2, q)
        if order == 0:
            assert x == q-1
        elif order == 10:
            assert (x**4-x**3+x*x-x+1)%q == 0
        else:
            assert (x**4-x*x+1)%q == 0


def projected_pairs(mask):
    """Load each saved divisor family and return its newly verified witnesses."""
    start = process_time()
    selected = []
    seen = np.array([], dtype=np.uint64)
    for path, info, order, qs in cyclotomic():
        fresh = np.setdiff1d(qs, seen, assume_unique=True)
        seen = np.union1d(seen, qs)
        pairs = project(mask, fresh)
        validate_sources(path, info, order, pairs)
        print(path.name, len(qs), len(fresh), pairs)
        selected.extend(pairs)
    short_orders()
    keller = gfn_tables()
    pairs = project(mask, keller)
    print("Keller moduli and hits", len(keller), pairs)
    selected.extend(pairs)
    print("Other archives CPU seconds", process_time()-start)

    start = process_time()
    recorded = np.zeros(2, dtype=np.int64)
    by_band = np.zeros(2, dtype=np.int64)
    historical = []
    for ps, qs in mersenne():
        source = dict(zip(qs.tolist(), ps.tolist()))
        for band, keep in enumerate((qs < 2**32, qs >= 2**32)):
            factors = qs[keep]
            pairs = project(mask, factors)
            recorded[band] += len(factors)
            by_band[band] += len(pairs)
            for t, q in pairs:
                p = source[q]
                assert fmpz(p).is_prime() and pow(2, p, q) == 1
                historical.append((t, q, p))
    assert len(historical) == 12_059 and len({t for t, q, p in historical}) == 12_055
    assert recorded.tolist() == [517_435, 1_024_125] and by_band.tolist() == [11_396, 663]
    print("GIMPS source counts and matches by band", recorded, by_band)
    print("Examples (target index, factor, source exponent)", historical[:3])
    print("GIMPS CPU seconds", process_time()-start)
    selected.extend((t, q) for t, q, p in historical)
    selected = sorted(set(selected))
    verify(selected)
    assert len({q for t, q in selected}) == len(selected)
    return selected


def archive_mask():
    mask, special = base_mask()
    pairs = projected_pairs(mask)
    positions = sorted({t for t, q in pairs})
    assert len(pairs) == 12_067 and len(positions) == 12_063
    assert all(mask[t//8] >> (t%8) & 1 for t in positions)
    clear(mask, positions)
    prefix = sum(t < COUNT for t in positions)
    print("Special prefix labels removed", special.intersection(positions))
    assert prefix == 44 and survivors(mask) == 22_214_725
    assert sha256(mask).hexdigest() == "198692f75253a839e1ad92e934cd0cdd39124465ccb05735f11bf3e25981ba9b"
    print("Pairs, positions, prefix, extension", len(pairs), len(positions), prefix, len(positions)-prefix)
    print("Sorted pair SHA256", sha256(np.array(pairs, dtype="<u8").tobytes()).hexdigest())
    print("Current survivors by quarter", [survivors(q) for q in np.split(mask, 4)])
    print("Total surviving, composite", survivors(mask), WIDE-survivors(mask))
    print("New mask SHA256", sha256(mask).hexdigest())
    return mask


if __name__ == "__main__":
    ctx.threads = 1
    started = process_time()
    archive_mask()
    print("Total CPU seconds", round(process_time()-started, 6))
