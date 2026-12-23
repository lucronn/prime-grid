"""Reuse archived Proth factors on the existing 100-million-digit Riesel block."""

from hashlib import sha256
import json
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import fmpz

import sieve


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
ARCHIVE = PARENT/"aggregate-collision"
RECORD = struct.Struct("<II")
OUT = HERE/"transfer.u32le"
M, FIRST, LENGTH = sieve.EXPONENT, sieve.BASE, sieve.COUNT


def digest(data):
    return sha256(data).hexdigest()


def source():
    archive = json.loads((ARCHIVE/"result.json").read_bytes())
    pool = json.loads((PARENT/"pool.json").read_bytes())
    data = (ARCHIVE/"factors.u32le").read_bytes()
    assert digest(data) == archive["factors_sha256"]
    assert len(data) == RECORD.size * archive["factor_records"]
    assert archive["parent_sha256"] == pool["native"]["kept_sha256"]
    assert archive["strict_bounds"] == [LENGTH, 2*LENGTH]
    assert M - pool["design"]["m"] == 56 and pool["design"]["a"] == 5**24
    return data


def project(data):
    # Solve 2^56 (FIRST + 6i) + 5^24 (6j + 1) = 0 modulo q.
    shift = 1 << 56
    stride = 6*shift
    multiplier = 5**24
    offset = shift*FIRST + multiplier
    hits = []
    for j, q in RECORD.iter_unpack(data):
        assert j < LENGTH and LENGTH < q < 2*LENGTH
        i = -(offset + 6*multiplier*j)*pow(stride, -1, q) % q
        if i < LENGTH:
            hits.append((i, q))
    return sorted(hits)


def reconstruct():
    prior = json.loads(sieve.REPORT.read_bytes())
    assert digest(sieve.SOURCE.read_bytes()) == prior["cpp_sha256"]
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"sieve"
        subprocess.run(["c++", "-O3", "-std=c++17", sieve.SOURCE, "-o", exe], check=True)
        raw, stats, _ = sieve.run(exe, LENGTH)
    assert all(prior[name] == value for name, value in stats.items())
    assert digest(raw) == prior["noncube_survivor_sha256"]
    return raw


def screen(pairs, raw):
    kept = bytearray(raw)
    selected = bytearray()
    for i, q in pairs:
        byte, bit = divmod(i, 8)
        if raw[byte] & (1 << bit):
            selected.extend(RECORD.pack(i, q))
            kept[byte] &= ~(1 << bit)
    return kept, selected


def apply_to_mask(raw):
    """Remove verified composites from a copy of the original low-index-first mask."""
    report = json.loads(Path(__file__).with_suffix(".json").read_bytes())
    if digest(raw) != report["before_sha256"]:
        raise ValueError("expected the original Riesel survivor mask")
    records = OUT.read_bytes()
    if digest(records) != report["certificate_sha256"]:
        raise ValueError("factor record digest mismatch")
    kept = bytearray(raw)
    for i, q in RECORD.iter_unpack(records):
        if not LENGTH < q < 2*LENGTH or ((FIRST+6*i)*pow(2, M, q)-1) % q:
            raise ValueError("invalid divisor")
        kept[i//8] &= ~(1 << (i%8))
    if digest(kept) != report["after_sha256"]:
        raise ValueError("unexpected survivor result")
    return kept


def verify(data, pairs, raw, selected):
    # A second calculation uses only q and the target's inverse power.
    inverse = []
    for j, q in RECORD.iter_unpack(data):
        assert (1 + 5**24*(6*j+1)*pow(2, M-56, q)) % q == 0
        i = (pow(2, -M, q) - FIRST)*pow(6, -1, q) % q
        if i < LENGTH:
            inverse.append((i, q))
    assert sorted(inverse) == pairs
    packed = b"".join(RECORD.pack(*pair) for pair in pairs)
    assert digest(packed) == "cd40d34869fe6f5eb34c8ecb357bbc1c2045b59106821ae9ef204a169137f1e0"
    expected = [(i, q) for i, q in pairs if (raw[i//8] >> (i%8)) & 1]
    assert list(RECORD.iter_unpack(selected)) == expected
    for i, q in expected:
        assert fmpz(q).is_prime()
        assert (FIRST + 6*i)*pow(2, M, q) % q == 1
    return digest(packed)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record creates the first result only")
    data = source()
    start = perf_counter()
    pairs = project(data)
    projected = perf_counter()
    raw = reconstruct()
    rebuilt = perf_counter()
    kept, selected = screen(pairs, raw)
    screened = perf_counter()
    before, after = [int.from_bytes(buf, "little").bit_count() for buf in (raw, kept)]
    pair_hash = verify(data, pairs, raw, selected)
    rows = list(RECORD.iter_unpack(selected))
    assert len({i for i, _ in rows}) == before-after
    results = dict(source_records=len(data)//RECORD.size, projected=len(pairs),
                   projected_indices=len({i for i, _ in pairs}), projected_sha256=pair_hash,
                   before=before, before_sha256=digest(raw), factor_records=len(rows),
                   certificate_sha256=digest(selected), eliminated=before-after,
                   after=after, after_sha256=digest(kept), examples=[list(t) for t in rows[:4]])
    report = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        if report.exists() or OUT.exists():
            raise SystemExit("records already present")
        times = dict(transfer=projected-start, original_bitmap=rebuilt-projected,
                     apply=screened-rebuilt, independent_checks=perf_counter()-screened)
        with OUT.open("xb") as file:
            file.write(selected)
        with report.open("x") as file:
            json.dump(dict(**results, seconds=times), file, indent=2)
            file.write("\n")
    recorded = json.loads(report.read_bytes())
    times = recorded.pop("seconds")
    assert results == recorded and apply_to_mask(raw) == kept
    print(results, times)


if __name__ == "__main__":
    main()
