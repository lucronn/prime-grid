"""Certify both progression lists, retaining a reusable record of fresh divisors."""

from collections import Counter
import json
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import arb, ctx

from quantum import lower_bound
from sieve import COUNT, EXPONENT, prime_stats
from transfer import ARCHIVE, HERE, OUT, PARENT, RECORD, apply_to_mask, digest, reconstruct, source

CPP = HERE/"paired_band.cpp"
DATA = HERE/"paired_band.u32le"
REPORT = HERE/"paired_band.json"
TAG = 1 << 31
NAMES = ("riesel", "proth")


def population(mask):
    return int.from_bytes(mask, "little").bit_count()


def originals():
    proth = (PARENT/"candidates.bits").read_bytes()[COUNT//8:]
    pool = json.loads((PARENT/"pool.json").read_bytes())
    assert digest(proth) == pool["native"]["kept_sha256"]
    return reconstruct(), proth


def prepare(masks):
    """Remove all verified previous hits, retaining the original inputs."""
    riesel, proth = masks
    previous = json.loads((ARCHIVE/"result.json").read_bytes())
    after = bytearray(proth)
    data = source()
    for j, _ in RECORD.iter_unpack(data):
        after[j//8] &= ~(1 << (j%8))
    assert digest(after) == previous["remaining_bitmap_sha256"]
    return apply_to_mask(riesel), after


def replay_old(records):
    """The lower band on the original masks includes the entire Proth archive."""
    proth = []
    overlap = []
    archived = source()
    known = {q for _, q in RECORD.iter_unpack(archived)}
    for index, q in RECORD.iter_unpack(records):
        if index & TAG:
            proth.append((index ^ TAG, q))
        elif q in known:
            overlap.append((index, q))
    for rows, expected in ((proth, archived), (overlap, OUT.read_bytes())):
        assert b"".join(RECORD.pack(*row) for row in sorted(rows)) == expected
    return dict(proth=len(proth), transferred_riesel=len(overlap))


def run(exe, masks, bits, mode):
    process = subprocess.run([exe, str(bits), mode], input=b"".join(masks),
                             capture_output=True)
    if process.returncode:
        raise RuntimeError(process.stderr.decode())
    counts = process.stderr.decode().split()
    primes, total, shared, hits = map(int, counts[:4])
    assert len(process.stdout) == hits*RECORD.size
    return process.stdout, dict(primes=primes, prime_sum=total, shared=shared,
                                hit_count=hits), float(counts[4])


def reduce_masks(masks, data):
    """Replay the certificate on the two post-archive bitmaps."""
    result = [bytearray(mask) for mask in masks]
    last = (0, -1)
    hits = [Counter(), Counter()]
    examples = [[], []]
    shared = 0
    for index, q in RECORD.iter_unpack(data):
        side, i = divmod(index, TAG)
        if not (i < COUNT and COUNT < q < 8*COUNT and (q, side) > last):
            raise ValueError("invalid divisor record")
        shared += q == last[0]
        last = q, side
        byte, bit = divmod(i, 8)
        if not masks[side][byte] & (1 << bit):
            raise ValueError("divisor outside original survivor list")
        result[side][byte] &= ~(1 << bit)
        hits[side][str(q.bit_length())] += 1
        if len(examples[side]) < 3:
            examples[side].append([i, q])

    report = {}
    for name, start, end, counts, sample in zip(NAMES, masks, result, hits, examples):
        before, after = population(start), population(end)
        report[name] = dict(before=before, before_sha256=digest(start), after=after,
                            after_sha256=digest(end), excluded=before-after, by_bits=counts,
                            extra_factors=sum(counts.values())-(before-after), examples=sample)
    return result, report, shared


def screened_masks():
    """Return bitmaps in Riesel, Proth order with all recorded factors removed."""
    record = json.loads(REPORT.read_bytes())["result"]
    data = DATA.read_bytes()
    if digest(data) != record["certificate_sha256"]:
        raise ValueError("factor certificate digest mismatch")
    masks, counts, shared = reduce_masks(prepare(originals()), data)
    if counts != record["families"] or shared != record["shared"]:
        raise ValueError("updated masks disagree with the verified run")
    return masks


def model(families):
    """Use the same rough-number model at a 30-bit cutoff."""
    density = arb.const_euler().exp()*30/arb(EXPONENT+30.5, 0.5)
    needed = int((arb("0.5").log()/(1-density).log()).ceil().unique_fmpz())
    assert (1-density)**needed < arb("0.5") < (1-density)**(needed-1)
    remaining = families["riesel"]["after"]
    assert needed < remaining
    return dict(riesel_density_per_quadrillion_floor=lower_bound(density, 10**15),
                riesel_50_percent_trials=needed,
                riesel_any_hit_ppb_floor=lower_bound(1-(1-density)**remaining, 10**9))


def certify(bits):
    begin = perf_counter()
    raw = originals()
    masks = prepare(raw)
    ready = perf_counter()
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"band"
        subprocess.run(["c++", "-std=c++17", "-Wall", "-Wextra", "-O3", CPP,
                        "-o", exe], check=True)
        known, _, small = run(exe, raw, 28, "fast")
        old = replay_old(known)
        print("Matched archived factors:", old, "in", small, "s of sieve time", flush=True)
        if bits == 28:
            check, stats, elapsed = run(exe, raw, 28, "verify")
            assert check == known
            print(stats, "verified", elapsed)
            return
        data, stats, fast = run(exe, masks, bits, "fast")
        print("Paired sieve:", stats, fast, "s", flush=True)
        verified, other, checked = run(exe, masks, bits, "verify")
        assert verified == data and stats == other
    hi, lo = prime_stats(1 << bits), prime_stats(COUNT)
    assert (stats["primes"], stats["prime_sum"]) == (hi[0]-lo[0], hi[1]-lo[1])
    _, families, shared = reduce_masks(masks, data)
    assert shared == stats["shared"] and not families["proth"]["by_bits"].get("28")
    result = dict(archive_matches=old, lower=COUNT, upper=1 << bits, **stats,
                  families=families, cpp_sha256=digest(CPP.read_bytes()),
                  certificate_sha256=digest(data), model=model(families))
    times = dict(setup=ready-begin, archive_band=small, paired=fast,
                 paired_with_forward_checks=checked, total=perf_counter()-begin)
    if sys.argv[1:] == ["--record"]:
        if REPORT.exists() or DATA.exists():
            raise SystemExit("paired records already exist")
        with DATA.open("xb") as out:
            out.write(data)
        with REPORT.open("x") as out:
            json.dump(dict(result=result, seconds=times), out, indent=2)
            out.write("\n")
    assert data == DATA.read_bytes() and result == json.loads(REPORT.read_bytes())["result"]
    print(result, times)


if __name__ == "__main__":
    if not __debug__ or sys.byteorder != "little" or struct.calcsize("<II") != RECORD.size:
        raise SystemExit("requires assertions and little-endian native records")
    if sys.argv[1:] not in ([], ["--record"], ["--control"]):
        raise SystemExit("use --control for archived band, --record for first full calculation")
    ctx.prec = 160
    certify(28 if sys.argv[1:] == ["--control"] else 30)
