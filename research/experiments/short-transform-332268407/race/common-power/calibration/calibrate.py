"""Use nice -n 19 python3 -B calibrate.py to rebuild and check the experiment."""
from hashlib import sha256
import json
from math import exp, log2, sqrt, fsum
from pathlib import Path
from random import Random
import statistics
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from pool import A, COUNT, LIMIT, M, MASK, REPORT, check, run

SEED = 227611
SHIFT = 11
SMALL = 14


def digest(data):
    return sha256(data).hexdigest()


def load_masks(w):
    count = 1 << w
    limit = 1 << ((20*w)//27)
    if w == 27:
        report = json.loads(REPORT.read_bytes())
        check(count == COUNT and limit == LIMIT and M == 332192752 and A == 5**24, "inputs changed")
        data = MASK.read_bytes()
        native = report["native"]
    else:
        data, native, _ = run(count, limit)
    cut = count//8
    check(digest(data[:cut]) == native["eligible_sha256"] and digest(data[cut:]) ==
          native["kept_sha256"], "invalid pool mask")
    return data[:cut], data[cut:]


def stratum(data, shift, phase):
    """Select one position in each 2^shift block, sharing a uniform phase."""
    if shift == 0:
        return data
    stride = 1 << (shift-3)
    terms = data[phase//8::stride]
    out = bytearray(len(terms)//8)
    for i, byte in enumerate(terms):
        out[i//8] |= ((byte >> (phase%8)) & 1) << (i%8)
    return bytes(out)


def count(exe, w, shift, cases, eligible):
    width = 1 << (w-shift-3)
    indices = [stratum(eligible, shift, phase) for _, phase in cases]
    payload = f"{1<<w} {shift} {len(cases)}\n" + "".join(f"{m} {phase}\n" for m,phase in cases)
    raw = subprocess.check_output([exe], input=payload.encode()+b"".join(indices),timeout=60)
    check(len(raw) == 2*len(cases)*width, "truncated native result")
    for i, bits in enumerate(indices):
        start = 2*i*width
        kept, proved = raw[start:start+width], raw[start+width:start+2*width]
        survivors = int.from_bytes(kept, "little")
        primes = int.from_bytes(proved, "little")
        check(not (primes & ~survivors) and not (survivors & ~int.from_bytes(bits,"little")),
              "incorrect mask nesting")
        yield (bits, kept, proved)


def positions(data):
    for block, byte in enumerate(data):
        while byte:
            bit = (byte & -byte).bit_length()-1
            yield 8*block+bit
            byte &= byte-1


def trial(w, shift, m, phase, masks):
    before, kept, passed = masks
    indexes = list(positions(kept))
    hits = list(positions(passed))
    numer = exp(0.5772156649015329)*w
    multipliers = [A*(6*((i<<shift)+phase)+1) for i in indexes]
    # Each denominator uses log2(N-1), within 2^-153 of log2(N).
    probs = [numer/(m+log2(k)) for k in multipliers]
    for i in (indexes[0], indexes[len(indexes)//2], indexes[-1], hits[len(hits)//2]):
        n = 1 + (A*(6*((i<<shift)+phase)+1) << m)
        check(n%12 == 5 and (n-1)>>m < 1<<m and n%2 == 1, "bad witness conditions")
        check((pow(3,(n-1)//2,n)==n-1) == bool((passed[i//8]>>(i%8))&1), "Proth mismatch")
    return dict(m=m, phase=phase, eligible=int.from_bytes(before,"little").bit_count(),
                survivors=len(indexes), primes=len(hits), expected=fsum(probs),
                variance=fsum(p*(1-p) for p in probs), mask_hash=digest(kept+passed))


def aggregate(rows):
    obs = sum(row["primes"] for row in rows)
    total = sum(row["survivors"] for row in rows)
    expct = fsum(row["expected"] for row in rows)
    variance = fsum(row["variance"] for row in rows)
    ratio = obs/expct
    deviations = [row["primes"]-ratio*row["expected"] for row in rows]
    z = (obs-expct)/sqrt(variance)
    # Row-cluster sensitivity band. Independence across exponents is an assumption.
    se = statistics.stdev(deviations)*sqrt(len(rows))/expct
    check(len(rows)==40, "unexpected row count")
    t = 2.022691 # t(.975,39)
    return dict(inputs=len(rows), survivors=total, primes=obs, expected=expct,
                ratio=ratio, independent_z=z, cluster_se=se,
                cluster_95=[ratio-t*se,ratio+t*se])


def experiment(exe, w, shift):
    eligible, kept = load_masks(w)
    rng = Random(SEED)
    cases = []
    exponent = 100
    for _ in range(40):
        cases.append((exponent, rng.randrange(1<<shift)))
        exponent += rng.randrange(4,21,2)
    controls = [(M,0),(M,614),(M,2047)] if shift else [(M,0)]
    for (_,phase), (_,survivors,zero) in zip(controls,count(exe,w,shift,controls,eligible),strict=True):
        check(survivors == stratum(kept,shift,phase) and not any(zero), "large-m sieve mismatch")
    rows = [trial(w,shift,m,phase,masks) for (m,phase),masks in
            zip(cases,count(exe,w,shift,cases,eligible),strict=True)]
    summary = dict(width=w, limit=1<<((20*w)//27), stride=1<<shift, actual_control_phases=
                   [phase for m,phase in controls], total=aggregate(rows), rows=rows)
    print(w, summary["total"], flush=True)
    return summary


if __name__ == "__main__":
    check(sys.argv[1:] in ([],["--record"]), "expected --record or no option")
    source = HERE/"count.cpp"
    with TemporaryDirectory(dir=HERE) as tmp:
        exe = Path(tmp)/"count"
        subprocess.run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-isystem",
                        "/opt/homebrew/include", str(source), "-L/opt/homebrew/lib", "-lgmpxx",
                        "-lgmp", "-o", str(exe)], check=True)
        report = dict(seed=SEED, source=digest(source.read_bytes()), small=experiment(exe,SMALL,0),
                      matched_cuts=experiment(exe,27,SHIFT))
    output = HERE/"calibration.json"
    if sys.argv[1:]:
        with output.open("x") as out:
            json.dump(report,out,indent=2)
            out.write("\n")
    check(json.loads(output.read_bytes())==report,"different calibration")
