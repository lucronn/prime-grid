"""Time and audit the shared-square sampler on archived Riesel survivors."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import resource
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory

from paired_band import REPORT, screened_masks
from quantum import HERE, M
from sieve import BASE, COUNT

CPP = HERE/"crt_draw.cpp"
OUTPUT = HERE/"crt_draw.json"
SEEDS = [465530168, 2181227673]


def select():
    """Sample a fixed span of the previously certified, screened positions."""
    locations = [0, COUNT//8, COUNT//4, COUNT//2, 3*COUNT//4, 7*COUNT//8, COUNT-1024]
    mask = screened_masks()[0]
    indices = []
    for i in locations:
        while i < COUNT and not mask[i//8] & (1 << (i % 8)):
            i += 1
        assert i < COUNT
        indices.append(i)
    assert len(set(indices)) == len(locations)
    digest = sha256(mask).hexdigest()
    saved = json.loads(REPORT.read_bytes())["result"]["families"]["riesel"]
    assert digest == saved["after_sha256"]
    return indices, digest


def crt_controls():
    """Check the pair law including nonunits and nonuniform seed tails."""
    verified = 0
    for m, ks in ((4, (3, 5, 7)), (6, (3, 5, 9))):
        for left, right in combinations(ks, 2):
            n, other = (left << m)-1, (right << m)-1
            product = n*other
            for span in (product, 3*product+37):
                counts = bytearray(product)
                for a in range(span):
                    x = a*left*left*(1 << (m//2)) % n
                    y = a*right*right*(1 << (m//2)) % other
                    counts[x*other+y] += 1
                quotient, extra = divmod(span, product)
                assert counts.count(quotient) == product-extra
                assert counts.count(quotient+1) == extra
                difference = sum(abs(c*product-span) for c in counts)
                assert difference == 2*extra*(product-extra)
                verified += span
    return verified


def compile_engine(exe):
    prefix = Path("/opt/homebrew/opt/gmp")
    args = ["c++", "-O3", "-std=c++17", "-Wall", "-Wextra"]
    if prefix.is_dir():
        args.extend(["-isystem", prefix/"include", "-L"+str(prefix/"lib")])
    subprocess.run([*args, CPP, "-lgmpxx", "-lgmp", "-o", exe], check=True)
    line = subprocess.check_output([exe], text=True).strip().split()
    assert line[0] == "checks" and int(line[1]) >= 448 and int(line[2]) > 0
    return dict(checks=int(line[1]), fallbacks=int(line[2]))


def sample(exe, m, keys, seed):
    args = [exe, str(m), str(seed), *map(str, keys)]
    lines = subprocess.check_output(args, text=True).splitlines()
    setup, *rows = [line.split() for line in lines]
    assert setup[0] == "setup" and len(rows) == len(keys)
    labels = []
    times = []
    audit = []
    for key, row in zip(keys, rows):
        assert row[0] == "row" and int(row[1]) == key
        prefix, fallback, checksum = map(int, row[2:5])
        assert 0 <= prefix < 1 << 63 and fallback == 0
        labels.append(dict(k=key, centered_prefix=prefix,
                           bin_256=prefix >> 55, bin_65536=prefix >> 47,
                           square_mod_m61=checksum))
        times.append(float(row[5]))
        audit.append(float(row[6]))
    assert float(rows[0][7]) > 0
    timing = dict(random=float(setup[1]), square=float(setup[2]), setup=float(setup[3]),
                  label=times, audit=audit, direct_square=float(rows[0][7]))
    print(m, seed, "setup", timing["setup"], "median", median(times),
          "direct", timing["direct_square"], flush=True)
    return labels, timing


def measure(full):
    checks = crt_controls()
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"project"
        native = compile_engine(exe)
        if not full:
            print(native, checks)
            sample(exe, 1_048_616, [BASE+18, BASE+54], 1432)
            return
        indices, digest = select()
        keys = [BASE+6*i for i in indices]
        x, tx = sample(exe, M, keys, SEEDS[0])
        y, ty = sample(exe, M, keys, SEEDS[1])
    assert all(a["centered_prefix"] != b["centered_prefix"] for a,b in zip(x,y))
    answers = [a["centered_prefix"] > b["centered_prefix"] for a,b in zip(x,y)]
    totals = [a+b for a,b in zip(tx["label"], ty["label"])]
    setup = tx["setup"]+ty["setup"]
    direct = tx["direct_square"]+ty["direct_square"]
    saving = direct-median(totals)
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    seconds = dict(x=tx, y=ty, pair_setup=setup, projected_pair_median=median(totals),
                   projected_pair_max=max(totals), direct_pair=direct,
                   direct_over_projected=direct/median(totals),
                   breakeven_pairs=int(setup/saving)+1 if saving > 0 else None)
    result = dict(native=native, small_draws=checks, exponent=M, seed_bits=2*M+222,
                  fixture_seeds=SEEDS, indices=indices, survivor_mask_sha256=digest,
                  cpp_sha256=sha256(CPP.read_bytes()).hexdigest(),
                  left=x, right=y, left_farther=answers)
    if sys.argv[1:] == ["--record"]:
        with OUTPUT.open("x") as out:
            json.dump(dict(result=result, seconds=seconds,
                           peak_child_rss_bytes=peak if sys.platform == "darwin" else peak*1024),
                      out, indent=2)
            out.write("\n")
    assert result == json.loads(OUTPUT.read_bytes())["result"]
    print("pair answers", answers)
    print({k:v for k,v in seconds.items() if k not in ("x","y")})


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--full"], ["--record"]):
        raise SystemExit("enable assertions, --full for full-sized replay, --record once")
    if sys.argv[1:] == ["--record"] and OUTPUT.exists():
        raise SystemExit("already recorded")
    measure(bool(sys.argv[1:]))
