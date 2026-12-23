"""Model how many prime cofactors the existing archive could supply for free.

The exact uniqueness check and numerical integration checks are separate
from the assumptions about random factors and independent parent exponents.
"""
from hashlib import sha256
import csv
import gzip
import json
from math import ceil, exp, expm1, fsum, isclose, isqrt, log, log1p, log2
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent
sys.path.insert(0, str(ARCHIVE/"wide/b73"))
import snapshot
sys.path.insert(0, str(Path.home()/"Projects/eff-prime-search"))
from rank_public_effort import GAMMA

MIN_LOG = 99_999_999 * log2(10)
MAX_BITS = 131_072
GRID = 128


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def parents():
    delta = json.loads((snapshot.folder/"delta.json").read_bytes())
    require(snapshot.inspect() == delta, "archived inputs changed")
    tests = {}
    depths = {}
    for kind in ("prp", "ll", "prpcf"):
        raw = gzip.decompress((snapshot.folder/f"all-{kind}.csv.gz").read_bytes())
        tests[kind] = set(snapshot.lines(raw))
    for kind in ("prp", "ll"):
        with gzip.open(snapshot.folder/f"tf-{kind}.csv.gz", "rt") as stream:
            for row in csv.DictReader(stream):
                p, bits = int(row["Exponent"]), int(row["TF"])
                require(p in tests[kind] and depths.setdefault(p, bits) == bits,
                        "test and trial-factor reports disagree")
    trial = ARCHIVE/"wide/b74/audit.json"
    report = json.loads(trial.read_bytes())
    require(report["p"] == 1_000_000_007 and report["upper"] == 1 << 74 and not report["hits"]
            and report["result_sha256"] == sha256(trial.with_name("result.json").read_bytes()).hexdigest(),
            "missing local trial range")
    depths[report["p"]] = 74
    union = set.union(*tests.values())
    require(len(union) == 3532 and depths.keys() <= union and len(depths) == 3476 and
            len(depths.keys() & tests["prp"]) == 2625, "unexpected archive")
    require(min(union)-1 > 2*MAX_BITS, "complements need not be unique")
    return union, tests["prp"], depths


def controls():
    # Enumerate all small odd composite parents and product limits 2^B
    # below their square roots. Any eligible prime complement must equal
    # the remainder after stripping every factor below that limit.
    def prime(m):
        return m >= 2 and all(m % d for d in range(2, isqrt(m)+1))

    cases = hits = 0
    for n in range(9, 2048, 2):
        if prime(n):
            continue
        for bits in range(1, 6):
            limit = 1 << bits
            if limit*limit >= n:
                continue
            possible = [n//f for f in range(2, limit+1) if n % f == 0 and prime(n//f)]
            remainder = n
            for d in range(2, limit+1):
                while remainder % d == 0:
                    remainder //= d
            valid = n//remainder <= limit and prime(remainder)
            require(possible == ([remainder] if valid else []), "complement check failed")
            cases += 1
            hits += valid
    return dict(cases=cases, hits=hits)


def harmonic_envelope(largest):
    # For u=B/b let H(u) count all products of total log-size <= u in
    # units of the trial depth b, including the empty product. Weight k
    # unordered factors by prod(dt_i/t_i)/k! for t_i >= 1. Multiplying
    # the boundary integral for H'(u) by sum(t_i)=u cancels one t_i,
    # giving u H'(u)=H(u-1). Bound each integral by endpoint values
    # of the increasing delayed function times the exact log increment.
    lower = [1.0]*(GRID+1)
    upper = lower.copy()
    for i in range(GRID, ceil(largest*GRID)):
        w = log1p(1/i)
        lower.append(lower[-1] + lower[i-GRID]*w)
        upper.append(upper[-1] + upper[i-GRID+1]*w)
    for i in range(GRID, 2*GRID+1):
        exact = 1+log(i/GRID)
        require(isclose(lower[i], exact) and isclose(upper[i], exact),
                "single-prime interval changed")
    # At 2 < u < 3, only one or two factors fit. Check the double
    # integral independently, integrating out the second factor first.
    for i in range(2*GRID+1, 3*GRID+1):
        u = i/GRID
        step = (u-2)/512
        points = (1+(k+0.5)*step for k in range(512))
        direct = 1 + log(u) + step/2*fsum(log(u-t)/t for t in points)
        require(lower[i]-1e-10 <= direct <= upper[i]+1e-10, "two-factor integral changed")
    return lower, upper


def analyze():
    union, prp, depths = parents()
    low, high = harmonic_envelope(MAX_BITS/min(depths.values()))
    constant = exp(GAMMA)

    def estimate(bits):
        # First grant every parent a usable residual at minimum prize
        # size, already stripped of all factors <= 2^bits. Ignore the
        # product length and the known composite outcomes in this scenario.
        ideal = -expm1(len(union)*log1p(-constant*bits/MIN_LOG))
        lower, upper, prp_upper = [], [], []
        for p, b in depths.items():
            # In the TF-only benchmark a composite parent must lose at
            # least one factor. Grant all needed divisors and LL roots.
            cap = min(bits, p-MIN_LOG)
            if cap <= b:
                continue
            u = cap/b
            scale = constant*b/(1-constant*b/p)
            # Pr(no other factors below cap) = b/cap. This cancels
            # the cap in the rough residual density exp(gamma)*cap/log2(C).
            lo = (low[int(u*GRID)]-1)*scale/p
            hi = (high[ceil(u*GRID)]-1)*scale/max(MIN_LOG, p-1-cap)
            require(0 <= lo <= hi < 1, "invalid weight")
            lower.append(log1p(-lo))
            upper.append(log1p(-hi))
            if p in prp:
                prp_upper.append(upper[-1])
        return dict(bits=bits, all_minimum_size_scenario=ideal,
                    tf_only_lower=-expm1(fsum(lower)), tf_only_upper=-expm1(fsum(upper)),
                    tf_only_prp_upper=-expm1(fsum(prp_upper)), eligible_parents=len(upper))

    def first_half(key):
        left, right = 0, MAX_BITS
        require(estimate(right)[key] >= 0.5, "wider range needed")
        while right-left > 1:
            mid = (left+right)//2
            if estimate(mid)[key] >= 0.5:
                right = mid
            else:
                left = mid
        require(estimate(right-1)[key] < 0.5 <= estimate(right)[key], "transition mismatch")
        return right

    keys = ("all_minimum_size_scenario", "tf_only_upper", "tf_only_lower", "tf_only_prp_upper")
    return dict(distinct_parents=len(union), unfactored=len(depths),
                unfactored_prp=len(depths.keys() & prp), unique_complement_controls=controls(),
                first_half_bits={k:first_half(k) for k in keys},
                rows=[estimate(k) for k in (128, 256, 1024, 4096, 16384, 32768, 65536, MAX_BITS)])


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: capacity.py [--record]")
    result = analyze()
    path = HERE/"capacity.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    require(result == json.loads(path.read_bytes()), "changed results")
    print(result["first_half_bits"])
    print(result["unique_complement_controls"])
    for row in result["rows"]:
        print(row["bits"], row["all_minimum_size_scenario"], row["tf_only_lower"], row["tf_only_upper"])
