"""Conditional prime model sensitivity and a 44-to-46 bit trial-factor replay.

For B^L+1, L=2^22, the number of roots among nonzero residues mod q
is L for q=1 mod 2L and zero otherwise. The polynomial's Bateman-Horn
factors through cutoff z cancel against the probability of surviving
the sieve. Mertens' product then gives exp(gamma)*log(z)/log(N) times
the uncomputed local correction above z. Restricting B to products of
four small odd primes times a power of two changes the sampling law.
The two-bit test below explores this issue empirically. No prime test
or prime-density calibration at 100 million digits is implied.
"""
import csv
import gzip
import hashlib
import json
from math import comb, exp, fsum, gcd, isqrt, log1p, prod
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
RANKED = WORK.parents[2]/"prime-candidate-shortcut/20261215"
sys.path.insert(0, str(Path.home()/"Projects/eff-prime-search"))
from gfn_quartets import axes, candidate, L, progression, require
from rank_public_effort import GAMMA, pm1_model
sys.path.insert(0, str(WORK))
from compare import D, lcm_exponent, trace


def mersenne():
    report = json.loads((RANKED/"effort-ranking.json").read_bytes())
    saved = RANKED/"opencsv-332192807-335544234-b76-95-a-1-pm0.csv.gz"
    raw = gzip.decompress(saved.read_bytes())
    require(hashlib.sha256(raw).hexdigest() == report["report_sha256"], "changed ranking")
    model = RANKED/"pm1prob.c"
    require(hashlib.sha256(model.read_bytes()).hexdigest() == report["pm1_source_sha256"],
            "changed model")
    survive = pm1_model(model)
    old, new = {}, {}
    for row in csv.DictReader(raw.decode().splitlines()):
        p, b = int(row["Exponent"]), int(row["TF"])
        b1 = int(row["P-1 B1"] or 0)
        b2 = int(row["P-1 B2"] or b1)
        factor = survive(p, b, b1, b2)
        old[p] = p*GAMMA*factor/(b-1)
        new[p] = p*factor/(b*exp(GAMMA))
    p = report["current"]["exponent"]
    first = sorted(old, key=lambda k: old[k]*k)
    second = sorted(new, key=lambda k: new[k]*k)
    require(len(first) == report["rows"] == 60057 and old[p] == report["current"]["odds_denominator"]
            and first[0] == report["top"][0]["exponent"], "ranking mismatch")
    return dict(p=p, counted=len(first), original_denominator=old[p], rough_denominator=new[p],
                odds_ratio=old[p]/new[p], old_rank=1+first.index(p), new_rank=1+second.index(p),
                original_top=first[:5], rough_top=second[:5], old_expected=fsum(1/x for x in old.values()),
                rough_expected=fsum(1/x for x in new.values()))


def divisors(values, primes):
    payload = " ".join(map(str, values[:16]+primes)).encode()
    with tempfile.TemporaryDirectory() as work:
        program = Path(work)/"band"
        subprocess.run(["c++", "-O3", "-std=c++17", HERE/"band.cpp", "-o", program], check=True)
        lines = subprocess.check_output([program], input=payload, timeout=25).decode().splitlines()
    require(lines.pop() == f"count {len(primes)}", "trial count mismatch")
    hits = {}
    for line in lines:
        rank, q = map(int, line.split())
        b = candidate(values, rank)["B"]
        require(0 <= rank < comb(16, 4) and 1 << 44 < q < 1 << 46 and pow(b, L, q) == q-1,
                "wrong divisor")
        hits.setdefault(rank, []).append(q)
    return hits


def quartet():
    values = axes()
    size = comb(16, 4)
    with gzip.open(WORK/"through44-factors.u32le.gz", "rb") as ledger:
        earlier = struct.unpack(f"<{size}I", ledger.read(size*4))
    for rank, t in enumerate(earlier):
        if t:
            q = t*2*L+1
            require(q < 1 << 44 and pow(candidate(values, rank)["B"], L, q) == q-1,
                    "earlier exclusion mismatch")
    q_all = progression(1 << 46)
    band = [q for q in q_all if q > 1 << 44]
    require(len(q_all)-len(band) == 142214, "earlier prime count")
    hits = divisors(values, band)
    excluded = {str(i): hits[i] for i in sorted(hits) if not earlier[i]}
    retained = [i for i, t in enumerate(earlier) if not t and i not in hits]
    smallest = min(retained, key=lambda i: candidate(values, i)["B"])
    require(candidate(values, smallest)["B"] < prod(values[:3])*values[16],
            "minimum may lie outside the sample")
    # For q=2Lt+1 the Legendre symbol (B/q) must equal (-1)^t.
    # Since q=1 mod 8, reciprocity gives (B/q)=product_i (q/p_i).
    odd = [x//(x & -x) for x in values[:4]]
    signs = [[0 if a == 0 else 1 if pow(a, (p-1)//2, p) == 1 else -1
              for a in range(p)] for p in odd]
    def allowed(q):
        return prod(row[q % p] for p, row in zip(odd, signs)) == (-1 if (q//(2*L)) % 2 else 1)
    eligible = [q for q in band if allowed(q)]
    require(all(allowed(q) for q in hits.get(0, [])), "Jacobi condition")
    # Uniform units model. For arbitrary bases, replace q-1 by q.
    prob = exp(fsum(log1p(-L/(q-1)) for q in band))
    restricted = exp(fsum(log1p(-2*L/(q-1)) for q in eligible))
    tail = (46/44)*exp(fsum(log1p(-L/q) for q in band))
    return dict(axes=values[:16], candidates=size, initial=earlier.count(0), final=len(retained),
                new_exclusions=excluded, all_hits=sum(map(len, hits.values())),
                distinct_trial_divisors=len({q for qq in hits.values() for q in qq}),
                smallest_survivor=candidate(values, smallest), trial_primes=len(band),
                eligible_for_minimum=len(eligible), uniform_rejection=1-prob,
                jacobi_rejection=1-restricted, observed=1-len(retained)/earlier.count(0),
                bateman_horn_two_bit_multiplier=tail)


def deeper(gfn, mers, baseline):
    b1 = baseline["b1"]
    survive = pm1_model(RANKED/"pm1prob.c")
    stage_one = survive(L, 46, b1, b1)
    def cost(plan):
        return (baseline["stage_one_steps"] + stage_one*2*plan["stage_two_operations"]
                + baseline["minimum_long_steps"]*survive(L, 46, b1, plan["b2"]))
    winner = min(baseline["all_plans"], key=cost)
    b2 = winner["b2"]
    first = second = 0
    exponent = 2*L*lcm_exponent()
    require(exponent.bit_length()-1 == baseline["stage_one_steps"], "unexpected exponent")
    for hits in gfn["new_exclusions"].values():
        q = hits[0]
        power = pow(3, exponent % (q-1), q)
        if power == 1:
            first += 1
            continue
        r = (q-1)//gcd(q-1, exponent)
        if b1 < r <= b2 and all(r % d for d in range(2, isqrt(r)+1)):
            center = (r+D//2)//D*D
            offset = abs(center-r)
            require(0 < offset < D//2 and gcd(offset, D) == 1
                    and trace(power, center, q) == trace(power, offset, q), "missed stage two")
            second += 1
    denominator = baseline["best_rough_denominator"]*44/46
    ms = baseline["t4_mersenne_ms"]*mers["p"]*mers["rough_denominator"]/(cost(winner)*denominator)
    return dict(b1=b1, b2=b2, first=first, second=second,
                misses=len(gfn["new_exclusions"])-first-second, equivalent_squares=cost(winner),
                rough_denominator=denominator, after_pm1=denominator*survive(L, 46, b1, b2),
                uniform_ms_at_46=ms)


def compare():
    mers = mersenne()
    gfn = quartet()
    baseline = json.loads((WORK/"bounded-comparison.json").read_bytes())
    crossover = baseline["break_even_ms"]/mers["odds_ratio"]
    source = dict(gimps="https://www.mersenne.org/various/math.php",
                  wagstaff="https://t5k.org/mersenne/heuristic.html",
                  bateman_horn="https://arxiv.org/html/1502.02800#S4")
    return dict(sources=source, mersenne=mers, quartets=gfn, previous_ms=baseline["break_even_ms"],
                uniform_ms_at_44=crossover,
                deeper_check=deeper(gfn, mers, baseline),
                with_local_adjustment_ms=crossover*gfn["bateman_horn_two_bit_multiplier"])


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: odds.py [--record]")
    result = compare()
    path = HERE/"result.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
    require(json.loads(path.read_bytes()) == result, "replay changed")
    print(result["mersenne"])
    print({k: v for k, v in result["quartets"].items() if k not in ["axes", "new_exclusions"]})
    print(result["deeper_check"])
    print(result["uniform_ms_at_44"], result["with_local_adjustment_ms"])
