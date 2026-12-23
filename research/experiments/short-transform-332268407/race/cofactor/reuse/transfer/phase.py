"""Compute the expected base-3 phase on a Mersenne number and its prime complements."""

import csv
import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys

from flint import ctx, fmpz

HERE = Path(__file__).resolve().parent
COFACTOR = HERE.parents[1]
RANKING = HERE.parents[2] / "broad-screen"
sys.path.insert(0, str(RANKING))
import rank


def phase(p):
    quotient = (pow(3, p-1, p*p)-1)//p
    return 3*quotient*pow(4, -1, p) % p


def sign(q):
    return 1 if q % 12 in (1, 11) else -1


def local_phase(p, q):
    """Recover the shift of the signed power of 2 modulo a known prime factor."""
    assert fmpz(q).is_prime() and q % (2*p) == 1 and pow(2, p, q) == 1
    value = pow(3, (q-1)//(2*p), q)
    target = sign(q)*value % q
    width = isqrt(p)+1
    table = {}
    x = 1
    for j in range(width):
        table[x] = j
        x = (2*x) % q
    step = pow(x, -1, q)
    x = target
    for i in range(width):
        if x in table:
            shift = (width*i + table[x]) % p
            assert pow(2, shift, q) == target
            return shift
        x = x*step % q
    raise ValueError("unit missing from the order-p subgroup")


def projection(p, q):
    """Compute 3^E mod q without constructing the exponent E."""
    numerator = (pow(2, p-1, p*(q-1))-1) % (p*(q-1))
    assert numerator % p == 0
    return pow(3, numerator//p, q)


def small_controls():
    counts = dict(parents=0, primes=0, composites=0, projected_factors=0,
                  proper_prime_complements=0, composite_complements_rejected=0,
                  composite_complements_passing=0)
    cases = []
    for p in range(5, 132, 2):
        if not fmpz(p).is_prime():
            continue
        m = (1 << p) - 1
        y = pow(3, (m-1)//(2*p), m)
        assert ((m-1)//(2*p)).bit_length() == p-p.bit_length()
        factors = [(int(q), e) for q,e in fmpz(m).factor()]
        assert prod(q**e for q,e in factors) == m
        shifts = {q: local_phase(p, q) for q,e in factors}
        assert sum(e*shifts[q] for q,e in factors) % p == phase(p)
        assert all(projection(p, q) == y % q for q,_ in factors)
        counts["projected_factors"] += len(factors)
        prime = bool(fmpz(m).is_prime())
        if prime:
            assert y == m - (1 << phase(p))
        counts["parents"] += 1
        counts["primes" if prime else "composites"] += 1
        divisors = [(1,0)]
        for q,e in factors:
            divisors = [(f*q**j, t + j*shifts[q]) for f,t in divisors for j in range(e+1)]
        for f,shift in divisors:
            c = m//f
            if f == 1 or c == 1:
                continue
            k = (f-1)//(2*p)
            expected = sign(c)*pow(2, (phase(p)-shift) % p, c)*pow(3, k, c) % c
            matches = y % c == expected
            if fmpz(c).is_prime():
                assert matches
                counts["proper_prime_complements"] += 1
                if c > f and len(cases) < 3:
                    cases.append(dict(p=p, f=f, prime=c, y=y, predicted_mod_prime=expected))
            else:
                key = "composite_complements_" + ("passing" if matches else "rejected")
                counts[key] += 1
    return dict(counts=counts, examples=cases)


def archive():
    saved = json.loads((COFACTOR/"proof_cost.json").read_bytes())
    result = []
    for group, rows in saved.items():
        for row in rows:
            p = row["p"]
            assert fmpz(p).is_prime()
            with (COFACTOR/f"M{p}.csv").open() as stream:
                records = list(csv.DictReader(stream))
            assert all(int(r["Exponent"]) == p for r in records)
            factors = sorted({int(r["Factor"]) for r in records})
            f = prod(factors)
            assert int(row["divisor"]) == f and pow(2, p, f) == 1
            assert gcd((pow(2, p, f*f)-1)//f, f) == 1
            shifts = []
            for q in factors:
                shift = local_phase(p, q)
                observed = projection(p, q)
                predicted = -pow(2, phase(p), q) % q
                shifts.append(dict(factor=str(q), local_shift=shift, projected_y=str(observed),
                                   parent_prediction=str(predicted)))
            k = (f-1)//(2*p)
            assert 2*p*k+1 == f
            result.append(dict(p=p, source=group, parent_shift=phase(p),
                               proper_factor_records=shifts, k=str(k),
                               cofactor_sign=-sign(f),
                               cofactor_shift=(phase(p)-sum(v["local_shift"] for v in shifts)) % p,
                               saved_binary_steps=(f-1).bit_length()-k.bit_length()))
    flat = [x for r in result for x in r["proper_factor_records"]]
    failures = sum(x["projected_y"] != x["parent_prediction"] for x in flat)
    assert len(set(x["p"] for x in result)) == len(result) == 50
    return dict(parents=len(result), factors=len(flat), parent_mismatches=failures,
                removed_steps=sorted(set(x["saved_binary_steps"] for x in result)),
                records=result)


def ranked():
    sources = {}
    candidates, counts = rank.get_inputs(False, sources)
    ranking = json.loads((RANKING/"ranking.json").read_bytes())
    assert ranking["reports"] == counts
    assert all(ranking["sources"][k] == v for k,v in sources.items())
    assert all(fmpz(p).is_prime() for p in candidates)
    leaders = [ranking["leaders"][0]["p"], ranking["current"]["p"]]
    return dict(total=len(candidates), zero_phase=[p for p in candidates if phase(p) == 0],
                examples=[dict(p=p, shift=phase(p), ones_in_prediction=p-1,
                               power_bits=p-p.bit_length()) for p in leaders])


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    ctx.threads = 1
    results = dict(small=small_controls(), ranking=ranked(), archive=archive())
    path = HERE/"phase.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(results, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == results
    print(results["small"], results["ranking"])
    print({k:v for k,v in results["archive"].items() if k != "records"})


if __name__ == "__main__":
    main()
