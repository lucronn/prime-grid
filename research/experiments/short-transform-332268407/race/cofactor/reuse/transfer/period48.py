"""Recover all nine power-residue symbols from p mod 48 and test the period."""

from collections import Counter
import json
from math import gcd
from pathlib import Path
import sys

from flint import ctx, fmpz
from characters import joint_signature, direct

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[2] / "broad-screen"
sys.path.insert(0, str(ARCHIVE))
import rank


def small_field_formula(p):
    """Use only the three odd ramified rational primes 7, 17, 5."""
    first = pow(1 - pow(4, p, 7), 3, 7)
    second = pow(1 - pow(3, p, 7), 3, 7)
    assert first in (1, 6) and second == 6
    log17 = {pow(8, e, 17): e for e in range(8)}
    u = log17[pow(1 - pow(6, p, 17), 2, 17)]
    # At 5 the field elements are a + b*t with t^2=2, and zeta maps to 2*t.
    zeta = (1, 0)
    log5 = {}
    for e in range(8):
        log5[zeta] = e
        a,b = zeta
        zeta = (4*b % 5, 2*a % 5)
    c = pow(2, (p-1)//2, 5)
    cube = ((1+6*c*c) % 5, (-3*c-2*c**3) % 5)
    return [0, 0, 0, 0 if first == 1 else 4, 4, 0, 0, u, log5[cube]]


def observe(p):
    n = (1 << p) - 1
    factors = [(int(q), int(e)) for q,e in fmpz(n).factor()]
    return joint_signature(p, factors), len(factors) == 1 and factors[0][1] == 1


def ll_prime_signature(p):
    """Use the full LL test before computing a signature in the quadratic field."""
    modulus = (1 << p) - 1
    x = 4
    for _ in range(p-2):
        x = (x*x-2) % modulus
    assert x == 0
    return direct(modulus, 1 << ((p+1)//2))


def coverage(table):
    sources = {}
    candidates, expected = rank.get_inputs(False, sources)
    report = json.loads((ARCHIVE/"ranking.json").read_bytes())
    assert expected == report["reports"]
    assert all(record == report["sources"][name] for name,record in sources.items())
    assert all(fmpz(p).is_prime() for p in candidates)
    counts = Counter(p % 48 for p in candidates)
    assert counts.keys() == table.keys()
    leaders = [report["leaders"][0]["p"], report["current"]["p"]]
    return dict(total=len(candidates), classes={str(k):counts[k] for k in sorted(counts)},
                smallest=min(counts.values()), largest=max(counts.values()),
                max_concentration=len(candidates)/min(counts.values()),
                leaders=[dict(p=p, residue=p%48, signature=table[p%48]) for p in leaders])


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    ctx.threads = 1
    table = {}
    controls = []
    for p in range(11, 128, 2):
        if gcd(p, 48) != 1:
            continue
        vector, prime = observe(p)
        assert small_field_formula(p) == vector
        key = p % 48
        if p < 59:
            table[key] = vector
        else:
            assert table[key] == vector
        controls.append((p, key, prime))
    assert len(table) == len({tuple(r) for r in table.values()}) == 16
    assert len({(r[3], r[7], r[8]) for r in table.values()}) == 16
    for p in (521, 607, 1279):
        assert ll_prime_signature(p) == table[p % 48] == small_field_formula(p)
        controls.append((p, p % 48, True))
    examples = {}
    for p,key,prime in controls:
        examples.setdefault(key, {})[prime] = p
    mixed = [[key, row[True], row[False]] for key,row in sorted(examples.items()) if len(row)==2]
    assert all(row["vector"] == table[row["p"]%48]
               for row in json.loads((HERE/"characters.json").read_bytes())["cases"])
    result = dict(table={str(k):table[k] for k in sorted(table)},
                  controls=len(controls), held_out=len(controls)-len(table),
                  prime_exponents=[p for p,_,prime in controls if prime],
                  mixed_class_prime_composite=mixed, ranking=coverage(table))
    for leader in result["ranking"]["leaders"]:
        assert small_field_formula(leader["p"]) == leader["signature"]
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result["controls"], result["held_out"], mixed, result["ranking"])


if __name__ == "__main__":
    main()
