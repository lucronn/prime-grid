"""Check large binary divisibility of factors and apply it to archived powers."""
import csv
import gzip
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import sys

from flint import ctx, fmpz
from check import archive, family

HERE = Path(__file__).resolve().parent
CROSS = HERE.parent / "factor-crosscheck"
sys.path.insert(0, str(CROSS))
import audit


def v2(value):
    return (value & -value).bit_length() - 1


def wide_divisors(p, sign):
    """Construct all allowed proper divisor pairs at s >= p/4."""
    pairs = set()
    if p % 3 == 0:
        factor = (1 << (p // 3)) + sign
        pairs.add((factor, ((1 << p)+sign) // factor))
    if sign == -1 and p == 11:
        pairs.add((23, 89))
    if sign == 1 and p % 4 == 2:
        half = 1 << (p // 2)
        offset = 1 << ((p + 2) // 4)
        pairs.add((half - offset + 1, half + offset + 1))
    assert all(1 < a < b and a*b == (1 << p)+sign for a,b in pairs)
    return pairs


def factorizations():
    totals = {}
    for sign in (-1, 1):
        tested = divisors = matches = 0
        for p in range(11, 121):
            if sign == -1 and p % 2 == 0:
                continue
            number = (1 << p) + sign
            factors = fmpz(number).factor()
            assert all(prime.is_prime() for prime,_ in factors)
            assert prod(int(q)**e for q,e in factors) == number
            values = [1]
            for q,e in factors:
                values = [d*int(q)**i for d in values for i in range(e+1)]
            found = set()
            for q in values:
                if q == 1 or q == number:
                    continue
                divisors += 1
                s = max(v2(q-1), v2(q+1))
                if 4*s >= p:
                    complement = number // q
                    found.add(tuple(sorted((q, complement))))
            assert found == wide_divisors(p, sign), (p, sign, found)
            tested += 1
            matches += len(found)
        totals[str(sign)] = dict(numbers=tested, proper_divisors=divisors,
                                 exceptional_pairs=matches)
    return totals


def reduced_forms():
    # If g*k^2 > 4 and g >= 2 then at a reduced positive point x*y <= 4.
    # Hence y must be 2 or 4 and g divides y². Scan all k consistent
    # with the reduced equation k*(xy-1) = x²+y²/g.
    cells = []
    for x in range(1, 5):
        for y in range(2, 1+4//x, 2):
            for g in (2, 4, 8, 16):
                if y*y % g:
                    continue
                k, extra = divmod(x*x + y*y//g, x*y-1)
                if extra or g*k*k <= 4 or 2*x > k*y or 2*y > g*k*x:
                    continue
                assert g*x*x - g*k*x*y + y*y == -g*k
                cells.append([g,k,x,y])
    assert sorted(cells) == [[2,2,2,2], [2,3,1,2], [4,2,1,2], [8,1,1,4]]
    # At g=1 the product is at most 3. Retain both orientations.
    odd_cells = []
    for x in range(1, 4):
        for y in range(1, 1+3//x):
            if x*y == 1:
                continue
            k, extra = divmod(x*x + y*y, x*y-1)
            if extra or k <= 2 or 2*x > k*y or 2*y > k*x:
                continue
            odd_cells.append([1,k,x,y])
    assert odd_cells == [[1,5,1,2], [1,5,2,1]]

    # Breadth first closure under the two coordinate reflections.
    def closure(g, k, x, y, modulus):
        states = {(x,y)}
        todo = [(x,y)]
        while todo:
            a,b = todo.pop()
            for new in (((k*b-a) % modulus,b), (a,(g*k*a-b) % modulus)):
                if new not in states:
                    states.add(new)
                    todo.append(new)
        return sorted({b for _,b in states})
    checks = []
    for g,k,x,y in cells + odd_cells:
        modulus = 16 if (g,k) == (2,3) else 8
        residues = closure(g,k,x,y,modulus)
        assert 0 not in residues and (modulus == 8 or 8 not in residues)
        checks.append(dict(seed=[g,k,x,y],modulus=modulus,residues=residues))
    return checks


def afternoon():
    receipt = json.loads((CROSS / "afternoon.json").read_bytes())
    reports = audit.load_sources()
    parents,_,known = audit.inventory(reports)
    sources = audit.sources()[1]
    recent = gzip.decompress((CROSS / "afternoon.html.gz").read_bytes())
    bad_projections = set()
    for key, info in receipt["sources"].items():
        raw = recent if key == "recent.html.gz" else reports[key].encode()
        assert info["url"] == sources[key] and info["sha256"] == sha256(raw).hexdigest()
        if not key.endswith(".csv.gz"):
            continue
        for row in csv.reader(raw.decode().splitlines()):
            if not row or not row[0].isdigit():
                continue
            p = int(row[0])
            if key == "all-prpcf.csv.gz":
                # These rows correspond to published factors, checked in inventory().
                continue
            if key == "all-ll.csv.gz":
                expected = 0
            elif row[5] in ("1","4") and row[6] == "3":
                expected = 1 if row[5] == "1" else (1 << 64)-4
            else:
                continue
            given = row[3].upper().rstrip("_")
            if not f"{expected:016X}".startswith(given):
                bad_projections.add(p)
    old = audit.parse_factors(reports["recent.html.gz"], "recent")
    new = audit.parse_factors(recent.decode(), "recent")
    assert old.items() <= new.items()
    added = new.keys() - old.keys()
    observed = dict(parents=len(parents), factor_count=len(new),
                    new_pairs=sorted([p,str(q)] for p,q in added),
                    new_matches=sorted([p,str(q)] for p,q in added if p in parents))
    assert observed == receipt["results"]
    assert parents == bad_projections | {p for p,_ in known}
    return dict(exponents=len(parents), contradictions_if_accurate=len(bad_projections),
                new_factors=len(added), matches=len(observed["new_matches"]))


def periods():
    # Over every odd prime-power factor, extension field orders divide
    # q^i-1 up to odd factors. Check the dyadic estimate directly.
    cases = 0
    for p in (11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59):
        number = (1 << p)-1
        for q,_ in fmpz(number).factor():
            q = int(q)
            if q == number:
                continue
            bound = 3 if p == 11 else (p-1)//4
            for i in range(1, 65):
                assert v2(q**i-1) <= bound + i.bit_length()-1
                cases += 1
    return cases


def main():
    ctx.threads = 1
    source = archive()
    assert source["largest_p"] == 1_000_000_007
    mersenne_limit = (source["largest_p"]-1)//4
    fermat = json.loads((HERE.parents[1]/"fermat/audit.json").read_bytes())
    assert [row["n"] for row in fermat["cases"]] == [29,30]
    for row in fermat["cases"]:
        p = 1 << row["n"]
        assert not wide_divisors(p, 1)
        for q in row["factors"]:
            assert 1 < q and q.bit_length() < p and pow(2,p,q) == q-1
    combined = max(mersenne_limit, ((1 << 30)-1)//4)
    pool = family(combined)
    assert combined == 268_435_455 and pool["gap"] == 63_757_297
    result = dict(exhaustive=factorizations(), reduced=reduced_forms(),
                  matrix_checks=periods(), archive=afternoon(),
                  mersenne_limit=mersenne_limit, mixed_limit=combined,
                  mersenne_only_gap=pool["m"]-mersenne_limit, pool=pool)
    path = HERE/"quarter.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result,out,indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result["exhaustive"],result["matrix_checks"],result["archive"],pool["gap"])


if __name__ == "__main__":
    main()
