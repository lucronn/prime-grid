"""Reproduce the 42 columns in the 5:8 view and their 420 one-step controls.

Pass the four-product executable and the two census output files. The
default compares all data with the HTML. Use --emit for the JS array.
Python 3.10+, standard library.
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
import json
from math import gcd
from pathlib import Path
import subprocess


def read(path, count):
    rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()]
    assert len(rows) == count and rows == sorted(set(rows))
    assert all(len(row) == 5 and gcd(*row) == 1 for row in rows)
    return rows


def variants(row):
    yield row
    for i in range(5):
        for delta in (-1, 1):
            yield row[:i]+(row[i]+delta,)+row[i+1:]


def evaluate(program, inputs):
    assert all(min(row) > 0 and sum(row) <= 2235 for row in inputs)
    text = "".join(" ".join(map(str, row))+"\n" for row in inputs)
    out = subprocess.run([program.resolve(), "--exact"], input=text, text=True,
                         stdout=subprocess.PIPE, check=True)
    results = [tuple(map(int, line.split())) for line in out.stdout.splitlines()]
    assert [entry[:5] for entry in results] == inputs
    assert all(len(entry) == 11 and set(entry[5:]) <= {2, 3, 4, 5} for entry in results)
    return [entry[5:] for entry in results]


def group_2097(row):
    weights = [Fraction(x, d) for x, d in zip(row, (27, 30, 48, 82, 87), strict=True)]
    a, b, c, _, e = weights
    assert b == c
    if a == b:
        return "a+b+c"
    if e == b:
        return "b+c+e"
    assert e == 2*b and 2067+2049+2*2010 <= 8191
    return "b+c+2e"


def verify(pairs, triples, program):
    controls = [case for row in triples for case in variants(row)]
    assert len(set(controls)) == 462
    results = evaluate(program, pairs+controls)
    pair_costs = results[:len(pairs)]
    assert all(sorted(row)[:3] in ([2, 3, 4], [2, 3, 5]) for row in pair_costs)
    assert Counter(map(sum, pair_costs)) == {24: 14, 25: 92}
    costs = results[len(pairs):]
    assert Counter(costs[::11]) == {(3, 5, 3, 5, 5, 3): 38, (3, 5, 3, 4, 5, 3): 4}
    assert Counter(map(group_2097, triples)) == {"a+b+c": 38, "b+c+e": 3, "b+c+2e": 1}
    assert [case for case, result in zip(triples, costs[::11], strict=True) if sum(result) == 23] == [
        (63, 70, 112, 90, z) for z in (142, 213, 284, 852)]
    data = []
    changes = Counter()
    for i, row in enumerate(triples):
        chunk = costs[11*i:11*(i+1)]
        assert all(result[2] == 4 for result in chunk[3:7])
        assert all(result[2] == 3 for result in chunk[7:9])
        for result in chunk[1:]:
            changes[sum(result)-sum(chunk[0])] += 1
        data.append([list(row), ["".join(map(str, result)) for result in chunk]])
    assert changes == {0: 4, 1: 39, 2: 183, 3: 191, 4: 3}
    return data


def price():
    baseline = Fraction("2475.990955")
    # Even if only two rows are cheap, at most one can cost two.
    # The 21-product cases have all been eliminated by the two censuses.
    best = max(16*(30-sum(rows))-8*(10-rows[0]-rows[1])
               for rows in combinations_with_replacement(range(2, 6), 6)
               if sum(rows) >= 22 and rows[1] >= 3)
    assert best == 96
    for cuts in range(7, 11):
        gross = best+15*(7+cuts)
        ceiling = gross-15  # N >= 11
        budgets = [9+2*(gross-baseline*rate)//15 for rate in (Fraction(".12414"), Fraction(".11952"))]
        print(cuts, ceiling, f"{float(100*ceiling/baseline):.6f}%", *budgets)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program", type=Path)
    parser.add_argument("pairs", type=Path)
    parser.add_argument("triples", type=Path)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    data = verify(read(args.pairs, 106), read(args.triples, 42), args.program)
    if args.emit:
        print("[\n  "+",\n  ".join(json.dumps(row) for row in data)+"\n]")
        return
    html = Path(__file__).with_name("gfn_family_four_sign_pell24.html").read_text()
    embedded, _ = json.JSONDecoder().raw_decode(html.split("const bridgeCases = ", 1)[1])
    assert embedded == data
    print("Verified all 42 settings and 420 changes")
    price()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
