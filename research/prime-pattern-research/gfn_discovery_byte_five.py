"""Reproduce the inverse five-sum test, or verify saved scanner logs."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_byte_five_replay as replay
from gfn_discovery_byte_projection import FIELDS, root, staged, threshold

HERE = Path(__file__).resolve().parent
PAIR = "directions total min_peak zero zero_pass pure0 pure1 pure2 first0 first1 first2".split()
JOIN = "long long_h1 fallback pairs dependent both norm tested exact".split()


def field(q):
    radius = threshold(q, 2, 5)//replay.DIGIT
    coefficients = [v for row in staged(q, root(q, 16)) for v in row]
    return " ".join(map(str, [q, radius, *coefficients]))+"\n"


def reproduce(folder):
    binary = folder/"five"
    source = HERE/"gfn_discovery_byte_five.cpp"
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", source, "-o", binary], check=True)
    run([binary, "--self-test"], check=True)
    full = "".join(map(field, FIELDS))

    def scan(name, args, data):
        path = folder/name
        with path.open("w") as log:
            run([binary, *map(str, args)], input=data, text=True, stdout=log, check=True)
        return path

    return (scan("baseline", (0, 6, 100, -2), full), scan("full", (0, 6, 110), full),
            scan("sample01", (0, 0, 110, 1), field(FIELDS[0])),
            scan("sample04", (0, 0, 110, 4), field(FIELDS[0])))


def pair_records(path):
    result = {}
    for line in path.read_text().splitlines():
        if line.startswith("Pair "):
            q, i, j, *values = map(int, line.split()[1:])
            assert (q, i, j) not in result
            result[q, i, j] = Counter(dict(zip(PAIR, values, strict=True)))
    return result


def join_records(path, pairs):
    result = {}
    maps = replay.layouts()
    key = None
    for line in path.read_text().splitlines():
        tag, *fields = line.split()
        if tag == "Pair":
            assert key is None
            key = q, i, j = tuple(map(int, fields[:3]))
            rows = staged(q, root(q, 16))
            inputs = [(a*256**k % q, b*256**k % q)
                      for a, b in zip(rows[i], rows[j], strict=True) for k in range(4)]
            directions = len({a*pow(b, -1, q) % q for a, b in inputs})
            assert directions == pairs[key]["directions"]
            checked = 0
        elif tag == "Check":
            modulus, w, v, *slots = map(int, fields)
            assert key is not None and modulus == q and tuple(slots) in maps
            assert not replay.exact(q, tuple(slots), inputs, w, v)
            checked += 1
        elif tag == "Join":
            modulus, first, second, *counts = map(int, fields)
            assert key == (modulus, first, second) and key not in result
            stats = Counter(dict(zip(JOIN, counts, strict=True)))
            assert checked == min(8, stats["tested"])
            assert stats["fallback"] <= stats["tested"] <= stats["fallback"]+stats["norm"]
            assert stats["dependent"]+stats["both"] <= stats["pairs"]
            assert stats["exact"] == 0
            stats["rechecked"] = checked
            result[key] = stats
            key = None
        else:
            assert tag == "Pool", line
    assert key is None and result.keys() == pairs.keys()
    return result


def controls():
    """Plant 32 valid targets for each signed layout, including both digit endpoints."""
    q = FIELDS[0]
    w, v = 65536, 65537
    digits = [tuple(((n*41+i*73) % 257)-128 for i in range(5)) for n in range(30)]
    digits.extend([(-128,)*5, (128,)*5])
    maps = replay.layouts()
    for slots in maps:
        inputs = []
        for row in digits:
            a = row[0]+256*row[1]+w*(row[2]+256*row[3])
            b = sum(replay.sign(k)*row[abs(k)-1]*c
                    for k, c in zip(slots, (1, 256, v, 256*v), strict=True))
            inputs.append((a % q, b % q))
        assert replay.exact(q, slots, inputs, w, v)
    print("Planted layouts", len(maps), "signed", maps.total())


def compare(sample, partner, pairs, joins):
    (key, record), = pair_records(sample).items()
    assert key == (FIELDS[0], 0, partner)
    assert record == pairs[key]
    totals = replay.main(sample, None, expected=key)
    for h, stats in enumerate(totals):
        for name in ("first", "pure"):
            assert stats[name] == pairs[key][name+str(h)]
    independent = sum(totals, Counter())
    expected = joins[key]
    assert expected["dependent"] == 0
    for name in ("long", "fallback", "pairs", "norm", "exact"):
        assert independent[name] == expected[name], name
    assert independent["minima"]+independent["fallback"] == expected["tested"]


def verify(baseline, full, sample01, sample04):
    pairs = pair_records(full)
    assert set(pairs) == {(q, i, j) for q in FIELDS for i, j in combinations(range(8), 2)}
    assert pairs == pair_records(baseline)
    joins = join_records(full, pairs)
    print("Matched pair records", len(pairs))
    labels = PAIR[1:2]+PAIR[3:]+JOIN+["rechecked"]
    print("q", *labels)
    total = Counter()
    for q in FIELDS:
        current = Counter()
        for key, stats in pairs.items():
            if key[0] != q:
                continue
            assert stats["zero_pass"] == stats["first2"] == 0
            if stats["directions"] == 8:
                assert stats["first0"] == stats["first1"] == 0
            current.update(stats)
            current.update(joins[key])
        print(q, *(current[k] for k in labels))
        total.update(current)
    print("Total", *(total[k] for k in labels))
    compare(sample01, 1, pairs, joins)
    compare(sample04, 4, pairs, joins)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--saved", nargs=4, type=Path, metavar=("BASELINE", "FULL", "PAIR01", "PAIR04"),
                        help="R-only scan, 110%% scan and field 0 dumps for pairs (0,1) and (0,4)")
    args = parser.parse_args()
    controls()
    with TemporaryDirectory() as temp:
        verify(*(args.saved or reproduce(Path(temp))))
