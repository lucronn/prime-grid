"""Verify and time the complete public shallow screen on both arithmetic paths."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from subprocess import check_call, check_output
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from flint import fmpz

from gfn_family_four_sign_closure import selected_panel
from gfn_family_four_sign_generators import M, census, generator


# Independently counted on all raw edges by the two-sign Python join.
CONTROL = {167772161: 504355, 469762049: 183767, 1107296257: 78124, 1711276033: 50589,
           272596205569: 292, 273569284097: 294, 274475253761: 304, 274810798081: 321}


def payload(data):
    _, rows, scales, tags, left, right, d, t, masks = data
    assert (len(rows), len(scales), len(tags), len(d)) == (62071, 14979, 22404, 2594046)
    rank = {s: i for i, s in enumerate(scales)}
    positions = {p: i for i, p in enumerate(left.bases, 1)}
    ordered = sorted(tags, key=lambda tag: (tag % 2, tag))
    target = {tag: i for i, tag in enumerate(ordered)}
    remap = np.array([target[tag] for tag in tags], dtype=np.int32)
    start = np.searchsorted(d, np.arange(len(rows)+1))
    assert np.all(np.diff(start) > 0)
    low = remap[t[start[:-1]]]
    high = low+np.diff(start)
    assert np.array_equal(remap[t], np.arange(len(d))+(low-start[:-1])[d])
    lines = []
    for (a, b), output, lo, hi in zip(rows, left.outputs, low, high, strict=True):
        assert ordered[lo] % 2 == ordered[hi-1] % 2 == (a % 2 == 0)
        lines.append(f"{a} {b} {output} {lo} {hi}")
    lines.extend(f"{s} {j}" for s, j in zip(scales, right.outputs, strict=True))
    lines.extend(f"{rank[tag//2]} {tag % 2}" for tag in ordered)
    lines.extend(f"{a} {b}" for a, b in map(generator, left.bases))
    lines.extend(f"{x} {y}" for x, y in left.products)
    lines.extend(f"{p} {positions.get(p, 0)}" for p in right.bases)
    lines.extend(f"{x} {y}" for x, y in right.products)
    sizes = [len(group) for group in (rows, scales, tags, left.bases, left.products, right.bases, right.products)]
    assert sum(sizes) == len(lines)
    return " ".join(map(str, sizes)), "\n".join(lines)+"\n", masks


def compare(executable, data, roots, order, short=False):
    header, body, reference = data
    source, dest = executable.with_suffix(".txt"), executable.with_suffix(".bin")
    with source.open("w") as stream:
        stream.write(f"{header} {len(roots)} {order} {len(reference)}\n")
        stream.write(body)
        for q, zeta in roots:
            stream.write(f"{q} {zeta}\n")
    lines = check_output([executable, source, dest], text=True).splitlines()
    tag, ticks = lines[0].split()
    assert tag == "clock"
    totals = np.zeros((2, 2, 2, 2))
    wins = np.zeros((2, 2), dtype=int)
    history = []
    remaining = 2*len(reference)
    for pos, ((q, _), record) in enumerate(zip(roots, lines[1:], strict=True)):
        tag, prime, hits, after, *values = record.split()
        assert tag == "scan" and q == int(prime)
        hits, after = int(hits), int(after)
        assert 0 <= remaining-after <= hits and 0 <= after <= remaining
        if q in CONTROL:
            assert hits == CONTROL[q]
        history.append((q, hits, after))
        remaining = after
        times = np.array(values, dtype=np.int64).reshape(2, 2, 2)
        assert (times[:, 1, :] >= times[:, 0, :]).all() and (times > 0).all()
        totals[(order+pos) % 2] += times / (int(ticks), 10**9)
        wins += times[1] < times[0]
    actual = np.fromfile(dest, dtype=np.uint8)
    assert actual.shape == reference.shape and actual.max() <= 3
    assert int((actual & 1).sum()+(actual >> 1).sum()) == remaining
    assert np.all((actual & reference) == reference)
    if not short:
        assert np.array_equal(actual, reference)
    print("Native primes, order, signed hits, live, digest", len(roots), order,
          sum(v[1] for v in history), remaining, sha256(actual.tobytes()).hexdigest())
    if short:
        return
    for lead in (0, 1):
        print("Lead, direct list CPU/wall, direct total CPU/wall, shared list CPU/wall, shared total CPU/wall",
              lead, *(f"{v:.8f}" for v in totals[lead].flatten()))
    passed = bool(np.all(totals[:, 1, 1] < totals[:, 0, 1]))
    print("List and full wins CPU/wall", *wins.flatten(), "timing criteria", passed)
    return history, totals.sum(axis=0)


def main(args):
    begin = perf_counter()
    data = payload(selected_panel(args.live))
    print("Selection, input construction wall", perf_counter()-begin)
    roots = [(q, census.primitive_root8(q)) for q in range(8*M+1, 2**38, 8*M) if fmpz(q).is_prime()]
    assert len(roots) == 628
    probes = roots[:4]+roots[-4:]
    assert [q for q, _ in probes] == list(CONTROL)
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"joint"
        build = ["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-isystem",
                 "/opt/homebrew/include", Path(__file__).with_suffix(".cpp"),
                 "-L/opt/homebrew/lib", "-lgmpxx", "-lgmp", "-o", binary]
        check_call([*build, "-O1", "-fsanitize=undefined", "-fno-sanitize-recover=all"])
        compare(binary, data, probes, 0, short=True)
        if args.check_only:
            return
        check_call([*build, "-O3"])
        forward, first = compare(binary, data, roots, 0)
        reverse, second = compare(binary, data, roots, 1)
        assert forward == reverse
        prior, shared = first+second
        print("Pooled prior, shared, speedups, list then full by CPU/wall",
              *(f"{x:.8f}" for x in np.stack((prior, shared, prior/shared)).flatten()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--live", type=Path, help="Verified 38-bit array, recomputed by default")
    cli.add_argument("--check-only", action="store_true", help="UBSan controls only")
    main(cli.parse_args())
