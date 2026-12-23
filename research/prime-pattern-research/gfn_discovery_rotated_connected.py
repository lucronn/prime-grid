"""Check two consecutive full-size squares from one sparse signed integer.

Use ordinary integer convolution on sparse maps. A nonzero word in any of
the eleven inverse or emitted planes, the carry, or the output parity forces
a record. Test the union of these positions and the predicted support.
"""

from collections import Counter
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gfn_discovery_parity_check import GUARD, N, center, output_limit
from gfn_discovery_rotated_carry import RADICES, S, T
from gfn_discovery_rotated_chain import columns
from gfn_discovery_rotated_emit import plan
from gfn_discovery_rotated_native import sources
from gfn_skip_layers import rounded


def accumulate(out, i, value):
    wraps, i = divmod(i, N)
    out[i] += -value if wraps % 2 else value
    if not out[i]:
        del out[i]


def square(digits, factor):
    result = Counter()
    for i, x in digits.items():
        for j, y in digits.items():
            accumulate(result, i+j, factor*x*y)
    return result


def endpoint(stored, expected, radix):
    """Verify J*stored = S*expected at J=C modulo C^N+1 by local carries."""
    delta = Counter()
    for i, x in stored.items():
        accumulate(delta, i+1, x)
    for i, x in expected.items():
        accumulate(delta, i, -S*x)
    for _ in range(4):
        if not delta:
            return True
        for i, value in list(delta.items()):
            carry = (value+radix//2)//radix
            accumulate(delta, i, -radix*carry)
            accumulate(delta, i+1, carry)
    return not delta


def run_headers(folder, p, digits, generate):
    headers = generate("wings", p.radix)
    for name, content in headers.items():
        (folder/name).write_text(content)
    (folder/"replay.hpp").write_text(columns("wings", headers[rounded.LAYOUT]))
    binary = folder/"connected"
    run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O2",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=30)
    rows = []
    for i, x in digits.items():
        encoded = [center(x*sigma, q) for q, _, _, sigma in p.fields]
        rows.append(" ".join(map(str, (i, x & 1, *encoded))))
    result = run([binary], input="\n".join(rows)+"\n", text=True, stdout=PIPE, check=True, timeout=45)
    records = {3: {}, 1: {}}
    for line in result.stdout.splitlines():
        a, i, h, bit, *row = map(int, line.split())
        assert 0 <= i < N and i not in records[a] and len(row) == 22
        records[a][i] = h, bit, row[:11], row[11:]
    return records


def verify(p, factor, digits, records):
    c = square(digits, 1)
    assert max(map(abs, c.values())) <= GUARD*S*T
    # Use the actual signed inverse representatives to reconstruct the
    # even lift. Exact divisibility checks the full five-field recurrence.
    lift, carry = Counter(), Counter()
    zero = [0]*11
    empty = (0, 0, zero, zero)
    caps = [output_limit(q) for q, *_ in p.fields]
    for i in c.keys() | records.keys():
        h, _, inverse, _ = records.get(i, empty)
        lift[i] = sum(x*w for x, w in zip(inverse[:5], p.parts, strict=True))
        carry[i] = h
        assert lift[i] % 2 == 0 and abs(h) <= 10_801_059
        for j, (q, denom, target, _) in enumerate(p.fields):
            raw = lift[i] if j < 5 else c[i]
            assert abs(inverse[j]) <= caps[j] and (inverse[j]*denom-target*raw) % q == 0
    result = Counter()
    for i in lift.keys() | {(k+1) % N for k in lift}:
        prev = (i-1) % N
        sign = 1 if i else -1
        d, rem = divmod(p.radix*lift[i]+sign*(c[prev]-lift[prev]), S)
        assert rem == 0
        h, bit, _, out = records.get(i, empty)
        draw = 8*((i*971+3) & 8191)+4
        # Check the exact rounding independently of both projection matrices.
        predicted, remainder = divmod(factor*d*65536+draw*p.radix, 65536*p.radix)
        assert 4*p.radix <= remainder <= 65532*p.radix and h == predicted
        e = factor*d-p.radix*h+sign*carry[prev]
        assert abs(e) <= p.radix and bit == (e & 1)
        for x, (q, _, _, sigma) in zip(out, p.fields, strict=True):
            assert abs(x) < q and (x-e*sigma) % q == 0
        if e:
            result[i] = e
    nonzero = sum(x != 0 for x in lift.values())
    assert (nonzero > 0) == (factor == 1)
    print("Factor, records, nonzero lifts, carries, output digits",
          factor, len(records), nonzero, sum(x != 0 for x in carry.values()), len(result))
    return result


def main(radix=max(RADICES), generate=sources):
    p = plan(radix)
    # Straddle the carry and row boundaries, the half-length parity split
    # and the negacyclic wrap. Each plane represents this same integer.
    expected = {0: 3, 16: 8, 127: -5, 2048: 7, N//2: -9, N-16: 17}
    digits = Counter()
    for i, x in expected.items():
        accumulate(digits, i-1, S*x)
    assert endpoint(digits, expected, p.radix)
    with TemporaryDirectory() as tmp:
        records = run_headers(Path(tmp), p, digits, generate)
    for factor in (3, 1):
        digits = verify(p, factor, digits, records[factor])
        expected = square(expected, factor)
        assert endpoint(digits, expected, p.radix)
        damaged = digits.copy()
        damaged[N-1] += 1
        assert not endpoint(damaged, expected, p.radix)
    print("Inverse words, emitted words, parity bits", 22*N, 22*N, 2*N)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the full-length connected checks")
    main()
