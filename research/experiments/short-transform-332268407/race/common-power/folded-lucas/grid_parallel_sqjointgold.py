"""Check the binary splitting rule against Prime Grid and direct representations."""
from math import isqrt
from pathlib import Path
from subprocess import run
from time import process_time

from flint import arb, ctx
import numpy as np

VIEWER = Path.home() / "Pictures/Prime Grid/Explore Prime Grid.html"
MAX_DEPTH = 23


def viewer_lines(depth):
    """Read the 3 and 5 mod 8 progressions with the viewer's own sieve."""
    html = VIEWER.read_text()

    def take(start, stop):
        first = html.index(start)
        return html[first:html.index(stop, first)]

    js = "\n".join([
        "'use strict';",
        take("const originalWidth=", "const options=new URLSearchParams"),
        take("const small = [];", "function at("),
        take("const inverseByStride=", "function primeLine("),
        f"const count=2**{depth};",
        """
        if (8*count > last) throw Error('outside viewer');
        for (const r of [3,5]) {
          const row=primeProgression(8*(count-1)+r, count, 8);
          process.stdout.write(Buffer.from(row.reverse()));
        }
        """,
    ])
    data = run(["node", "-"], input=js.encode(), capture_output=True, check=True)
    return np.frombuffer(data.stdout, np.uint8).reshape(2, 1 << depth)


def check_viewer(p, q):
    """Cross-check both viewer progressions with an ordinary odd-only sieve."""
    limit = 8*len(p)
    odd = np.ones(limit//2, dtype=np.uint8)
    odd[0] = 0
    for d in range(3, isqrt(limit), 2):
        if odd[d//2]:
            odd[d*d//2::d] = 0
    assert np.array_equal(odd[1::4], p)
    assert np.array_equal(odd[2::4], q)
    print("Prime counts on the two lines", int(p.sum()), int(q.sum()))


def representations(depth, weight):
    """Entry i counts positive odd (x,y) with x²+weight*y² = 8i+1+weight."""
    limit = 8 << depth
    squares = np.arange(1, isqrt(limit)+1, 2, dtype=np.int64)**2
    assert len(squares) < 65536
    counts = np.zeros(1 << depth, dtype=np.uint16)
    for v in weight*squares:
        if v >= limit:
            break
        end = (isqrt(limit-v)+1)//2
        # For fixed v each index is distinct.
        counts[(squares[:end]+v)//8] += 1
    return counts


def core_marks(prime, residue):
    """Build all eligible p*s² independently from the prime bits."""
    limit = 8*len(prime)
    expected = prime.copy()
    for s in range(3, isqrt((limit-1)//residue)+1, 2):
        last = ((limit-1)//(s*s)-residue)//8
        cores = 8*np.flatnonzero(prime[:last+1])+residue
        for p in cores[s % cores == 0]:
            quotient = s
            odd = False
            while quotient % p == 0:
                quotient //= p
                odd = not odd
            if odd:
                cores[cores == p] = 0
        cores = cores[cores > 0]
        expected[(cores*s*s)//8] = 1
    return expected


def check_cores(prime, counts, residue):
    assert np.array_equal(counts & 1, core_marks(prime, residue))


def children(state):
    a, b, c, d = state
    plus, minus = a+2*d, a-2*d
    return (np.concatenate((plus, minus)), np.tile(c, 2),
            np.concatenate((minus, plus)), np.tile(b, 2))


def check_tree(left, right, depth):
    state = (np.ones(1, dtype=np.int64),)*4
    for j in range(depth+1):
        a, b, c, d = state
        n = a*a+2*b*b
        assert np.all(n+c*c+4*d*d == 8 << j)
        size = 1 << j
        paths = np.bincount(n//8, minlength=size)
        pairs = left[:size].astype(np.int64)*right[:size][::-1]
        assert np.array_equal(paths, pairs)
        # Check positivity and uniqueness up to the four independent signs.
        assert len(set(zip(*map(abs, state)))) == size
        if j < depth:
            state = children(state)


def check_groups(marks, j):
    """An odd number in every bin t & j, for all submasks of j."""
    bins = np.bincount(marks & j, minlength=j+1)
    for r, count in enumerate(bins):
        assert count % 2 == int((r & j) == r)
    assert int((bins % 2).sum()) == 1 << j.bit_count()


def audit(left, right, p, q):
    print("Exponent  slots  marks  both-prime  both-composite-marks  "
          "at-least-one-prime(slots,paths)  odd-groups")
    for j in range(MAX_DEPTH+1):
        size = 1 << j
        weights = left[:size].astype(np.uint32)*right[:size][::-1]
        assert int(weights.sum()) == size
        marks = np.flatnonzero(weights & 1)
        check_groups(marks, j)
        first, second = p[:size], q[:size][::-1]
        both = first & second
        either = first | second
        assert np.all(weights[both == 1] == 1)
        false_pairs = int((either[marks] == 0).sum())
        if j == 3:
            assert list(marks[(marks & j) == 2]) == [2]
            assert both[2] == both[6] == 0
        if j == 7:
            assert 12 in marks and either[12] == 0  # 99 + 925
        if j in (3, 7, 15, 19, 22, MAX_DEPTH):
            print(j+3, size, len(marks), int(both.sum()), false_pairs,
                  int(either.sum()), int(weights[either == 1].sum()), 1 << j.bit_count())
        if j == MAX_DEPTH:
            half = size//2
            larger = np.concatenate((second[:half], first[half:]))
            print("Larger entry prime among slots, paths and marks",
                  int(larger.sum()), int(weights[larger == 1].sum()), int(larger[marks].sum()))


def scale():
    for exponent in [317*(1 << 20)+2, 5*(1 << 26)+2, (1 << 29)+2]:
        j = exponent-3
        log2 = arb(2).log()/arb(10).log()
        digits = int(float(exponent*log2))+1
        assert (exponent-1)*log2 > digits-1 and exponent*log2 < digits
        assert digits > 100_000_000
        print("Exponent, larger entry digits, bins, log2 slots per bin",
              exponent, digits, 1 << j.bit_count(), j-j.bit_count())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    p, q = viewer_lines(MAX_DEPTH)
    check_viewer(p, q)
    left = representations(MAX_DEPTH, 2)
    right = representations(MAX_DEPTH, 4)
    check_cores(p, left, 3)
    check_cores(q, right, 5)
    check_tree(left, right, 16)
    audit(left, right, p, q)
    scale()
    print("Python CPU seconds", round(process_time()-start, 3))
