"""Infer prime parities beyond Prime Grid using the three repeating bands."""
from collections import defaultdict
from hashlib import sha256
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_record_pixels import GRID, LAST, WIDTH
from grid_strip_holdout import small_primes

ROWS = (0, 2, 5)
# Source and target exponents, each step in depth by four adds eight to e.
PAIRS = ((21, 29), (23, 31), (25, 33), (19, 35), (21, 37))


def cell(e, t):
    if t % 3 == 0:
        return None
    m = (e-3)//2
    row = t*pow(4, m, 7) % 7
    if row in ROWS:
        return 8*ROWS.index(row) + t//4 % 8
    return None


def labels(e, low, high):
    """All signed t = 1 mod 4 with low <= 2^e - t^2 <= high in our rows."""
    scale = 1 << e
    limit = isqrt(scale-low)
    start = isqrt(max(0, scale-high-1)) + 1
    for a in range(start | 1, limit+1, 2):
        t = a if a % 4 == 1 else -a
        pos = cell(e, t)
        if pos is not None:
            yield pos, scale-t*t


def pixels(values):
    """Resolve only visible pixels. Recheck the reflected coordinates."""
    ordered = sorted(set(values))
    assert ordered and ordered[0] >= 2 and ordered[-1] <= LAST
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    start = "function rawNumber(" if "function rawNumber(" in source else "function numberAt("
    mapping = source[source.index(start):source.index("function changeInNumber(")]
    factor = source[source.index("function smallFactor("):source.index("function describe(")]
    output = viewer_sieve(LAST, f"""
        const W={WIDTH}, C=(W-1)/2, X=C, both=true, downward=false;
        {mapping}
        {factor}
        const flags = {ordered}.map(n => {{
            const y=Math.floor((last-n)/W), x=(last-n)%W;
            if(numberAt(x,y)!==n || numberAt(2*C-x,2*C-y)!==n) throw Error("mapping");
            return smallFactor(n)===0 ? 1 : 0;
        }});
        process.stdout.write(Buffer.from(flags));
    """)
    return dict(zip(ordered, output, strict=True))


def square_corrections(e):
    """List only t hit by an actual square divisor. Never inspect primality of N."""
    scale = 1 << e
    limit = isqrt(scale)
    parts = defaultdict(lambda: 1)
    for q in small_primes(isqrt(scale//31)):
        if q < 17 or q % 8 not in (1, 7):
            continue
        modulus = q*q
        root = int(fmpz(scale % q).sqrtmod(q))
        root = (root - (root*root-scale)*pow(2*root, -1, modulus)) % modulus
        assert (root*root-scale) % modulus == 0
        for signed in (root, -root):
            first = signed % modulus
            for a in range(first, limit+1, modulus):
                if not a % 2:
                    continue
                t = a if a % 4 == 1 else -a
                if cell(e, t) is None:
                    continue
                rest = scale-t*t
                while rest % modulus == 0:
                    parts[t] *= q
                    rest //= modulus
    for t, s in parts.items():
        n = scale-t*t
        p = n//(s*s)
        assert p*s*s == n and 31 <= p <= LAST
        # If p is prime, count this term only when v_p(s) is even.
        parity = 0
        while s % p == 0:
            parity ^= 1
            s //= p
        if not parity:
            yield cell(e, t), p


def parity(items, flags):
    bits = np.zeros(24, np.uint8)
    for pos, n in items:
        bits[pos] ^= flags[n]
    return bits


def predict():
    exponents = sorted({e for pair in PAIRS for e in pair})
    seen = {e: list(labels(e, 1, LAST)) for e in exponents}
    squares = {e: list(square_corrections(e)) for e in exponents}
    requests = [n for group in (seen, squares) for values in group.values() for _, n in values]
    flags = pixels(requests)
    print("Distinct viewer lookups", len(flags), "largest", max(flags))
    estimates = {}
    for source, target in PAIRS:
        m = (source-3)//2
        assert m >= 8 and (target-source) % 8 == 0 and target > source
        change = np.zeros(24, np.uint8)
        if m == 8:
            change[8:] = 1
        start = parity(seen[source], flags)
        inside = parity(seen[target], flags)
        fix = parity(squares[source], flags) ^ parity(squares[target], flags)
        outside = start ^ change ^ inside ^ fix
        estimates[target] = outside
        pattern = "".join(map(str, outside))
        print("e, square probes, composite hits, corrected cells, odd cells, prediction",
              target, len(squares[target]), sum(flags[p] for _, p in squares[target]),
              int(fix.sum()), int(outside.sum()), pattern)
    digest = sha256(np.stack(list(estimates.values()))).hexdigest()
    assert digest == "a8db7076fda85cf4e7a1628e01d764cf25c157d283d2de39ab89abc706738c94"
    print("Predictions SHA-256", digest)
    return estimates


def recover_edge(predicted):
    """One member in each double cell has an elementary divisibility witness."""
    buckets = [[] for _ in range(24)]
    for pos, n in labels(29, LAST+1, 1 << 29):
        buckets[pos].append(n)
    answers = {}
    witnesses = []
    for i, values in enumerate(buckets):
        if not values:
            assert not predicted[i]
            continue
        if len(values) == 2:
            p, composite = next((p, n) for p in small_primes(113) for n in values if n % p == 0)
            witnesses.append((composite, p))
            answers[composite] = False
            values.remove(composite)
        n, = values
        answers[n] = bool(predicted[i])
    assert len(answers) == 26 and len(witnesses) == 5
    print("Double-cell witnesses", witnesses)
    print("Recovered edge primes", sorted(n for n, flag in answers.items() if flag))
    return answers


def verify(estimates):
    """Independent primality pass, called only after producing all parity vectors."""
    inferred = recover_edge(estimates[29])
    total = 0
    tested = 0
    for e, predicted in estimates.items():
        buckets = [[] for _ in range(24)]
        # Independently enumerate signed representatives by their two residues.
        bound = isqrt((1 << e)-LAST-1)
        for i in range(24):
            residue = ROWS[i//8]*pow(2, (e-3)//2, 7) % 7
            column = 1+4*(i % 8)
            first = -bound+(column+bound) % 32
            for t in range(first, bound+1, 32):
                if t % 3 and t % 7 == residue:
                    buckets[i].append((1 << e)-t*t)
        counts = [sum(int(fmpz(n).is_prime()) for n in values) for values in buckets]
        assert np.array_equal(predicted, np.array(counts) % 2)
        if e == 29:
            assert inferred == {n: bool(fmpz(n).is_prime()) for values in buckets for n in values}
        size = sum(map(len, buckets))
        print("Verified exponent, tested, primes, nonempty cells", e, size, sum(counts),
              sum(bool(b) for b in buckets))
        total += size
        tested += sum(bool(b) for b in buckets)
    assert (total, tested) == (97709, 117)
    print("Total verified numbers and nonempty cells", total, tested)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    predictions = predict()
    print("Prediction CPU seconds excluding Node", round(process_time()-start, 3))
    verify(predictions)
    print("Total CPU seconds excluding Node", round(process_time()-start, 3))
