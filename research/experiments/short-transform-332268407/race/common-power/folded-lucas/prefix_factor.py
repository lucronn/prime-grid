"""Decode exact signed CRT-pair readings with two denominator progressions."""

from hashlib import sha256
from heapq import merge
from itertools import islice
import json
from math import gcd
from pathlib import Path
from runpy import run_path
import sys

from flint import fmpz

from orbit_product import archive

HERE = Path(__file__).resolve().parent
floor_sum = run_path(str(HERE.parent/"folded-lattice/check.py"))["floor_sum"]
CAP = 64
BOUND_BITS = 114


def progressions(p, b):
    """All 1 < d <= 2^b that are 1 mod 2p and ±1 mod 8."""
    step = 8*p
    for k in ((-p) % 4, 4):
        first = 1 + 2*p*k
        count = ((1 << b) - first)//step + 1
        if count > 0:
            yield first, step, count


def requirements(p, b):
    """Smallest prefix length passing the 1% Markov bound and interval-width check."""
    total = sum(n*first + step*n*(n-1)//2 for first, step, n in progressions(p, b))
    if not total:
        raise ValueError("empty denominator search")
    numerator = 4*257*total
    ell = b+2
    while 100*numerator > (256*CAP << ell):
        ell += 1
    if p <= 2*b+ell+8:
        raise ValueError("need p > 2b+ell+8 for the short sign simulation")
    return ell, numerator/(256*CAP << ell)


def prefix(signs):
    """The first bit of the folded fraction is zero. Each reply gives a transition."""
    word = 0
    for sign in signs:
        if sign not in ("+", "-"):
            raise ValueError("expected signs + or -")
        following = (word & 1) ^ (sign == "-")
        word = (word << 1) | following
    return word


def denominator_list(p, b, word, ell):
    """List the first CAP matches and count all matches in the two progressions."""
    if ell < b+2 or not 0 <= word < 1 << (ell-1):
        raise ValueError("invalid folded prefix or interval too wide")
    scale = 1 << (ell+1)
    low, high = 2*word-1, 2*word+3
    calls = 0

    def count_range(first, step, size):
        nonlocal calls
        calls += 2
        upper = floor_sum(size, scale, high*step, high*first)
        lower = floor_sum(size, scale, low*step, low*first-1)
        return upper-lower

    def locate(first, step, size, hits):
        if not hits:
            return
        if size == 1:
            assert hits == 1
            yield first
            return
        left = size//2
        left_hits = count_range(first, step, left)
        yield from locate(first, step, left, left_hits)
        yield from locate(first+left*step, step, size-left, hits-left_hits)

    streams = []
    total = 0
    for first, step, size in progressions(p, b):
        hits = count_range(first, step, size)
        total += hits
        streams.append(locate(first, step, size, hits))
    candidates = list(islice(merge(*streams), CAP))
    return total, candidates, calls


def checked_gcd(p, value):
    """Compute gcd(2^p-1, value) without expanding 2^p-1."""
    return gcd(pow(2, p, value)-1, value)


def decode(p, b, s, signs):
    """Use only public parameters and replies. Return a verified divisor or None."""
    ell = len(signs)+1
    if not 1 <= s <= 1 << (b+8) or p <= 2*b+ell+8:
        raise ValueError("parameters outside the short-query range")
    direct = checked_gcd(p, s)
    if direct > 1:
        return dict(factor=direct, matches=0, tested=0, floor_sums=0)
    matches, candidates, calls = denominator_list(p, b, prefix(signs), ell)
    for index, d in enumerate(candidates, 1):
        divisor = checked_gcd(p, d)
        if divisor > 1:
            return dict(factor=divisor, matches=matches, tested=index, floor_sums=calls)
    return dict(factor=None, matches=matches, tested=len(candidates), floor_sums=calls)


def cosine_sign(residue, modulus):
    return 1 if 4*residue < modulus or 4*residue > 3*modulus else -1


def simulate(p, q, b, s, ell):
    """Use the known split only here, to supply the conditional oracle replies."""
    assert p > 2*b+ell+8 and 1 <= s <= 1 << (b+8) and q <= 1 << b
    other, remainder = divmod(pow(2, p, q*q)-1, q)
    assert remainder == 0 and gcd(q, other) == 1
    numerator = -2*pow(other, -1, q) % q
    phase = s*numerator % q
    return "".join("+" if cosine_sign((phase << j) % q, q) > 0 else "-"
                   for j in range(ell-1))


def small_controls():
    # Compare denominator counts and ordering with a literal scan including empty lists.
    scans = 0
    for p in (7, 11, 13, 19):
        for b in (8, 10, 12):
            ell = b+2
            for word in (0, 1, 2, 7, 11, 31, 67, (1 << (ell-1))-1):
                expected = []
                for d in range(2, (1 << b)+1):
                    if d % (2*p) != 1 or d % 8 not in (1, 7):
                        continue
                    rem = ((2*word+1)*d) % (1 << (ell+1))
                    if min(rem, (1 << (ell+1))-rem) <= 2*d:
                        expected.append(d)
                count, listed, _ = denominator_list(p, b, word, ell)
                assert count == len(expected) and listed == expected[:CAP]
                scans += 1
    replies = 0
    trials = 0
    for p, q in ((83, 167), (179, 359), (239, 479), (487, 4871)):
        b = q.bit_length()
        ell, _ = requirements(p, b)
        m = (1 << p)-1
        other = m//q
        h = 1 + other*(-2*pow(other, -1, q) % q)
        assert h*h % m == 1 and h % q == q-1 and h % other == 1
        for s in (1, 2, 7, q-1, q, q+1, 1 << (b+8)):
            signs = simulate(p, q, b, s, ell)
            for j, sign in enumerate(signs):
                t = s << j
                product = cosine_sign(t % m, m)*cosine_sign(h*t % m, m)
                assert sign == ("+" if product > 0 else "-")
            value = h*s % m
            assert prefix(signs) == (min(value, m-value) << ell)//m
            result = decode(p, b, s, signs)
            assert result["factor"] == q
            replies += len(signs)
            trials += 1
    # More than CAP multiples of 359 survive, but 359 is their smallest denominator.
    ell, _ = requirements(179, 26)
    signs = simulate(179, 359, 26, 1, ell)
    capped = decode(179, 26, 1, signs)
    assert capped["matches"] > CAP and capped["factor"] == 359
    # An all-positive transcript for the prime 2^127-1 cannot produce a factor.
    assert decode(127, 26, 1, "+"*(ell-1))["factor"] is None
    return dict(scans=scans, trials=trials, direct_signs=replies, capped=capped)


def archive_controls():
    pairs = archive()
    source = json.loads((HERE/"orbit_product.json").read_bytes())["archive"]
    digest = sha256(json.dumps(pairs).encode()).hexdigest()
    assert digest == source["sha256"]
    large = [(p, q) for p, q in pairs if q > 1 << 84]
    assert len(large) == 53 and max(q.bit_length() for p, q in large) == BOUND_BITS
    ell = max(requirements(p, BOUND_BITS)[0] for p, q in large)
    rows = []
    for p, q in large:
        assert fmpz(p).is_prime() and fmpz(q).is_prime() and pow(2, p, q) == 1
        # The reproducible trial multiplier is determined solely by the exponent.
        seed = sha256(f"prefix-factor-v1:{p}".encode()).digest()
        s = 1 + int.from_bytes(seed, "big") % (1 << (BOUND_BITS+8))
        signs = simulate(p, q, BOUND_BITS, s, ell)
        result = decode(p, BOUND_BITS, s, signs)
        assert result["factor"] == q and result["tested"] > 0
        rows.append(dict(p=p, s=s, signs=signs, **result))
    max_failure = max(requirements(p, BOUND_BITS)[1] for p, q in large)
    return dict(source_sha256=digest, bound_bits=BOUND_BITS, ell=ell, cap=CAP,
                max_failure=round(max_failure, 10), pairs=len(rows),
                exponents=len({p for p, q in large}), replies=len(rows)*(ell-1),
                max_matches=max(row["matches"] for row in rows),
                total_matches=sum(row["matches"] for row in rows),
                denominator_gcds=sum(row["tested"] for row in rows),
                floor_sums=sum(row["floor_sums"] for row in rows), rows=rows)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for initial calculation")
    result = dict(small=small_controls(), archive=archive_controls())
    file = HERE/"prefix_factor.json"
    if sys.argv[1:]:
        with file.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert json.loads(file.read_bytes()) == result
    print(result["small"], {k: v for k, v in result["archive"].items() if k != "rows"})


if __name__ == "__main__":
    main()
