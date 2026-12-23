"""Exact public 32-bit census for the partial-alignment square family."""

from collections import Counter, defaultdict
from hashlib import sha256
from math import isqrt, prod

from flint import arb, ctx, fmpz
from gmpy2 import jacobi

from gfn_family_square_supply import HIGH, LOW, N, RATIO, T, geometry, rotation
from structure import progression_primes

STEP = 4*N
LIMIT = 1 << 32
LIVE = "372190d01443e4f484b12233bcd80289a75b0395d59fc2c52fa0eae2b0c33566"


def parts(n):
    s = (n & -n).bit_length()-1
    a = isqrt(n >> s)
    assert (a*a) << s == n and a % 2
    return s, a


def first(mask):
    return (mask & -mask).bit_length()-1


def sign_key(pair, r, quartic):
    s, a = pair
    chi = int(jacobi(a, r))
    return -chi if s % 2 and quartic == -1 else chi


def stats(rows, columns, live):
    odd = sum(1 << j for j, y in enumerate(columns) if parts(y)[0] % 2)
    all_bits = (1 << len(columns))-1
    mixed = [all_bits ^ odd if parts(row.m)[0] % 2 else odd for row in rows]
    for name, masks in (("raw", [r.raw for r in rows]), ("unique", [r.unique for r in rows]),
                        ("live", live)):
        total = sum(m.bit_count() for m in masks)
        twos = sum((m & s).bit_count() for m, s in zip(masks, mixed, strict=True))
        print(name, "total, square, twice", total, total-twos, twos)
    values = []
    ratios = []
    groups = Counter()
    for row, mask in zip(rows, live, strict=True):
        if not mask:
            continue
        lo = row.key*columns[first(mask)]
        hi = row.key*columns[mask.bit_length()-1]
        assert LOW <= lo <= hi <= HIGH
        values.extend((lo, hi))
        q = T*row.p*row.q*prod(rotation(row.p, row.q))
        assert q >= RATIO*hi*hi
        ratios.append(q/(hi*hi))
        groups[row.p, row.q] += mask.bit_count()
    with ctx.workprec(192):
        digits = []
        for base in (min(values), max(values)):
            # (C+1)^N is a strict upper bound on C^N+1.
            lower = arb(base).log()/arb(10).log()*N
            upper = arb(base+1).log()/arb(10).log()*N
            count = int(lower.floor().unique_fmpz())+1
            assert count-1 <= lower and upper < count and count >= 100_000_000
            digits.append(count)
    print("Live endpoints, digit bounds, minimum product ratio", min(values), max(values),
          digits, min(ratios))
    print("Groups, max count, square sum", len(groups), max(groups.values()),
          sum(m*m for m in groups.values()))


def screen(rows, columns, *, report=False):
    assert (len(rows), len(columns), STEP) == (2675, 3000, 1 << 23)
    allowed = progression_primes(STEP, LIMIT-1)
    possible = [q for q in range(1+2*N, LIMIT, 2*N) if fmpz(q).is_prime()]
    omitted = set(possible)-set(allowed)
    assert allowed == [q for q in possible if (q-1) % STEP == 0]
    assert all(pow(2, (r-1)//2, r) == 1 for r in possible)
    assert all((r-1) % STEP == 2*N for r in omitted)
    live = [r.unique for r in rows]
    xp = [parts(row.key) for row in rows]
    yp = [parts(y) for y in columns]
    stats32 = Counter()
    for r in allowed:
        t = (r-1)//STEP
        required = -1 if t % 2 else 1
        quartic = pow(2, N*t, r)
        assert quartic in (1, r-1)
        if quartic == r-1:
            quartic = -1
        hits = defaultdict(int)
        signs = defaultdict(int)
        odd_powers = 0
        for j, y in enumerate(columns):
            residue = pow(y, N, r)
            sy, _ = yp[j]
            if residue:
                hits[residue] |= 1 << j
                signs[sign_key(yp[j], r, quartic)] |= 1 << j
                if sy % 2:
                    odd_powers |= 1 << j
            else:
                stats32["zero_y"] += 1
        for i, row in enumerate(rows):
            if not row.key % r:
                stats32["zero_x"] += 1
                continue
            value = -pow(row.key, -N, r) % r
            if value not in hits:
                continue
            cut = hits[value]
            assert not cut & ~signs[required*sign_key(xp[i], r, quartic)]
            strike = cut & row.unique
            stats32["duplicate_presentations_hit"] += (cut & (row.raw ^ row.unique)).bit_count()
            stats32["strikes"] += strike.bit_count()
            if quartic == -1:
                twice = strike & (~odd_powers if xp[i][0] % 2 else odd_powers)
                stats32["misses_without_quartic"] += twice.bit_count()
            live[i] &= ~cut

    for i, row in enumerate(rows):
        start = (137*i) % len(columns)
        if row.unique >> start == 0:
            start = 0
        j = start + first(row.unique >> start)
        c = row.key*columns[j]
        assert row.unique >> j & 1 and not c % 2 and c % 3
        direct = {r for r in possible if pow(c, N, r) == r-1}
        assert direct.isdisjoint(omitted)
        assert bool(live[i] >> j & 1) == (not direct)
        stats32["controls_cut"] += bool(direct)
    digest = sha256(b"".join(m.to_bytes(375, "little") for m in live)).hexdigest()
    assert digest == LIVE and sum(map(int.bit_count, live)) == 5_164_853
    assert stats32["misses_without_quartic"] > 0
    if report:
        print("Progression primes, allowed, omitted", len(possible), len(allowed), len(omitted))
        print("Checks", dict(stats32))
        print("Live SHA256", digest)
        stats(rows, columns, live)
    return live


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    screen(*geometry(), report=True)
