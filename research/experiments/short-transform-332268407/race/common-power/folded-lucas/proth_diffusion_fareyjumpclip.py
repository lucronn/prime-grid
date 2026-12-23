"""Complete the inverse-jump pilot with one shared square root per carry."""

from collections import defaultdict
from math import gcd, isqrt, lcm
from time import process_time

from flint import fmpz, ctx

from proth_diffusion_fareyinversejump import U, FIRST, SIZE, candidates, translation

GUARD = 32
UNIT = 1 << GUARD


def passages():
    for d in range(65536,69632):
        length = 58+d*d
        modulus = length**2
        for k, i in candidates(U, FIRST, SIZE, -d, length):
            s = FIRST+6*i
            omega = 58*s*pow(2,U,modulus) % modulus
            n = (1+29*s**2*pow(2,2*U+1,modulus)) % modulus
            z = translation(n, omega, -d, length, k)
            if z is not None:
                step = modulus//gcd(length,58)
                yield 58-k, s, length, step, (z*length-d+omega)%step


def shared(q, rows, exponent):
    """Reduce the high precision square root once before looping over labels."""
    modulus = lcm(*(step for _, _, step, _ in rows))*UNIT
    x = fmpz(58*q) << (2*(exponent+GUARD))
    root, rem = x.sqrtrem()
    assert 0 <= rem <= 2*root
    return int(root % modulus)


def check_small():
    # At smaller exponents compare against the exact interval endpoints.
    count = 0
    for q in range(44, 75):
        rows = [(FIRST+6*i, 58+(i+1)**2, 58+(i+1)**2, i) for i in range(20)]
        for u in (32, 79, 211):
            radius4 = (1 << (u-21))+1
            shared_root = shared(q, rows, u)
            for s, length, step, residue in rows:
                n = 1+58*(s << u)**2
                left = 1+isqrt(q*n+length**2-1)
                right = isqrt(q*n+radius4*length**2)
                start = isqrt((58*q) << (2*(u+GUARD)))*s//UNIT
                assert start % step == shared_root*s//UNIT % step
                assert start <= left and right <= start+3+length**2//(s << 21)
                count += 1
    print("independent endpoint cases", count)


def target_clip():
    assert U == 166_096_403 and U-20 > 166_096_382
    assert FIRST+6*(SIZE-1) < UNIT
    # omega/sqrt(n)>7.61, (7.61-1)^2>43.6 and X L²/n < 1/10.
    assert (580000-761**2)*(1 << 32) > 580000
    assert 661**2 > 436000
    assert 58+69631**2 < (1 << 33)
    assert 166_096_383+66+4 < 2*U
    by_q = defaultdict(list)
    dropped = 0
    for q, s, length, step, residue in passages():
        if q < 44:
            dropped += 1
        else:
            by_q[q].append((s, length, step, residue))
    print("first clip, carries, remaining", dropped, len(by_q), sum(map(len, by_q.values())),
          flush=True)
    kept = []
    closest = None
    for q, rows in sorted(by_q.items()):
        start = process_time()
        root = shared(q, rows, U)
        gap = None
        for s, length, step, residue in rows:
            delta = (residue-root*s//UNIT) % step
            upper = 3+length**2//(s << 21)
            if delta <= upper:
                kept.append((q, s, length, step, residue, delta))
            distance = min(delta-upper, step-delta)
            gap = distance if gap is None else min(distance, gap)
        closest = gap if closest is None else min(closest, gap)
        print(q, len(rows), gap, round(process_time()-start, 4), flush=True)
    print("minimum margin", closest, "remaining", len(kept), kept[:4])
    assert dropped+sum(map(len, by_q.values())) == 1347


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_small()
    target_clip()
    print("internal CPU seconds", round(process_time()-start, 6))
