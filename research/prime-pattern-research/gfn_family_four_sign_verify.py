"""Compare the original two order ladders to one shared prefix and a short restart."""

from math import gcd, prod
from time import perf_counter, process_time

import gmpy2 as gmp

from gfn_family_four_dual_norm import CURVES, candidate, ladder
from gfn_family_four_sign_octants import SCREEN, extract, geometries, verify


def shared(p, curve, start, s, f):
    a, b = curve
    if gcd(2*b*(a*a-4*b)*int(start), int(p)) != 1:
        return False
    r, z = ladder(f//s, start, curve, p)
    # At a valid point T has odd prime order in every reduction.
    if gcd(int(r*z), int(p)) != 1:
        return False
    terminal = r*gmp.invert(z, p) % p
    u, v = ladder(s, terminal, curve, p)
    return v == 0 and gcd(int(u), int(p)) == 1


def samples(data, first, m):
    screen = prod(SCREEN)
    points = []
    for block, s, a, b, _ in data:
        if not first <= block < first+24:
            continue
        f = s**m
        for sign in (-1, 1):
            n, reals, _ = candidate(s, a, b, m, sign)
            if gcd(n, screen) != 1:
                continue
            p = gmp.mpz(n)
            if gmp.powmod(3, (p-1)//2, p) != p-1:
                continue
            assert f**8 > 256*n
            for curve, real in zip(CURVES, reals, strict=True):
                x = extract(p, curve, real, s, m)
                assert x is not None
                points.append((p, curve, x, s, f))
            if len(points) == 256:
                return points
    raise AssertionError("insufficient certificates")


def controls(points):
    old_bits = new_bits = 0
    for p, curve, x, s, f in points:
        old_bits += f.bit_length()+(f//s).bit_length()-2
        new_bits += s.bit_length()+(f//s).bit_length()-2
        u, v = ladder(s, x, curve, p)
        assert gmp.gcd(u*v, p) == 1
        for check in (verify, shared):
            assert check(p, curve, x, s, f)
            assert not check(p, curve, gmp.mpz(0), s, f)
            assert not check(p, curve, u*gmp.invert(v, p) % p, s, f)
    print("Valid, faults per verifier, ladder bits old, shared",
          len(points), 2*len(points), old_bits, new_bits)


def timed(check, points):
    cpu = process_time()
    wall = perf_counter()
    accepted = sum(check(*row) for row in points)
    elapsed = process_time()-cpu, perf_counter()-wall
    assert accepted == len(points)
    return elapsed


def measure(points):
    runs = {verify: [], shared: []}
    for trial in range(7):
        order = (shared, verify) if trial % 2 else (verify, shared)
        for check in order:
            elapsed = timed(check, points)
            if trial:
                runs[check].append(elapsed)
    for col, clock in enumerate(("CPU", "wall")):
        old, new = ([run[col] for run in runs[check]] for check in (verify, shared))
        ratios = [a/b for a, b in zip(old, new, strict=True)]
        print(clock, "paired ratios", *(round(ratio, 4) for ratio in ratios))
        print(clock, "pooled old, shared, ratio, saving %, slowest ratio",
              *(round(v, 6) for v in (sum(old), sum(new), sum(old)/sum(new),
                                      100*(1-sum(new)/sum(old)), min(ratios))))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable certificate checks")
    data = geometries()
    for first, m in ((0, 4), (24, 8)):
        print("Panel m", m)
        points = samples(data, first, m)
        controls(points)
        measure(points)
