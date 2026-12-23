"""Check conic direction search and interpolation bounds on small inputs."""

from fractions import Fraction
from itertools import combinations
import json
from math import gcd, isqrt
from pathlib import Path
import sys
from time import perf_counter, process_time


HERE = Path(__file__).resolve().parent


def reduced_forms(D):
    forms = []
    for a in range(1, isqrt(4*D//3)+1):
        for b in range(-a, a+1):
            c, remainder = divmod(b*b+4*D, 4*a)
            if remainder or a > c or gcd(a, b, c) > 1:
                continue
            if b < 0 and (a == c or abs(b) == a):
                continue
            forms.append([a, b, c])
    assert forms == [[1, 0, D]]
    return forms


def direct(n, D):
    for y in range(1, isqrt(n//D)+1):
        x = isqrt(n-D*y*y)
        if x*x+D*y*y == n:
            return x, y
    return None


def direction_search(n, c, D, B):
    N = c*n
    limit = (D+1)*B*B
    assert c*limit < n
    checks = 0
    for L in range(1, limit+1):
        X = isqrt(L*N)
        while X >= 0 and B*B*(L*N-X*X) <= D*N:
            checks += 1
            square, rem = divmod(L*N-X*X, D)
            Y = isqrt(square)
            if rem == 0 and Y*Y == square:
                assert 0 < Y < n and gcd(Y, n) == 1
                root = X*pow(Y, -1, n) % n
                assert (root*root+D) % n == 0
                return root, L, checks
            X -= 1
    raise AssertionError("missed a represented input")


def directions(D):
    split = inert = checks = largest_L = 0
    for n in range(4111, 65536, 24):
        assert n % 24 == 7
        if any(n % q == 0 for q in range(2, isqrt(n)+1)):
            continue
        coords = direct(n, D)
        assert bool(coords) == (pow(-D, (n-1)//2, n) == 1)
        if coords is None:
            inert += 1
            continue
        split += 1
        for scale in (1, 2):
            c = scale**2
            N = c*n
            B = 1
            while B**6 < N:
                B += 1
            x, y = (scale*z for z in coords)
            # Independently exhibit a short direction from the direct solution.
            error, a, b = min((abs(b*x-a*y), a, b) for a in range(B+1)
                              for b in range(B+1) if a or b)
            L = a*a+D*b*b
            X, Y = a*x+D*b*y, b*x-a*y
            assert error == abs(Y) and B*B*Y*Y <= N
            assert X*X+D*Y*Y == L*N
            assert (a*X+D*b*Y, b*X-a*Y) == (L*x, L*y)
            root, index, count = direction_search(n, c, D, B)
            assert (root*y-x) % n == 0 or (root*y+x) % n == 0
            checks += count
            largest_L = max(largest_L, index)
    return dict(D=D, forms=reduced_forms(D), split=split, inert=inert,
                recovered=2*split, square_checks=checks, largest_first_L=largest_L)


def lift(x, n, D, bits):
    y = 1
    assert (x*x+D*y*y-n) % 8 == 0
    for exponent in range(3, bits):
        if (x*x+D*y*y-n) % (2**(exponent+1)):
            y += 2**(exponent-1)
    assert (x*x+D*y*y-n) % (2**bits) == 0
    return y


def parameter_checks(D):
    bits = 28
    modulus = 2**(bits-1)
    count = pairs = 0
    for n in (127, 319, 1535):
        for sign in (-1, 1):
            xs = range(2 if D == 3 else 4, 256, 4)
            u = xs[0]
            v = sign*lift(u, n, D, bits)
            points = []
            for x in xs:
                y = sign*lift(x, n, D, bits)
                denom = n+u*x+D*v*y
                assert denom % 4 == 2
                t = ((u*y-v*x)//2)*pow(denom//2, -1, modulus) % modulus
                assert t % 2 == 0
                assert ((1+D*t*t)*x-(1-D*t*t)*u+2*D*t*v) % modulus == 0
                assert ((1+D*t*t)*y-2*t*u-(1-D*t*t)*v) % modulus == 0
                points.append((x, t))
                count += 1
            for (x, t), (z, w) in combinations(points, 2):
                assert ((x-z) & (z-x)) == 2*((t-w) & (w-t))
                pairs += 1
    return dict(D=D, precision_bits=bits, points=count, differences=pairs)


def interpolation_nodes(points, degree, exponent):
    size = 2*degree+1
    # An optimizing interval always has two endpoints from the set.
    powers = [k**exponent for k in range(len(points)+1)]
    _, start, end = max((Fraction(powers[j-i+1], points[j]-points[i]+1), i, j)
                        for i in range(len(points)) for j in range(i, len(points)))
    chosen = points[start:end+1]
    T = len(chosen)
    W = chosen[-1]-chosen[0]+1
    assert T >= 2*size
    gap = (T-1)//(size-1)
    nodes = chosen[::gap][:size]
    assert len(nodes) == size
    assert all(2*size**exponent*(b-a) >= W for a, b in zip(nodes, nodes[1:]))
    modulus = 1
    while modulus*T < 2*size*W:
        modulus *= 2
    assert modulus*T < 4*size*W
    assert len({x % modulus for x in chosen}) >= size
    return dict(degree=degree, exponent=exponent, total=len(points),
                selected=T, width=W, modulus=modulus)


def bounds():
    data = json.loads((HERE/"sieve.json").read_bytes())
    sieve = json.loads((HERE/"paired_band.json").read_bytes())["result"]
    J = 2**27
    assert data["count"] == J <= sieve["upper"]
    assert data["k0"] == 2**30+1 and data["stride"] == 6
    assert data["k0"]+6*J < 2**31 and data["m"] % 2 == 0
    lower = data["m"]+30
    assert lower == 332_192_838
    assert 3*110_730_946 <= lower
    assert 6*J < 2**30 and 2*J+1 < 2**29
    assert 7**3 < 8**4
    exponent = 2400
    assert lower+1 < 2*exponent*69_207
    cost = 1+9+3*30+29*(exponent+1)+69_207
    assert cost == 138_936
    assert lower > 4*(cost+4+82_909_269)
    return dict(modulus_bits=lower+1, degree_limit=J, interval_exponent=exponent,
                direction_budget_exceeds_power_of_two=110_730_946,
                polynomial_count_exceeds_power_of_two=82_909_269)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first run only")
    start, cpu = perf_counter(), process_time()
    points = sorted(2+4*(i*2**12+j) for i in (0, 2, 31) for j in range(50))
    result = dict(directions=[directions(D) for D in (3, 7)],
                  parameters=[parameter_checks(D) for D in (3, 7)],
                  intervals=[interpolation_nodes(points, 5, k) for k in (3, 2400)],
                  bounds=bounds())
    path = HERE/"root_conic.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print(result["directions"])
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")


if __name__ == "__main__":
    main()
