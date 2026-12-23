"""A reciprocal comparison using the centered roots of neighboring residues."""

from collections import defaultdict
from fractions import Fraction
from math import gcd
import json
import sys
from time import perf_counter

from flint import acb, arb, ctx, fmpz

from hensel_phase import lift
from phase_screen import campaign
from shift_budget import HERE, M, PPB, SCALE, Rule, walk


def distance(x, n):
    return min(x, n-x)


def sine(x, n):
    return (x > 0) - 2*(2*x > n)


def lifted_distance(z, n):
    """Choose the first translate equal to 1 mod 8 and lift its binary root."""
    bits = n.bit_length()
    adjusted = z + ((z-1) % 8)*n
    assert adjusted % 8 == 1
    w, _ = lift((adjusted-1)//8, bits-2)
    r = 1+4*w
    assert (r*r-adjusted) % (1 << bits) == 0
    return distance(r, 1 << bits)


def predictions(z, n):
    """These methods see only z and the modulus."""
    prev = (z-1) % n
    a = pow(z, (n+1)//8, n)
    b = pow(prev, (n+1)//8, n)
    x, y = distance(a*a % n, n), distance(b*b % n, n)
    return dict(
        full=x > y,
        one_root=4*x > n,
        one_early=distance(a, n) > distance(b, n),
        folded=distance(z, n) > distance(prev, n),
        jacobi=fmpz(2*z-1).jacobi(fmpz(n)) > 0,
        lifted=lifted_distance(z, n) > lifted_distance(prev, n),
    )


def control(n):
    """Count every unit, then separately recover every pair from root lists."""
    assert n % 8 == 7
    prime = bool(fmpz(n).is_prime())
    votes = defaultdict(lambda: [0, 0])
    roots = defaultdict(list)
    for t in range(n):
        roots[t*t % n].append(t)
        if gcd(t, n) != 1:
            continue
        u = pow(4*t, -1, n)
        z = (t+u)**2 % n
        assert (t-u)**2 % n == (z-1) % n
        code = sine(t, n)*sine(u, n)
        assert (code > 0) == (distance((t+u) % n, n) > distance((t-u) % n, n))
        votes[z][int(code > 0)] += 1
    other = {}
    for z, xs in roots.items():
        ys = roots.get((z-1) % n)
        if not ys:
            continue
        pairs = [distance(x, n) > distance(y, n) for x in xs for y in ys]
        other[z] = [pairs.count(False), pairs.count(True)]
    assert other == votes
    total = best = 0
    success = defaultdict(int)
    for z, count in votes.items():
        guesses = predictions(z, n)
        for name, bit in guesses.items():
            success[name] += count[bit]
        total += sum(count)
        best += max(count)
    if prime:
        assert best == success["full"] == n-1
    else:
        assert best < total
    return dict(n=n, prime=prime, labels=len(votes), units=total,
                best=best, successes=dict(success))


def check_fourier(n, split):
    """Direct DFT of the four signs versus the full Kloosterman expansion."""
    assert n == split*(n//split) and gcd(split, n//split) == 1
    b = n//split
    h = (2*b*pow(b, -1, split)-1) % n
    c = pow(4, -1, n)
    assert h*h % n == 1 and h not in (1, n-1)
    values = [sine(t, n) for t in range(n)]
    coeff = [f/n for f in acb.dft(values)]
    products = [0]*n
    for k in range(n):
        for l in range(n):
            products[(k+h*l) % n] += coeff[k]*coeff[l]

    units = [(t, pow(4*t, -1, n)) for t in range(1, n) if gcd(t, n) == 1]
    signs = [values[t]*values[pow(4*t, -1, n)] if gcd(t, n) == 1 else 0
             for t in range(n)]
    corr = sum(signs[t]*signs[h*t % n] for t, _ in units)
    cycles = [acb(0, 2*arb.pi()*j/n).exp() for j in range(n)]
    spectrum = acb(0)
    for j, x in enumerate(products):
        for k, y in enumerate(products):
            kl = sum(cycles[(j*t+k*u) % n] for t, u in units)
            spectrum += x*y*kl
    assert abs(spectrum-corr) < arb(2)**-130
    for t, u in units:
        assert (h*t+h*u)**2 % n == (t+u)**2 % n
        assert u*t % n == c
    return dict(n=n, units=len(units), correlation_sum=corr)


def triangle_controls():
    """The diagonal Fourier contribution is the circle convolution of s with s."""
    checked = 0
    for n in (31, 127, 191, 255):
        values = [sine(t, n) for t in range(n)]
        freq = acb.dft(values)
        back = acb.dft([v*v for v in freq])
        for j in range(n):
            direct = sum(values[t]*values[(j-t) % n] for t in range(n))
            expected = 4*distance(j, n)-n+int(j == 0)
            assert direct == expected and abs(back[-j]/n-direct) < arb(2)**-130
            checked += 1
    return checked


def limits():
    q = 1 << 30
    cutoff = 1 << 128
    assert M == 332192808 and (M+31) < 2**29
    assert 1-Fraction(M+31, 30*q) > Fraction(49, 50)
    # For b>=2^166096419 the off-diagonal loss is below 2^-77000000.
    assert 1+4*(30+1)+1+65-166096419*Fraction(7, 15) < -77_000_000
    # Each smoothed sign has L² error below 3/sqrt(cutoff) on the full grid.
    smoothing = Fraction(16, 1 << 64)
    rare = Fraction(4, q*q)
    local = Fraction(2, 1 << 15)*Fraction(q, q-1)
    bound = Fraction(3, 4)+(smoothing+rare+local+Fraction(1, 1 << 160))/4
    assert bound < Fraction(750016, 10**6)
    # Very loose upper bound for transformed phase conductor per leaf.
    nodes, degree_bits = 4_000_000, 4_000_000
    lost = 31*nodes+degree_bits+100-(M+30)//2
    assert lost < -38_000_000
    return dict(composite_accuracy_ppm_ceiling=750016,
                fejer_limit_bits=cutoff.bit_length()-1, prime_nodes=nodes,
                rational_degree_bits=degree_bits, prime_error_exponent=lost)


def costs():
    base = json.loads((HERE/"screen_band.json").read_bytes())
    report = {}
    for name, rule, rate, count, cap in (
        ("exact", Rule(1,384,0,384,384), PPB, 4_400_000, 17_900_000),
        ("noisy", Rule(1,7,0,420,1536), 949_999_999, 7_450_000, 35_650_000),
    ):
        assert count <= base["available_positions"]
        false, *moments = walk(rule, 751_000_000, True)
        risk = Fraction(count*false, SCALE)
        assert risk < Fraction(1, 2**120)
        kept = walk(rule, rate, False)[0]*PPB//SCALE
        model = campaign(count, cap, rule.rounds, kept,
                         [Fraction(value, SCALE) for value in moments], risk, base)
        if name == "exact":
            assert kept == PPB and risk >= count*Fraction(751, 1000)**384
        report[name] = dict(rule=rule._asdict(), **model)
    return report


def run():
    small = [check_fourier(n, a) for n, a in ((15,3),(21,3),(35,5),(45,5),(77,7))]
    inputs = [22783, 28927, 94207, 241663, 131*173, 179*293, 233*263, 337*367]
    rows = [control(n) for n in inputs]
    assert [row["prime"] for row in rows] == [True]*4+[False]*4
    return dict(examples=rows, spectrum=small, triangles=triangle_controls(),
                bounds=limits(), campaigns=costs())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for initial calculation only")
    ctx.prec = 192
    start = perf_counter()
    result = run()
    elapsed = perf_counter()-start
    path = HERE/"adjacent_mirror.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(dict(result=result, seconds=elapsed), stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())["result"]
    for row in result["examples"]:
        print(row["n"], row["units"], round(row["best"]/row["units"], 6),
              {k:round(v/row["units"], 6) for k,v in row["successes"].items()})
    print(result["bounds"], result["campaigns"], round(elapsed, 3), "seconds")
