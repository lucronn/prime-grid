"""Signed reciprocal panels, proof checks and equal-hazard comparisons."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from io import StringIO
from math import gcd, isqrt, prod
from pathlib import Path
from random import Random
from subprocess import run
from time import process_time

import prime_norm_window_wheel_exponentfold as line
import prime_norm_window_wheel_narrowfold as narrow
from prime_norm_window_wheel_nativefold import direct, scan, split


STAGES = (0, 14, 192, 15, 16, 17)
SIGNS = (1, -1)
EXECUTABLE = Path("/tmp") / Path(__file__).stem
EULER = D(".577215664901532860606512090082402431").exp()


def divide(x, b, modulus):
    j = x % b
    if 2*j > b or (2*j == b and x > 0):
        j -= b
    value, rem = divmod(x+j*modulus, b)
    assert not rem
    return value


def signed_power(r, a, b, sign):
    modulus = (1 << (2*r))+sign*(a << r)+1
    x = b
    for i in range(2*r-2, -1, -1):
        x = x*x % modulus
        if i >= r-1 and (a >> (i-r+1)) & 1:
            x = x*b % modulus if sign == 1 else divide(x, b, modulus) % modulus
    return x


def controls():
    stats = Counter()
    for r in range(9, 14):
        t = 1 << r
        for a in range(3, 226, 6):
            for sign in SIGNS:
                n = t*t+sign*a*t+1
                prime = all(n % p for p in line.TRIAL if p*p <= n)
                assert n % 24 == 17
                if r % 5 == 0 and a == 123:
                    v = 1 << (r//5)
                    divisor = v*v+sign*3*v+1
                    assert 1 < divisor < n and n % divisor == 0
                    stats["fifths"] += 1
                s = isqrt(a-2)
                if sign < 0 and not r % 2 and s*s == a-2:
                    divisor = t-1-(s << (r//2))
                    assert 1 < divisor < n and n % divisor == 0
                    stats["squares"] += 1
                stats["primes"] += prime
                for b in (3, 6):
                    value = signed_power(r, a, b, sign)
                    assert value == pow(b, (n-1)//2, n)
                    assert (value == n-1) == prime
                    if sign < 0:
                        y = pow(b, 1 << (r-1), n)
                        z = pow(y, 1 << r, n)
                        assert ((z+pow(y, a, n)) % n == 0) == prime
                    stats["powers"] += 1
    print("verified proofs", dict(stats))


def sparse_division(digits, top, bases, u, b):
    # Compute the correction from the signed representation by Horner evaluation.
    rem = top % b
    sign = top
    for digit, radix in zip(reversed(digits), reversed(bases)):
        rem = (rem*radix+digit) % b
        if not sign:
            sign = digit
    j = rem-b if 2*rem > b or (2*rem == b and sign > 0) else rem
    data = digits.copy()
    data[0] += j
    data[len(data)//2] += j*u
    q, rem = divmod(top+j, b)
    for i in range(len(data)-1, -1, -1):
        data[i], rem = divmod(rem*bases[i]+data[i], b)
    assert rem == 0
    out, carry = scan(data, bases)
    assert abs(carry+q) <= 1
    return out, carry+q


def transform(pool):
    rng = Random(331)
    stats = Counter()
    n, r = 8, 395
    t = 1 << r
    offsets = [(r*j+n-1)//n for j in range(4*n)]
    bases = [1 << (offsets[j+1]-offsets[j]) for j in range(2*n)]

    def value(digits, top):
        return sum(x << e for x, e in zip(digits, offsets))+(top << (2*r))

    for u in (-3, -9, -27, -51, -111, -225):
        modulus = t*t+u*t+1
        fields = [p for p in pool if split(p, u)][:2]
        assert len(fields) == 2
        assert all(set(split(p, u)) == {(-v) % p for v in split(p, -u)} for p in fields)
        for top in (-1, 0, 1):
            for test in range(3):
                x = [rng.randrange(-b//2, b//2) for b in bases]
                if test < 2:
                    x = [b//2-1 if test else -b//2 for b in bases]
                y = value(x, top)
                x[0] -= top
                x[n] -= top*u
                rows = [narrow.residues(x, offsets, p, u, stats) for p in fields]
                coeffs = narrow.lift(rows, fields, narrow.parity(x, offsets, u))
                assert coeffs == direct(x, offsets, u)
                digits, carry = scan(coeffs, bases)
                digits[0] -= carry
                digits[n] -= carry*u
                digits, carry = scan(digits, bases)
                z = value(digits, carry)
                assert (z*t-y*y) % modulus == 0 and 100*abs(z) < 51*t*t
                for b in (3, 6):
                    result = value(*sparse_division(digits, carry, bases, u, b))
                    assert result == divide(z, b, modulus)
                    assert (b*result-z) % modulus == 0
                    assert 100*abs(result) < 51*t*t
                    stats["signed steps"] += 1
        for y in (-t*t//2-1, t*t//2, -9, -3, 0, 3, 9, -t, t):
            digits, top = scan([y]+[0]*(2*n-1), bases)
            for b in (3, 6):
                z = value(*sparse_division(digits, top, bases, u, b))
                assert z == divide(y, b, modulus) and (z*b-y) % modulus == 0
                stats["ties"] += 2*(y % b) == b
                stats["wrong sign"] += (y-(y % b)*modulus) % b != 0
    assert stats["ties"] and stats["wrong sign"]
    print("signed transform", dict(stats))


def order_hits():
    # S_{-1}=0, S_0=1. Check the two signs jointly at the exact period.
    wheel = 3*prod(line.PRIMES)
    table = [1]
    states = {a: (0, 1) for a in line.MULTIPLIERS}
    selected = []
    stats = Counter()
    for d in range(1, 193):
        cyclo = (1 << d)-1
        for e in range(1, d):
            if d % e == 0:
                cyclo //= table[e]
        table.append(cyclo)
        modulus = cyclo
        while (common := gcd(modulus, wheel)) > 1:
            modulus //= common
        for a in line.MULTIPLIERS:
            prev, now = states[a]
            if not d % 2:
                prev, now = now, a*now-prev
                states[a] = prev, now
            if modulus == 1:
                continue
            for sign in SIGNS:
                u = sign*a
                test = now-sign*prev if d % 2 else prev
                gate = gcd(modulus, test)
                stats["gates"] += 1
                found = False
                if gate > 1 or a in (3, 9, 27, 51, 123, 225):
                    for j in range(d//2+1):
                        x = 1 << j
                        f = gcd(x*x+u*x+1, modulus)
                        if gate > 1:
                            stats["gated phases"] += 1
                        else:
                            stats["audit phases"] += 1
                        if f > 1:
                            assert gate % f == 0
                            assert f <= 2**17 and all(f % p for p in line.TRIAL if p*p <= f)
                            found = True
                            for residue in {j, -j % d}:
                                selected.append((u, d, residue))
                            print("contact", u, d, j, f)
                assert found == (gate > 1)
                stats["passes"] += found
    print("order filter", dict(stats), "classes", len(selected))
    return selected


def panels():
    with redirect_stdout(StringIO()):
        plans = [line.widths(n) for n in line.GEOMETRIES]
        pool = line.field_list(line.GEOMETRIES[0])
    assert (2*line.R-1)*D(2).log10() > 99999999
    return plans, pool


def count(plans, orders):
    data = [f"{plans[0].get(a, 0)} {plans[1].get(a, 0)}" for a in line.MULTIPLIERS]
    data += [str(len(orders))]+[f"{u} {d} {j}" for u, d, j in orders]
    result = run([str(EXECUTABLE)], input="\n".join(data)+"\n",
                 capture_output=True, text=True, timeout=10)
    print(result.stderr.strip())
    result.check_returncode()
    bins = {}
    for row in result.stdout.splitlines():
        stage, plan, sign, *values = map(int, row.split())
        assert len(values) == line.POSITIONS and min(values) >= 0
        bins[plan, stage, sign] = values
    for plan, widths in enumerate(plans):
        for sign in (0, 1):
            prev = None
            for stage in STAGES:
                values = bins[plan, stage, sign]
                if prev is not None:
                    assert all(x >= y for x, y in zip(prev, values))
                prev = values
            print("counts", plan, sign, sum(widths.values()),
                  *(sum(bins[plan, stage, sign]) for stage in STAGES))
        expected = ((38117398, 6641545, 6628819), (76251413, 13316347, 13292674))
        assert tuple(sum(bins[plan, stage, 0]) for stage in STAGES[:3]) == expected[plan]
    return bins

def price(bins, plans, plan, truth, factor=D(1), upper=True):
    depth = 14 if truth == 192 else 17
    miss = D(1)
    tests = 0
    worst = 0
    for j in range(line.POSITIONS):
        size = bins[plan, truth, 0][j]+bins[plan, truth, 1][j]
        if not size:
            continue
        r = line.R+j*line.BAND+(line.BAND-1 if upper else 0)
        before = 1-miss-D(".002002")
        miss *= (1-factor*depth*EULER/(2*r+1))**size
        tests += size
        worst = r
        if miss <= D(".497998"):
            break
    score = 1-miss-D(".002002")
    assert before < D(".5")
    print("odds", plan, truth, factor, "upper" if upper else "lower", j, worst, tests,
          f"{before:.12f}", f"{score:.12f}")
    n = line.GEOMETRIES[plan]
    raw = 2*sum(plans[plan].values())
    stages = (truth,)
    if truth == 17 and factor == 1 and upper:
        stages = STAGES[1:]
    times = []
    for access in stages:
        positive = bins[plan, access, 0][:j+1]
        negative = bins[plan, access, 1][:j+1]
        launches = sum(positive)+sum(negative)
        assert launches >= tests and (access != truth or launches == tests)
        exponent0 = line.R+(line.BAND-1 if upper else 0)
        squares = 2*worst-1
        for index, (a, b) in enumerate(zip(positive, negative)):
            squares += (a+b)*(2*(exponent0+index*line.BAND)-1)
        level = 14 if access == 192 else access
        setup = D(1000)+D(raw)/1000+D(4**level)/4_000_000
        if access != 14:
            setup += 20
        transfer = D(8*(raw+launches))/320_000_000_000
        other = setup+75*86400+transfer+launches+1+D(".018")*sum(positive)
        divs = D(".090")*sum(negative)+D(".135")
        work = squares*line.PRICE*128/(9*2**20*92)
        elapsed = other+divs+2*n*work
        control = other+divs+(33 << 18)*work
        times.append(elapsed)
        print("calendar", access, launches, sum(negative),
              *(f"{x:.6f}" for x in (elapsed/line.YEAR, control/line.YEAR,
                                      100*(1-elapsed/control), control/elapsed,
                                      (elapsed+99*divs)/line.YEAR)))
    if len(times) > 1:
        for index, prev in enumerate(times[:-1]):
            saved = prev-times[-1]
            print("vs TF17", stages[index], *(f"{x:.6f}" for x in
                  (saved/line.YEAR, 100*saved/prev, prev/times[-1], saved/raw)))
    return score


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        start = process_time()
        panels_by_size, certified = panels()
        controls()
        transform(certified)
        extra = order_hits()
        hist = count(panels_by_size, extra)
        for geometry in (0, 1):
            price(hist, panels_by_size, geometry, 192)
            price(hist, panels_by_size, geometry, 17)
            price(hist, panels_by_size, geometry, 17, upper=False)
            price(hist, panels_by_size, geometry, 17, D(".5"))
        print("Python CPU excluding compiled sieve", f"{process_time()-start:.4f}")
