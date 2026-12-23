"""Shared binary form solver for all Proth multipliers in a bounded interval."""
from dataclasses import dataclass
from itertools import product
from math import gcd, isqrt
from time import process_time

from flint import fmpz

from principal_quadratics import FORMS, SMALL, WHEEL, adjustments, panel, represented
from proth_diffusion_fareyaggregate import direction, restrict
from proth_eta import EXPONENT
from proth_eta_strips import ceil_div, roots, simple_root


@dataclass(frozen=True)
class Chart:
    step: int
    drop: int
    x0: int
    y0: int
    swapped: bool
    a: int
    b: int
    c: int
    linear_u: int
    linear_v: int
    constant: int

    def value(self, u, v):
        return ((self.a*u+self.b*v+self.linear_u)*u
                +(self.c*v+self.linear_v)*v+self.constant)

    def gradient(self, u, v):
        return (2*self.a*u+self.b*v+self.linear_u,
                self.b*u+2*self.c*v+self.linear_v)

    def point(self, u, v):
        if self.swapped:
            u, v = v, u
        return self.x0+self.step*u, self.y0+self.step*v


def charts(form):
    """An odd first partial derivative and even quadratic terms on every chart."""
    a, b, c = form
    step, drop = (2, 1) if b % 2 else (4, 3)
    for x, y in product(range(step), repeat=2):
        f, r = divmod(a*x*x+b*x*y+c*y*y-1, 1 << drop)
        if r:
            continue
        u = step*(2*a*x+b*y) >> drop
        v = step*(b*x+2*c*y) >> drop
        if u % 2:
            yield Chart(step, drop, x, y, False, 2*a, 2*b, 2*c, u, v, f)
        else:
            assert v % 2
            yield Chart(step, drop, x, y, True, 2*c, 2*b, 2*a, v, u, f)


def dimensions(m, h, drop):
    radius_bits = (m+h+1)//2
    # On small inputs allow more than two lines to keep the algorithm exact.
    bits = min((2*radius_bits+5)//3, (m-drop)//2)
    return bits, 1 << (radius_bits-bits)


def lines(chart, base_v, bits, width):
    base = 1 << bits
    constant = chart.value(0, base_v)
    base_u = simple_root(chart.a, chart.b*base_v+chart.linear_u,
                         constant, constant % 2, bits)
    du, dv = chart.gradient(base_u, base_v)
    inv = pow(du, -1, base)
    offset = -(chart.value(base_u, base_v)//base)*inv % base
    slope = -dv*inv % base
    p, q, w = direction(slope, base, 2*width)
    span = width*(q+abs(w))
    first = ceil_div(-span-q*offset, base)
    last = (span-q*offset)//base
    if 4*width**2 < base:
        assert last-first <= 1
    for j in range(first, last+1):
        # The residue condition matters for even q, where dividing a
        # congruence by q would admit spurious lines.
        v0 = j*pow(p, -1, q) % q
        u0 = offset+slope*v0+base*((j-p*v0)//q)
        lo = ceil_div(-width-v0, q)
        hi = (width-v0)//q
        lo, hi = restrict(lo, hi, u0, w, -width, width)
        if lo <= hi:
            u = base_u+base*(u0+w*lo)
            v = base_v+base*(v0+q*lo)
            yield u, v, w, q, hi-lo+1


def last_digits(chart, line, bits, remaining):
    u, v, w, q, length = line
    du, dv = chart.gradient(u, v)
    a = chart.a*w*w+chart.b*w*q+chart.c*q*q
    b, r = divmod(du*w+dv*q, 1 << bits)
    c, s = divmod(chart.value(u, v), 1 << (2*bits))
    assert r == s == 0 and a > 0
    common = a | b | c
    power = min(remaining, (common & -common).bit_length()-1)
    if bits >= 2:
        assert power <= 2
    if power == remaining:
        classes = [(0, 1)]
    elif (a | b) >> power & 1:
        classes = roots(a >> power, b >> power, c >> power, remaining-power)
    else:
        return
    for start, stride in classes:
        for t in range(start, length, stride):
            yield chart.point(u+(w*t << bits), v+(q*t << bits))


def points(form, m, h, stats):
    """Generate primitive points for all 1+k·2^m with 0<k<2^h and k=2 mod 3."""
    a, b, c = form
    for chart in charts(form):
        bits, width = dimensions(m, h, chart.drop)
        remaining = m-chart.drop-2*bits
        stats[0] += 1 << bits
        for base_v in range(1 << bits):
            for line in lines(chart, base_v, bits, width):
                stats[1] += 1
                for x, y in last_digits(chart, line, bits, remaining):
                    stats[2] += 1
                    k, rem = divmod(a*x*x+b*x*y+c*y*y-1, 1 << m)
                    assert rem == 0
                    if 0 < k < 1 << h and k % 3 == 2 and gcd(x, y) == 1:
                        yield k, x, y


def direct_points(form, m, h):
    """Independent complete-square enumeration for the small controls."""
    a, b, c = form
    delta = 4*a*c-b*b
    for k in range(2, 1 << h, 3):
        top = 4*a*(1+(k << m))
        bound = isqrt(top//delta)
        for y in range(-bound, bound+1):
            square = top-delta*y*y
            z = isqrt(square)
            if z*z == square:
                for w in {z, -z}:
                    x, rest = divmod(w-b*y, 2*a)
                    if rest == 0 and gcd(x, y) == 1:
                        yield k, x, y


def compare_points():
    total = 0
    for m, h in ((9, 6), (11, 7)):
        for group in FORMS.values():
            for form in group:
                got = list(points(form, m, h, [0, 0, 0]))
                assert len(set(got)) == len(got)
                assert set(got) == set(direct_points(form, m, h))
                total += len(got)
    print("36 complete signed-point checks", total)


def solve(m, h):
    start = process_time()
    shifts = {p: pow(2, m, p) for p in SMALL}
    switches = adjustments((1 << h)-1)
    labels = {k: 1+(k << m) for k in range(2, 1 << h, 3)
              if gcd(1+(k << m), WHEEL) == 1 and isqrt(2*k)**2 != 2*k}
    panels = {k: tuple(panel(k, shifts, switches.get(k))) for k in labels}
    stats = [0, 0, 0]
    live = set(labels)
    stages = []
    cache = {}
    for stage in range(8):
        lookups = {panels[k][stage] for k in live}
        for d in lookups:
            if d not in cache:
                cache[d] = {k for form in FORMS[d] for k, x, y in points(form, m, h, stats)}
        live = {k for k in live if k in cache[panels[k][stage]]}
        stages.append(live)
    cost = process_time()-start

    start = process_time()
    primes = {k for k, n in labels.items() if pow(fmpz(3), (n-1)//2, n) == n-1}
    direct = process_time()-start
    assert primes <= live
    for k, n in labels.items():
        assert bool(fmpz(n).is_prime()) == (k in primes)
        factors = [int(q) for q, _ in fmpz(n).factor()]
        possible = True
        for d, accepted in zip(panels[k], stages):
            possible &= all(pow(-d, (q-1)//2, q) == 1 for q in factors)
            assert (k in accepted) == possible
    print("scaled", m, h, "labels", len(labels), "passed", [len(s) for s in stages],
          "primes", len(primes), "seeds/lines/points", stats,
          "solver/direct ms", round(1000*cost, 3), round(1000*direct, 3))


def check_planted():
    recovered = 0
    for m, k in ((55, 5), (127, 5), (255, 260), (511, 404), (1023, 725)):
        h = k.bit_length()
        n = 1+(k << m)
        assert pow(3, (n-1)//2, n) == n-1
        shifts = {p: pow(2, m, p) for p in SMALL}
        for d in panel(k, shifts, adjustments(k).get(k)):
            form, point = represented(d, n)
            x, y = point
            chart, = [z for z in charts(form)
                      if (x-z.x0) % z.step == 0 and (y-z.y0) % z.step == 0]
            bits, width = dimensions(m, h, chart.drop)
            v = ((x-chart.x0) if chart.swapped else (y-chart.y0))//chart.step
            base_v = v % (1 << bits)
            count = 0
            for line in lines(chart, base_v, bits, width):
                count += 1
                if point in last_digits(chart, line, bits, m-chart.drop-2*bits):
                    recovered += 1
            assert count <= 2
    assert recovered == 40
    print("recovered using planted low bits", recovered)


def target():
    for drop in (1, 3):
        bits, width = dimensions(EXPONENT, 28, drop)
        assert 4*width**2 < 1 << bits
        print("drop", drop, "seed bits", bits, "remaining", EXPONENT-drop-2*bits)


if __name__ == "__main__":
    target()
    compare_points()
    check_planted()
    for m, h in ((15, 9), (17, 9), (19, 8), (23, 7), (37, 5)):
        solve(m, h)
