"""Integer oracle for the five-variable carry with eleven alternating skipped fields.

Use physical root scales and bounds, but short negacyclic polynomials in the
connected replay.  The inverse representatives are synthesized within bounds.
"""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from math import prod
from operator import xor
from random import Random

from flint import ctx, fmpz

import gfn_midpoint_guard as guard
from gfn_aligned_carry import paired
from gfn_aligned_supply import HIGH, LOW, N
from gfn_discovery_direct_gain import BLOCK, R, center, mont, nearest, shift, square, value
from gfn_discovery_direct_short import choice, nonsquare
from gfn_dither import dot
from gfn_half_fold_check import folded_bound, raw_bounds
from structure import progression_primes


ORDER = N//4
K = R//4
LIMIT = R//2
RATIO = 5450
GUARD = F(995, 1000)
# Increasing indices in the 58 variable primes. Include both limiting even d.
CELLS = {
    344: (57, 56, 55, 54, 52),
    448: (57, 56, 55, 54, 0),
    512: (57, 56, 55, 54, 0),
    640: (57, 56, 48, 1, 0),
    662: (57, 56, 32, 1, 0),
}


def output_limit(q):
    """Bound the skipped layers, signed octets, shifted last sum and last product."""
    pad = max(q-K, 2*(K-q))
    for d in range(-2, 2):
        assert -pad <= d*(K-q) < d*(K-q)+K <= q+pad

    def weighted(m):
        return (LIMIT*q+m*(q//2))//R

    def corrected(m):
        return q+pad+(m*(q//2)+R-1)//R

    # Forward starts with |digit| <= q. Each odd layer restores the biased fold.
    forward = q
    for _ in range(9):
        skipped = forward+weighted(forward)
        forward = corrected(skipped)
        assert max(skipped, forward) < LIMIT
    folded = folded_bound(forward, q)
    raw = raw_bounds(q, folded, 0xff)
    assert all(x+folded_bound(x, q) < LIMIT for x in raw)

    # The sibling join can give two unweighted children, each with error pad,
    # or two weighted children. Subsequent joins pair opposite child types.
    inverse = q+2*max(pad, (q+3)//4)
    assert inverse < LIMIT
    for _ in range(8):
        restored = corrected(inverse)
        inverse = restored+weighted(restored)
        assert max(restored, inverse) < LIMIT
    # The final sum can exceed 2q. Shift before addition to avoid signed overflow.
    peak = weighted(inverse)
    for d in range(-2, 3):
        lo = max(-inverse, d*K-K//2)
        hi = min(inverse, d*K+K//2-1)
        if lo <= hi:
            for x in (lo, hi):
                assert ((x >> 29)+1) >> 1 == d
                peak = max(peak, abs(x-d*q))
    return peak


def field_bounds():
    primes = [q for q in progression_primes(ORDER, 1_103_626_241) if q >= 810_024_961]
    assert primes == [q for q in range(1536*ORDER+1, 2109*ORDER, ORDER)
                      if fmpz(q).is_prime()]
    assert len(primes) == 64 and N == 2**21
    words = {q: output_limit(q) for q in primes}
    assert all(words[q] < q for q in primes)
    assert output_limit(1530*ORDER+1) > 1530*ORDER+1
    variable, fixed = primes[:-6], primes[-6:][::-1]
    t = prod(fixed)
    largest = prod(variable[-5:])
    # C=dS, Q=ST. Thus d >= LOW/max(S), and d <= T/(5450 LOW).
    minimum = (LOW+largest-1)//largest
    assert minimum == 344 and t//(RATIO*LOW) == 663
    factors = {q: nonsquare(q) for q in primes}
    assert all(k % 2 for k in factors.values()) and max(factors.values()) == 13
    u = max(words[q] for q in variable)
    v, sent = [], []
    for q in fixed:
        first = 5*u*(q//2)
        p = (first+LIMIT*q)//R
        # Tagging a representative towards zero cannot exceed max(|w|,q).
        transfer = max(p+words[q], q)
        second = p*(q//2)+transfer
        assert max(first, second) < 2**63 and transfer < LIMIT
        sent.append(transfer)
        v.append((second+LIMIT*q)//R)
    assert max(u, *v)+max(fixed)//2 < LIMIT

    # |r|/S is bounded by the five largest individual contributions. The
    # signed predecessor in D=d*r+Jb contributes at most GUARD+|r|/(ST).
    radius = sum(sorted(F(factors[q]*words[q], q) for q in variable)[-5:])
    lift = GUARD+radius*F(HIGH+1, t)
    mu = F(3*t, LOW)
    mu_min = minimum*RATIO
    mass = sum(v)
    y = sum(F(factors[q]*w, q) for q, w in zip(fixed, v, strict=True))
    level = int(y+lift)
    h = int(mu*lift)+2
    error = 1+F(mass, 2*BLOCK)+F(mass, 2*BLOCK**2)
    top = mu*y+error
    lift_error = error/mu_min+top/(2*BLOCK**2)
    final_error = F(mass, 2*BLOCK**2)+F(level, 2*BLOCK)+mu/(LOW-1)
    assert lift+lift_error < 1 and final_error < F(4, 65536)
    assert level == 13 and h == 10_800_829
    reciprocal = F(BLOCK**2, mu_min)+1
    assert max(top, reciprocal, level*(mu+1)+h) < LIMIT
    assert mu*BLOCK*max(factors.values())/min(fixed)+1+max(v) < LIMIT
    assert (mass//2+BLOCK)*BLOCK < 2**63
    assert top*reciprocal < 2**63
    assert top*BLOCK+mass//2+BLOCK+level*(BLOCK//2) < 2**63
    # Signed Montgomery output < q, closing the forward induction above.
    assert mass+level+2*h < R
    print("Variable and fixed counts, max u, transfer, v, emission mass",
          len(variable), len(fixed), u, max(sent), max(v), mass+level+2*h)
    print("Lift with error, projection error, level, h", float(lift+lift_error),
          float(final_error), level, h)
    return variable, fixed, words


def guard_check():
    """Reapply the independent 13-bit midpoint comparison at the parity guard."""
    count, fixed, mean, cap, variance = guard.moments(13, False)
    assert count == N//2 and guard.EVENTS == 2*N*(N//2+683)
    assert N*(F(2, LOW)+F(1, LOW**2)) < F(1, 10**10)
    with ctx.workprec(192):
        for ratio in (5400, 5401, RATIO):
            threshold = GUARD*ratio-fixed-N*mean-F(1, 10**10)
            low, high = guard.positive_tail(count, cap, variance, threshold)
            if ratio == 5400:
                assert low > guard.ball(guard.SPAN_RISK)
            else:
                assert high < guard.ball(guard.SPAN_RISK)
            print("Ratio, independent span comparison", ratio, high.str(12))


def tag(w, q, bit):
    """Choose a congruent first transfer carrying b mod 2 in its low bit."""
    sign = w >> 31
    tagged = w-(((q ^ sign)-sign) & -((w ^ bit) & 1))
    assert abs(tagged) <= max(abs(w), q) < LIMIT
    assert (tagged-w) % q == 0 and (tagged & 1) == bit
    return tagged


def recover(coefficients, image, fields, words, rng, stats):
    """Synthesize physical inverse words from each scaled short-ring square."""
    rows = [[] for _ in coefficients]
    for (q, denominator, target, scale), plane in zip(fields, image, strict=True):
        inverse_scale = (N//8)*pow(R, -1, q) % q
        for i, x in enumerate(square(plane)):
            residue = x*inverse_scale % q
            w = center(residue, q)
            other = w-q if w >= 0 else w+q
            if abs(other) <= words[q] and rng.getrandbits(1):
                w = other
            assert abs(w) <= words[q]
            assert (w*denominator-target*coefficients[i]) % q == 0
            assert (x-coefficients[i]*scale**2) % q == 0
            rows[i].append(w)
    stats["inverse words"] += len(coefficients)*len(fields)
    return rows


class Plan:
    def __init__(self, variable, fixed, d, stats):
        self.s, self.t, self.d = prod(variable), prod(fixed), d
        self.radix = d*self.s
        assert d % 2 == 0 and d % 3 and LOW <= self.radix <= HIGH
        assert self.s*self.t >= RATIO*self.radix**2
        self.fixed, self.fields = fixed, []
        self.parts, self.cofactors = [], []
        for i, q in enumerate(variable+fixed):
            base = self.s//q if i < 5 else self.s*(self.t//q)
            target = 1 if i < 5 else R
            k, scale = choice(target*R*pow(base*(N//8), -1, q) % q, q)
            assert k % 2 and ((N//8)*scale**2*k*base-R*target) % q == 0
            if k != 1:
                assert ((N//8)*scale**2*base-R*target) % q != 0
                stats["omitted nonsquare"] += 1
            self.fields.append((q, k*base, target, scale))
            if i < 5:
                self.parts.append(k*base)
            else:
                self.cofactors.append(k*(self.t//q))
        self.matrix = [[center(R**2*x*pow(self.s*y, -1, q), q) for x in self.parts]
                       for q, y in zip(fixed, self.cofactors, strict=True)]

    def transport(self, row, bit, stats):
        u = row[:5]
        r = dot(u, self.parts)
        beta = (bit ^ reduce(xor, u)) & 1
        p = [mont(paired(u[:4], weights[:4])+u[4]*weights[4], q)
             for q, weights in zip(self.fixed, self.matrix, strict=True)]
        sent = [x-y for x, y in zip(row[5:], p, strict=True)]
        stats["retagged"] += (sent[0] ^ beta) & 1
        sent[0] = tag(sent[0], self.fixed[0], beta)
        return r, p, sent

    def project(self, data, coefficients, draws, a, stats):
        c, t = self.radix, self.t
        weights = [nearest(a*x*BLOCK**2, c) for x in self.cofactors]
        hi = [nearest(x, BLOCK) for x in weights]
        lo = [x-BLOCK*y for x, y in zip(weights, hi, strict=True)]
        reciprocal = nearest(BLOCK**2*c, a*t)
        whole = nearest(a*t, c)
        frac = nearest((a*t-whole*c)*BLOCK, c)
        quotient = [(x-r)//self.s for x, (r, _, _) in zip(coefficients, data, strict=True)]
        outputs = []
        for i, previous in enumerate(shift(quotient)):
            r, p, sent = data[i]
            assert coefficients[i] == r+self.s*quotient[i]
            incoming = [w if i else -w for w in data[i-1][2]]
            v = [mont(x*center(c, q)+y, q)
                 for x, y, q in zip(p, incoming, self.fixed, strict=True)]
            exact = self.d*r+previous
            beta = incoming[0] & 1
            assert beta == exact & 1
            top, low = paired(v, hi), paired(v, lo)
            scaled = (top >> 24)*reciprocal
            z = scaled >> 48
            bit = (z ^ beta ^ reduce(xor, v)) & 1
            level = -z-bit
            raw = dot(v, self.cofactors)
            assert abs(level) <= 13 and raw+level*t == exact
            assert raw+(-z-(bit ^ 1))*t != exact
            stats["wrong parity"] += 1
            stats["nearest misses"] += -nearest(scaled, BLOCK**2) != level
            stats["wrong predecessor"] += (sent[0] ^ beta) & 1
            stats["wrong wrap"] += i == 0 and 2*previous % t != 0
            remainder = top+((low+(draws[i] << 32)) >> 24)+level*frac
            h = level*whole+(remainder >> 24)
            projected = level*whole*BLOCK**2+top*BLOCK+low+level*frac*BLOCK
            assert abs(projected*c-a*exact*BLOCK**2)*65536 < 4*c*BLOCK**2
            assert h == (projected+(draws[i] << 32)) >> 48
            assert abs(h) <= 10_800_829
            outputs.append((exact, v, level, h, beta))
        return outputs

    def emit(self, outputs, a, stats):
        c = self.radix
        digits, parity = [], []
        image = [[] for _ in self.fields]
        for i, (exact, v, level, h, beta) in enumerate(outputs):
            previous = outputs[i-1][3] if i else -outputs[-1][3]
            e = a*exact-c*h+previous
            assert abs(e) <= c and (beta ^ previous) & 1 == e & 1
            stats["wrong h"] += (h ^ previous) & 1
            parity.append((beta ^ previous) & 1)
            digits.append(e)
            for j, (q, _, _, scale) in enumerate(self.fields):
                if j < 5:
                    weights = [a*x for x in self.cofactors]+[a*self.t, 1]
                    num = paired(v+[level, previous], [center(w*R*scale, q) for w in weights])
                else:
                    num = v[j-5]*center(a*self.cofactors[j-5]*R*scale, q)
                    num += paired([h, previous], [center(-c*R*scale, q), center(R*scale, q)])
                out = mont(num, q)
                assert abs(out) < q and (out-e*scale) % q == 0
                image[j].append(out)
        return digits, parity, image


def replay(plan, words, rng, stats):
    n, c = 32, plan.radix
    modulus = c**n+1
    # Guard edges exercise both full periods. Later inputs are actual squares.
    limit = int(GUARD*plan.s*plan.t)
    coefficients = [limit, -limit, limit-1, 1-limit, 0, 1, -1]
    coefficients += [rng.randint(-limit, limit) for _ in range(n-len(coefficients))]
    for a in (1, 3):
        rows = []
        for x in coefficients:
            row = [center(x*target*pow(base, -1, q), q)
                   for q, base, target, _ in plan.fields]
            rows.append(plan.transport(row, x & 1, stats))
        draws = [4, 65532]+[rng.randrange(8192)*8+4 for _ in range(n-2)]
        outputs = plan.project(rows, coefficients, draws, a, stats)
        digits, parity, image = plan.emit(outputs, a, stats)
        assert (value(digits, c)-a*plan.d*value(coefficients, c)) % modulus == 0
        for factor in (1, 3, 3, 1, 3, 1):
            before = plan.d*value(digits, c) % modulus
            square_words = square(digits)
            diagonal = [0 if i & 1 else parity[i//2] ^ parity[i//2+n//2] for i in range(n)]
            assert diagonal == [x & 1 for x in square_words]
            assert max(map(abs, square_words)) <= limit
            inverse = recover(square_words, image, plan.fields, words, rng, stats)
            rows = [plan.transport(row, b, stats) for row, b in zip(inverse, diagonal, strict=True)]
            outputs = plan.project(rows, square_words, draws, factor, stats)
            digits, parity, image = plan.emit(outputs, factor, stats)
            assert (plan.d*value(digits, c)-factor*before**2) % modulus == 0
            stats["squares"] += 1
            stats["positions"] += n
        stats["positions"] += n


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable parity and scale checks")
    guard_check()
    pool, fixed, words = field_bounds()
    random = Random(20261221819)
    counts = Counter()
    for d, indices in CELLS.items():
        plan = Plan([pool[i] for i in indices], fixed, d, counts)
        replay(plan, words, random, counts)
    assert counts["omitted nonsquare"] and min(counts.values()) > 0
    assert counts["wrong parity"] == counts["positions"] == 2240
    print(dict(counts))
