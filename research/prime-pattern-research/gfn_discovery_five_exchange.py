"""Replay the five-factor exchange using the actual signed words of each short square."""

from collections import Counter
from functools import cache
from math import gcd, prod
from random import Random

from gfn_aligned_carry import paired
from gfn_discovery_direct_gain import mont
from gfn_discovery_direct_short import choice
from gfn_discovery_parity_check import GUARD, N, R, output_limit
from gfn_discovery_parity_grid import PRIMES, VARIABLE
from gfn_discovery_trits import encode, first, second
from gfn_discovery_trits_check import apply_h, evaluate, multiply
from gfn_dither import center, dot, nearest, shift, square
from gfn_half_fold_check import half_fold
from gfn_skip_divide8 import terminal
from gfn_skip_middle_cut import octet, root, split, times

FIXED = PRIMES[:5]
PIVOT = PRIMES[5]
S = prod(FIXED)
K = R//4
M = 1 << 15
UNIT = 1 << 48
DRAW = 8192
SEED = 20261223197
SIGNS = (1, 1, -1, -1, 1)
RATIOS = tuple(sign*((q-PIVOT) >> 18) for q, sign in zip(FIXED, SIGNS, strict=True))
assert RATIOS == (48, 42, -32, -18, 6)


def combine(u):
    """Two biased folds combined into one low product. Unfolded inputs are signed."""
    first_pair = u[0]+u[1]
    second_pair = u[2]+u[3]
    assert max(abs(first_pair), abs(second_pair)) < R//2
    slope = (first_pair >> 30) - (second_pair >> 30)
    mixed = (first_pair-second_pair+u[4]) % R
    merged = center(mixed-slope*PIVOT, R)
    exact = dot(SIGNS, u)-slope*PIVOT
    assert merged == exact and abs(merged) < R//2
    return merged


def ordinary_terminal(left, right, w, q):
    """Full odd and even products, one folded sibling on each row."""
    a = octet(left, 1, w, q, False)
    b = [half_fold(y, q) for y in octet(right, -1, w, q, False)]
    sums = [x+y for x, y in zip(a, b, strict=True)]
    assert max(map(abs, sums)) < R//2
    plain = [x-q*(x >> 30) for x in sums]
    weighted = [times(x-y, pow(w, -1, q), q, False) for x, y in zip(a, b, strict=True)]
    return plain + weighted


def transform32(data, q, base, divisor=None, fault=None):
    """Two forward and inverse levels, signed octets, no synthesized short inverses."""
    w = root(q, 8)
    first_half = [times(v, w*w, q, True) for v in data[16:]]
    children = []
    for sign, t in ((1, w), (-1, pow(w, 3, q))):
        child = [x+sign*y for x, y in zip(data[:16], first_half, strict=True)]
        left, right = split(child, t, q)
        if divisor is None:
            parts = ordinary_terminal(left, right, t, q)
        else:
            parts = terminal(left, right, t, base, q, True, fault)
        children.append(parts)
    lower, upper = [], []
    for i, (x, y) in enumerate(zip(*children, strict=True)):
        total, delta = x+y-q, y-x
        assert max(abs(total), abs(delta)) < R//2
        if divisor is None:
            folded = total - q*(((total >> 29)+1) >> 1)
            weight = 1
        else:
            exponent = 0 if fault == "scale" else 1+i%8
            weight = K*pow(divisor*pow(base, exponent, q), -1, q)
            folded = times(total, weight, q, True)
        lower.append(folded)
        upper.append(times(delta, weight*w*w, q, True))
    return lower + upper


class Exchange:
    def __init__(self, base, n):
        self.base = base
        self.n = n
        self.rotations = tuple(q for q in VARIABLE if base % q == 0)
        self.right = self.rotations + (PIVOT,)
        self.fields = FIXED + self.right
        self.s0 = prod(self.rotations)
        self.d = base//self.s0
        self.t = self.s0*PIVOT
        self.parts = [self.t//q for q in self.right]
        assert len(self.rotations) == 5 and self.d*self.s0 == base
        assert self.d % 2 == 0 and S*self.t >= 5450*base**2
        assert all(pow(base, n, q) != q-1 for q in self.fields)
        self.kappa, self.scale = [], []
        for q, part in zip(self.right, self.parts, strict=True):
            target = -R**2*M*pow((n//8)*S*part, -1, q) % q
            k, sigma = choice(target, q)
            self.kappa.append(k)
            self.scale.append(sigma)
        self.ell = min(range(1, 17), key=lambda ell: sum(self.caps(ell)))
        self.matrix = self.weights(self.ell)
        self.parts_s = [self.ell*r*(S//q) for q, r in zip(FIXED, RATIOS, strict=True)]
        self.constant = R*M*self.ell*pow((1 << 18)*self.kappa[-1]*self.s0, -1, PIVOT)
        self.pivot_row = (center(self.constant*base, PIVOT), center(-self.constant, PIVOT))
        assert sum(self.caps(self.ell)) + 12_000_000 < R
        self.low_bound = M*self.d+1+sum(
            (3*(PIVOT-q)*k*v+q-1)//q
            for q, k, v in zip(self.rotations, self.kappa[:5], self.caps(self.ell), strict=True))

    def weights(self, ell):
        matrix = []
        for q, k, part in zip(self.rotations, self.kappa[:5], self.parts[:5], strict=True):
            row = [center(-R*M*ell*r*pow(s*k*part, -1, q), q)
                   for r, s in zip(RATIOS, FIXED, strict=True)]
            matrix.append(row)
        return matrix

    def caps(self, ell):
        limits = [3*s//4 for s in FIXED]
        return [(R//2*q + output_limit(q) + dot(limits, map(abs, row)))//R
                for q, row in zip(self.rotations, self.weights(ell), strict=True)]

    def scale_at(self, j, i):
        if j < 5:
            return pow(self.base, i%8, FIXED[j])
        return self.scale[j-5]

    def import_words(self, digits):
        return [[center(v*self.scale_at(j, i), q) for i, v in enumerate(digits)]
                for j, q in enumerate(self.fields)]

    def inverse(self, words, c, stats):
        assert self.n == 32
        result = []
        for j, (q, data) in enumerate(zip(self.fields, words, strict=True)):
            divisor = self.parts_s[j] if j < 5 else None
            out = transform32(data, q, self.base, divisor)
            if divisor is not None:
                assert max(map(abs, out)) <= 3*q//4
                back = apply_h(out, self.base)
                assert all((v*divisor-x) % q == 0 for v, x in zip(back, c, strict=True))
                if stats["transforms"] < 11:
                    for fault in ("root", "sign", "scale"):
                        broken = transform32(data, q, self.base, divisor, fault)
                        assert any((x-y) % q for x, y in zip(out, broken, strict=True))
                        stats["terminal faults caught"] += 1
            else:
                assert max(map(abs, out)) <= output_limit(q)
                scale = S*self.kappa[j-5]*self.parts[j-5]
                assert all((scale*v+R*M*x) % q == 0 for v, x in zip(out, c, strict=True))
            stats["transforms"] += 1
            stats["uncentered inverse words"] += sum(2*abs(x) > q for x in out)
            result.append(out)
        return list(zip(*result, strict=True))

    @cache
    def projection(self, a):
        denominator = M*self.base
        slope = nearest(a*self.t*R, denominator)
        g = nearest(slope, R)
        f = slope - R*g
        psi = [nearest(-a*k*part*UNIT, denominator)
               for k, part in zip(self.kappa, self.parts, strict=True)]
        assert all(-R//2 <= x < R//2 for x in [g, f, *psi])
        return g, f, psi

    def project(self, words, beta, a, draw, exact, stats):
        g, f, psi = self.projection(a)
        y = dot(self.kappa, words)
        alpha = center(y+M*beta, 2*M)
        assert abs(alpha) < M
        residual = dot(words, [k*t for k, t in zip(self.kappa, self.parts, strict=True)])
        assert M*exact == alpha*self.t-residual and exact % 2 == beta
        wrong = center(y+M*(beta ^ 1), 2*M)
        assert abs(wrong*self.t-residual-M*exact) == M*self.t
        low = paired(words, psi)
        assert abs(low+draw) < 1 << 63
        h = alpha*g+((alpha*f+((low+draw) >> 16)) >> 32)
        projected = alpha*(R*g+f)*65536+low
        assert h == (projected+draw)//UNIT
        assert abs(projected*self.base-a*exact*UNIT)*2*DRAW < self.base*UNIT
        gamma = (alpha-y)//M
        delta = a*((PIVOT-1)//M*alpha+gamma)-self.d*h
        assert M*delta == a*(PIVOT*alpha-y)-M*self.d*h
        if self.low_bound < R//2:
            z = center(a*(PIVOT*alpha-y % R)-M*self.d*h, R)
            assert abs(z) <= self.low_bound and z == M*delta
            stats["low delta"] += 1
        stats["y outside signed word"] += abs(y) >= R//2
        stats["beta corruptions caught"] += 1
        stats["max alpha"] = max(stats["max alpha"], abs(alpha))
        return words, h, delta

    def lift(self, c, transformed, bits, a, draws, stats):
        assert max(map(abs, c)) < GUARD*S*self.t
        k = [dot(row[:5], self.parts_s) for row in transformed]
        hk = apply_h(k, self.base)
        merged = [combine(row[:5]) for row in transformed]
        results = []
        for i, row in enumerate(transformed):
            exact, remainder = divmod(c[i]-hk[i], S)
            assert not remainder and c[i] % 2 == bits[i]
            previous = transformed[i-1][:5]
            sign = 1 if i else -1
            v = []
            for j, weights in enumerate(self.matrix):
                dot5 = paired(previous[:4], weights[:4]) + previous[4]*weights[4]
                v.append(mont(row[j+5]+sign*dot5, self.right[j]))
            current, prev = self.pivot_row
            pivot = row[-1]+current*merged[i]+sign*prev*merged[i-1]
            v.append(mont(pivot, PIVOT))
            for j, (q, word) in enumerate(zip(self.right, v, strict=True)):
                assert abs(word) < q and (word*self.kappa[j]*self.parts[j]+M*exact) % q == 0
            if i == 0 and merged[-1] % PIVOT:
                assert (mont(pivot+2*prev*merged[-1], PIVOT)-v[-1]) % PIVOT
                stats["wrap faults caught"] += 1
            results.append(self.project(v, bits[i], a, draws[i], exact, stats))
        return results

    @cache
    def output_weights(self, a, j, lane):
        q = self.fields[j]
        scale = R*self.scale_at(j, lane)
        if j < 5:
            terms = [a*k*((self.s0-t)//M)
                     for k, t in zip(self.kappa[:5], self.parts[:5], strict=True)]
            factors = terms + [1, self.s0]
        else:
            part = self.kappa[j-5]*self.parts[j-5]
            factors = [-a*part*pow(M, -1, q), 1, -self.base]
        return [center(scale*x, q) for x in factors]

    def emit(self, lifted, a, bits, stats):
        image = [[] for _ in self.fields]
        digits, parity = [], []
        for i, (v, h, delta) in enumerate(lifted):
            previous = lifted[i-1][1] if i else -lifted[-1][1]
            delta_terms = sum(k*word*((self.s0-part)//M)
                              for k, word, part in zip(self.kappa, v, self.parts, strict=True))
            digit = delta*self.s0+a*delta_terms+previous
            assert abs(digit) < self.base
            digits.append(digit)
            parity.append(bits[i] ^ (previous & 1))
            assert parity[-1] == digit % 2
            for j, q in enumerate(self.fields):
                weights = self.output_weights(a, j, i%8)
                if j < 5:
                    numerator = paired(v[:5]+[previous], weights[:6])+delta*weights[6]
                else:
                    numerator = paired([v[j-5], previous], weights[:2]) + h*weights[2]
                    assert (weights[2] == 0) == (j < 10)
                word = mont(numerator, q)
                assert abs(word) < q and (word-digit*self.scale_at(j, i)) % q == 0
                image[j].append(word)
                stats["emitted words"] += 1
        return digits, parity, image

    def step(self, x, parity, words, a, draws, stats):
        c = square(x)
        assert c == multiply(x, x)
        bits = [0]*len(x)
        for i, bit in enumerate(parity):
            bits[(2*i) % len(x)] ^= bit
        transformed = self.inverse(words, c, stats)
        lifted = self.lift(c, transformed, bits, a, draws, stats)
        out, newbits, image = self.emit(lifted, a, bits, stats)
        # Reconstruct aD-Hh directly, without the delta identity or any CRT lift.
        exact = [dot(row[:5], self.parts_s) for row in transformed]
        hk = apply_h(exact, self.base)
        hh = apply_h([h for _, h, _ in lifted], self.base)
        assert all(S*(e+b) == a*(v-k) for e, b, v, k in zip(out, hh, c, hk, strict=True))
        return out, newbits, image


def guard_cases(plan, rng, stats):
    """Exact physical scales with synthetic inverse representatives near the guard."""
    cap = int(GUARD*S*plan.t)
    c = [cap, -cap, 0, -1, 1, *[rng.randint(-cap, cap) for _ in range(27)]]
    b = plan.base
    transformed = []
    for q, divisor in zip(FIXED, plan.parts_s, strict=True):
        inv = pow(divisor, -1, q)
        last = evaluate(c, b, q)*inv*pow(pow(b, len(c), q)+1, -1, q) % q
        u = [0]*len(c)
        value = last
        for i in reversed(range(len(c))):
            u[i] = center(value, q)
            if 4*abs(u[i]) >= q and rng.getrandbits(1):
                u[i] -= q if u[i] > 0 else -q
            value = (b*value-c[i]*inv) % q
        assert (value+last) % q == 0
        transformed.append(u)
    for q, k, part in zip(plan.right, plan.kappa, plan.parts, strict=True):
        factor = -R*M*pow(S*k*part, -1, q)
        transformed.append([center(factor*x, q) for x in c])
    rows = list(zip(*transformed, strict=True))
    bits = [v % 2 for v in c]
    for a in (1, 3):
        for draw in (UNIT//(2*DRAW), UNIT-UNIT//(2*DRAW)):
            lifted = plan.lift(c, rows, bits, a, [draw]*len(c), stats)
            plan.emit(lifted, a, bits, stats)
            stats["guard coefficients"] += len(c)


def connected(plan, rng, stats):
    b, n = plan.base, plan.n
    modulus = b**n+1
    inverse = pow(S, -1, modulus)
    for z in (rng.randrange(modulus), 1, modulus-1, (b//2)*((modulus-1)//(b-1))):
        x = encode(S*z % modulus, b, n)
        bits = [v % 2 for v in x]
        words = plan.import_words(x)
        for a in (1, 3, 3, 1, 1, 3, 1, 3):
            draws = [(2*rng.randrange(DRAW)+1)*(UNIT//(2*DRAW)) for _ in x]
            x, bits, words = plan.step(x, bits, words, a, draws, stats)
            z = a*z*z % modulus
            stored = evaluate(x, b, modulus)
            assert stored == S*z % modulus and inverse*stored % modulus == z
            assert stored != z
            stats["connected squares"] += 1


def main():
    rng = Random(SEED)
    for control in (first(), second()):
        stats = Counter()
        short = Exchange(control.radix, 32)
        physical = Exchange(control.radix, N)
        assert short.kappa == physical.kappa and short.ell == physical.ell
        assert gcd(S, short.t) == 1
        print("d, ell, kappa, rotation mass, |M delta| bound", short.d, short.ell,
              short.kappa, sum(short.caps(short.ell)), short.low_bound)
        connected(short, rng, stats)
        guard_cases(physical, rng, stats)
        assert stats["terminal faults caught"] == 15 and stats["wrap faults caught"]
        assert stats["uncentered inverse words"] and stats["y outside signed word"]
        print("d and checks", short.d, dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep integer, range and fault checks enabled")
    main()
