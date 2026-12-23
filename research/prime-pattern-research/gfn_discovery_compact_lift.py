"""Change the fixed CRT representatives for a single-word projection on the public GFN grid."""

from collections import Counter
from fractions import Fraction as F
from math import prod
from random import Random

from flint import fmpz

import gfn_discovery_even_pair as even
import gfn_discovery_parity_kernel as parity
from gfn_discovery_parity_check import (
    CELLS, GUARD, HIGH, LIMIT, LOW, N, Plan, R, center, dot, mont, nearest,
    nonsquare, output_limit, paired, shift,
)
from gfn_discovery_parity_grid import PRIMES, VARIABLE
from gfn_dither_device import initializer, row


L = 1 << 27
QSHIFT = 1 << 19
ARMS = ("base", "short", "straight", "packed", "high", "linear")


def groups(weights):
    for weight in sorted(set(weights)):
        indexes = [i for i, k in enumerate(weights) if k == weight]
        for start in range(0, len(indexes), 3):
            yield weight, indexes[start:start+3]


class CompactPlan(even.EvenPlan):
    def __init__(self, original, high=False):
        super().__init__(original)
        self.high = high
        self.k = []
        self.lift_weights = []
        self.cofactors = []
        for j, q in enumerate(self.fixed):
            k, rem = divmod(original.cofactors[j], self.t//q)
            assert not rem and k in (1, nonsquare(q))
            b, rem = divmod(q-1, QSHIFT)
            assert not rem
            t = (L-k*b*pow(q, -1, 2*L)) % (2*L) - L
            cofactor, rem = divmod(t*q+k*b, L)
            assert not rem and cofactor % 2 == 0 and (cofactor*L*QSHIFT+k) % q == 0
            f = cofactor*(self.t//q)
            scale = original.fields[j+5][-1]*int(fmpz(-L*QSHIFT % q).sqrtmod(q)) % q
            assert scale and ((N//8)*scale**2*self.s*f-R**2) % q == 0
            self.fields[j+5] = q, self.s*f, R, min(scale, q-scale)
            self.cofactors.append(f)
            self.k.append(k)
            self.lift_weights.append(t)
        self.matrix = [[center(R**2*x*pow(self.s*f, -1, q), q) for x in self.parts]
                       for q, f in zip(self.fixed, self.cofactors, strict=True)]

    def output_weights(self, a, j):
        q, _, _, scale = self.fields[j]
        if j < 5:
            gain = a*pow(L, -1, q)
            weights = [gain*k*((r-1)//QSHIFT)*(self.t//r)
                       for k, r in zip(self.k, self.fixed, strict=True)]
            weights.extend((gain*self.t, 1))
        else:
            weights = [-self.radix, 1, a*self.cofactors[j-5]]
        return [center(R*scale*w, q) for w in weights]

    def projection(self, a, high):
        coarse = 128 if high else 64
        m = nearest(a*self.t*coarse, self.radix)
        g = nearest(a*self.t*32768, self.radix) - m*(32768//coarse)
        return m, g, nearest(m, 4096)

    def project(self, data, coefficients, draws, a, stats):
        """Recover B from the exact coefficient, and separately via wrapped words."""
        quotients = []
        for x, (r, _, _, beta) in zip(coefficients, data, strict=True):
            quotient, remainder = divmod(x-r, self.s)
            assert not remainder and not r%2 and quotient%2 == beta
            quotients.append(quotient)
        m, g, n = self.projection(a, self.high)
        outputs = []
        for i, prior in enumerate(shift(quotients)):
            r, part, _, _ = data[i]
            _, _, sent, beta = data[i-1]
            incoming = sent if i else [-w for w in sent]
            v = [mont(x*center(self.radix, q)+y, q)
                 for x,y,q in zip(part, incoming, self.fixed, strict=True)]
            exact = self.d*r+prior
            level, rem = divmod(exact-dot(v,self.cofactors), self.t)
            assert not rem and level%2 == beta == exact%2
            residual = sum(k*((q-1)//QSHIFT)*(self.t//q)*w
                           for k,q,w in zip(self.k,self.fixed,v,strict=True))
            lift, rem = divmod(L*exact-residual, self.t)
            assert not rem and abs(lift) <= 133_578_432
            wrapped = center((beta<<31)+16*dot(v,self.lift_weights), R)
            assert wrapped == 16*lift
            assert center(wrapped+(1<<31),R) != wrapped
            stats["negative lift"] += lift < 0
            stats["positive lift"] += lift > 0
            stats["missing beta"] += beta
            stats["corrupt weight"] += center(wrapped+16*v[0],R) != wrapped

            fine = 0
            for weight, indices in groups(self.k):
                group = sum(v[j] for j in indices)
                assert abs(group) < LIMIT
                fine += weight*(group>>3)
            assert abs(fine) <= 1_711_558_903
            if self.high:
                correction = (fine*m>>32)+(lift*(256*g)>>32)
                projected = lift*m+(correction<<16)
                precision = 34
                assert abs(correction+4*draws[i]) < LIMIT
                dropped = lift*m
            else:
                x = wrapped+(fine>>12)
                correction = (x>>9)*g+(fine&4095)*n
                assert max(abs(x),abs(correction)) < LIMIT
                projected = x*m+correction
                precision = 37
                dropped = wrapped*m+(wrapped>>9)*g
            difference = abs(projected*self.radix-((a*exact)<<precision))
            assert difference*65536 < (4*self.radix)<<precision
            stats["peak error ppb"] = max(stats["peak error ppb"],
                                           difference*10**9//(self.radix<<precision))
            draw = draws[i]<<(precision-16)
            assert abs(projected+draw) < 1<<63
            h = (projected+draw)>>precision
            assert abs(h) <= 10_801_059
            stats["omitted residual"] += h != (dropped+draw)>>precision
            outputs.append((exact,v,level,h,beta))
        return outputs

    def emit(self, outputs, a, stats):
        digits, bits = [], []
        image = [[] for _ in self.fields]
        weights = [self.output_weights(a,j) for j in range(len(self.fields))]
        for i,(exact,v,level,h,beta) in enumerate(outputs):
            previous = outputs[i-1][3] if i else -outputs[-1][3]
            digit = a*exact-self.radix*h+previous
            assert abs(digit) <= self.radix and (digit&1) == ((beta^previous)&1)
            digits.append(digit)
            bits.append(digit&1)
            lift = dot(v,self.lift_weights)+L*level
            assert -L <= lift < L
            for j,((q,_,_,scale),w) in enumerate(zip(self.fields,weights,strict=True)):
                if j < 5:
                    numerator = paired(v+[lift,previous],w)
                else:
                    numerator = paired([h,previous],w[:2])+v[j-5]*w[2]
                word = mont(numerator,q)
                assert abs(word) < q and (word-digit*scale)%q == 0
                image[j].append(word)
                stats["output words"] += 1
        return digits,bits,image

    def parameters(self, a, high):
        m, g, n = self.projection(a, high)
        outputs = [row(self.output_weights(a, i), 8 if i < 5 else 2) for i in range(11)]
        values = [initializer(q for q, *_ in self.fields), "{}", "{}", "true", "{}",
                  initializer(center(self.radix, q) for q in self.fixed),
                  initializer(row(w, 4) for w in self.matrix),
                  row(self.lift_weights, 6), "{}", n, m, g, initializer(outputs)]
        return f"""template<>
DIRECT_STEP constexpr Plan parameters<{a}>() {{
    return {initializer(values)};
}}
"""


def compact_carry(plan, high):
    from gfn_discovery_carry_pivot_work import header

    source = header(plan, "plain", even=True)
    start = source.index("    const W top = paired")
    stop = source.index("    return result;", start)
    terms = []
    for k, group in groups(plan.k):
        addition = "+".join(f"v[{i}]" for i in group)
        terms.append(f"{k}*(({addition})>>3)")
    head = """    U sum = U(x.beta)<<31;
    #pragma unroll
    for (int j=0; j<6; ++j) sum += U(v[j])*(U(plan.hi.weight[j])<<4);
    const S B = S(sum)>>4;
    const S F = """+"+".join(terms)+";\n"
    if high:
        projection = """    const S z = high(F,plan.whole)+high(B,256*plan.frac)+4*S(draw);
    result.h = S((I(B)*plan.whole+I(z)*65536)>>34);
"""
    else:
        projection = """    const S X = S(sum)+(F>>12);
    const S residual = (X>>9)*plan.frac+(F&4095)*plan.recip;
    result.h = S((I(X)*plan.whole+residual+(I(draw)<<21))>>37);
"""
    return source[:start]+head+projection+"""    v[6] = B;
    v[7] = x.beta;
"""+source[stop:]


def implementation(original, arm):
    from gfn_discovery_dot import source as specialize
    from gfn_discovery_pivot_native import implementation as prior

    assert arm in ARMS
    if arm == "base":
        return original, parity.carry(), "".join(parity.parameters(original, a) for a in (1, 3))
    if arm in ("short", "straight"):
        plan, header, params = prior(original, (), "short_plain")
        if arm == "straight":
            header = specialize(header, "linear")
        return plan, header, params
    high = arm == "high"
    plan = CompactPlan(original, high)
    header = compact_carry(plan, high)
    if arm == "linear":
        header = specialize(header, "outputs")
    return plan, header, "".join(plan.parameters(a, high) for a in (1, 3))


def bounds():
    words = {q: output_limit(q) for q in PRIMES}
    fixed = PRIMES[:6]
    t = prod(fixed)
    u = max(words[q] for q in VARIABLE)
    v = []
    for q in fixed:
        first = 5*u*(q//2)
        p = (first+LIMIT*q)//R
        sent = p+words[q]
        second = p*(q//2)+sent
        assert max(first, second) < 1 << 63 and sent < LIMIT
        v.append((second+LIMIT*q)//R)
    k = [nonsquare(q) for q in fixed]
    assert k == [3, 3, 5, 3, 3, 3] and 3*max(v) < LIMIT
    radius = sum(sorted(F(2*nonsquare(q)*words[q], q) for q in VARIABLE)[-5:])
    lift = GUARD + radius*F(HIGH+1, t)
    mu = F(3*t, LOW)
    tail = sum(F(w*factor, q) for w, factor, q in zip(v, k, fixed, strict=True))
    mass = dot(k, v)
    # |B| <= L |D/T| + sum |k v|(1-1/q) / 2^19.
    bound = int(L*lift+F(mass, QSHIFT))
    narrow = (mass+7*sum(k))//8
    h = int(mu*lift)+2
    assert bound < L and narrow < LIMIT and h == 10_801_059
    assert max([bound, u, h, *v])+max(fixed)//2 < LIMIT
    assert sum(v)+L+2*h < R
    print("u, v, mu, lift, B, F, emission mass", u, v, float(mu), float(lift),
          bound, narrow, sum(v)+L+2*h)

    # Both decompositions multiply Y = B + F/65536 by rounded mu/L.
    err_y = (7*sum(k)+tail)/QSHIFT
    error = err_y*mu/L + (lift+err_y/L)/65536 + mu/(LOW-1)
    m = int(64*mu+F(1, 2))
    n = (m+2048)//4096
    x = 16*bound+(narrow+4095)//4096
    residual = ((x+511)//512)*256 + 4095*n
    wide = x*m+residual+(65535 << 21)
    assert max(x, m, residual) < LIMIT and wide < 1 << 63
    extra = (256+F(4095, 2)+F(1, 2))/(1 << 37)
    assert error+extra < F(4, 65536)
    print("Packed X, m, n, residual, wide, error", x, m, n, residual, wide, float(error+extra))

    m = int(128*mu+F(1, 2))
    z = (narrow*m+bound*32768)//R+2+4*65535
    wide = bound*m+(z << 16)
    assert max(z, m) < LIMIT and wide < 1 << 63
    extra = F(2, 1 << 18) + F(narrow, 1 << 51)
    assert error+extra < F(4, 65536)
    print("High m, z, wide, error", m, z, wide, float(error+extra))
    return words


def signed_edges(fixture):
    """Check the rounding identities across signed shifts without the ring model."""
    plan = CompactPlan(fixture)
    cases = 0
    for a in (1,3):
        m, g, n = plan.projection(a, False)
        mh, gh, _ = plan.projection(a, True)
        for lift in (-133_578_432,-33,-32,-31,-1,0,1,31,32,33,133_578_432):
            for fine in (-1_711_558_903,-4097,-4096,-4095,-1,0,1,4095,4096,4097,1_711_558_903):
                x = (lift<<4)+(fine>>12)
                w = (x>>9)*g+(fine&4095)*n
                z = (fine*mh>>32)+(lift*(gh<<8)>>32)
                assert max(abs(x),abs(w),abs(z)+4*65532) < LIMIT
                # Common exact denominator 2^58 for the quantized multiplier.
                target = ((lift<<16)+fine)*nearest(32768*a*plan.t,plan.radix)
                assert abs(((x*m+w)<<21)-target) <= 2304<<21
                assert abs(((lift*mh+(z<<16))<<24)-target) <= (2<<40)+128*abs(fine)
                for draw in (4,65532):
                    packed = x*m+w+(draw<<21)
                    high = lift*mh+((z+4*draw)<<16)
                    assert max(abs(packed),abs(high)) < 1<<63
                    assert packed>>37 == packed//(1<<37)
                    assert high>>34 == high//(1<<34)
                    cases += 1
    return cases


def main():
    import gfn_discovery_ordinary as ordinary

    words = bounds()
    fixtures = [parity.plan(), ordinary.plan()]
    # CELLS indexes primes in ascending order, the public grid is descending.
    ascending = sorted(VARIABLE)
    assert tuple(ascending) == tuple(reversed(VARIABLE))
    fixtures.extend(Plan([ascending[i] for i in indexes], list(PRIMES[:6]), d, Counter())
                    for d,indexes in CELLS.items())
    print("Signed edge cases", sum(map(signed_edges, fixtures)))
    for high in (False,True):
        rng = Random(20261223071)
        stats = Counter()
        for fixture in fixtures:
            even.replay(CompactPlan(fixture,high), words, rng, stats)
        assert stats["positions"] == 7*2*7*32
        assert stats["output words"] == 11*stats["positions"]
        assert all(stats[name] for name in ("negative lift","positive lift","missing beta",
                                            "corrupt weight","omitted residual"))
        print("High" if high else "Packed", dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
