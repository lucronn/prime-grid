"""Recover the parity lift by a signed 16- or 17-bit sum and a single residual dot."""

from collections import Counter
from fractions import Fraction as F
from math import prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from flint import fmpz

import gfn_discovery_even_pair as even
import gfn_discovery_parity_kernel as parity
from gfn_discovery_float_carry_work import (
    CASES, branch, compile_probe, parse, pressure, prices, probe_source,
)
from gfn_discovery_parity_check import (
    CELLS, GUARD, HIGH, LIMIT, LOW, N, Plan, R, center, dot, mont, nearest, nonsquare,
    paired, shift,
)
from gfn_discovery_parity_grid import PRIMES, VARIABLE
from gfn_dither_device import initializer, row


ALPHA_LIMIT = {15: 32_618, 16: 65_223}
FRACTION_BITS = {15: 32, 16: 31}


class OnePlan(even.EvenPlan):
    """Variable cofactors stay even. Each fixed q uses k*(q-1)/M times T/q."""

    def __init__(self, original, bits=16):
        super().__init__(original)
        assert bits in ALPHA_LIMIT
        self.bits = bits
        self.divisor = M = 1 << bits
        self.k = []
        self.cofactors = []
        for i, q in enumerate(self.fixed):
            k, rem = divmod(original.cofactors[i], self.t//q)
            assert rem == 0 and k in (1, nonsquare(q)) and (q-1) % (2*M) == 0
            self.k.append(k)
            f = k*((q-1)//M)*(self.t//q)
            self.cofactors.append(f)
            # (q-1)/M = -1/M in this field. Rescale the input before squaring.
            scale = original.fields[i+5][-1]*int(fmpz(q-M).sqrtmod(q)) % q
            assert scale and ((N//8)*scale**2*self.s*f-R**2) % q == 0
            self.fields[i+5] = q, self.s*f, R, min(scale, q-scale)
        self.matrix = [[center(R**2*x*pow(self.s*f, -1, q), q) for x in self.parts]
                       for q, f in zip(self.fixed, self.cofactors, strict=True)]

    def projection(self, a):
        denominator = self.divisor*self.radix
        precision = FRACTION_BITS[self.bits]
        w = nearest(a*self.t << precision, denominator)
        whole = nearest(w, 1 << precision)
        frac = w-(whole << precision)
        assert -LIMIT <= frac < LIMIT
        psi = [nearest((-a*k*(self.t//q)) << 48, denominator)
               for k, q in zip(self.k, self.fixed, strict=True)]
        return whole, frac, psi

    def output_weights(self, a, i):
        q, _, _, scale = self.fields[i]
        if i < 5:
            gain = a*pow(self.divisor, -1, q)
            factors = [-gain*k*(self.t//r) for k, r in zip(self.k, self.fixed, strict=True)]
            factors.extend([gain*self.t, 1])
        else:
            factors = [-self.radix, 1, a*self.cofactors[i-5]]
        return [center(f*R*scale, q) for f in factors]

    def project(self, data, coefficients, draws, a, stats):
        """Keep the full CRT level in the CPU oracle for an independent emission."""
        M = self.divisor
        whole, frac, psi = self.projection(a)
        precision = FRACTION_BITS[self.bits]
        quotients = []
        for x, (r, _, _, bit) in zip(coefficients, data, strict=True):
            quotient, rem = divmod(x-r, self.s)
            assert rem == 0 and r % 2 == 0 and quotient % 2 == bit
            quotients.append(quotient)

        outputs = []
        for i, previous in enumerate(shift(quotients)):
            r, p, _, _ = data[i]
            _, _, incoming, beta = data[i-1]
            if i == 0:
                incoming = [-w for w in incoming]
            v = [mont(x*center(self.radix, q)+y, q)
                 for x, y, q in zip(p, incoming, self.fixed, strict=True)]
            exact = self.d*r+previous
            total = dot(self.k, v)
            alpha = (total+M*beta+M) % (2*M)-M
            level, rem = divmod(alpha-total, M)
            assert rem == 0 and level % 2 == beta == exact % 2
            assert dot(v, self.cofactors)+level*self.t == exact
            residual = sum(k*w*(self.t//q) for k, w, q in zip(self.k, v, self.fixed, strict=True))
            assert abs(alpha) <= ALPHA_LIMIT[self.bits] and alpha*self.t-residual == M*exact
            stats["unsigned alpha"] += alpha < 0
            stats["missing beta"] += beta
            stats["alpha parity differs"] += (alpha ^ beta) & 1

            low = paired(v, psi)
            extra = (low+(draws[i] << 32)) >> (48-precision)
            h = alpha*whole+((alpha*frac+extra) >> precision)
            projected = (alpha*((whole << precision)+frac) << (48-precision))+low
            assert abs(projected*self.radix-(a*exact << 48))*65536 < (4*self.radix << 48)
            assert h == (projected+(draws[i] << 32)) >> 48 and abs(h) <= 10_801_059
            no_dot = alpha*whole+((alpha*frac+(draws[i] << (precision-16))) >> precision)
            stats["omitted dot"] += h != no_dot
            outputs.append((exact, v, level, h, beta))
        return outputs

    def emit(self, outputs, a, stats):
        """Compare the short alpha rows to full signed CRT, then use their words."""
        digits, bits, image = super().emit(outputs, a, stats)
        weights = [self.output_weights(a, j) for j in range(len(self.fields))]
        for i, (_, v, level, h, _) in enumerate(outputs):
            previous = outputs[i-1][3] if i else -outputs[-1][3]
            alpha = dot(v, self.k)+self.divisor*level
            for j, ((q, _, _, scale), w) in enumerate(zip(self.fields, weights, strict=True)):
                if j < 5:
                    num = paired(v+[alpha, previous], w)
                else:
                    num = paired([h, previous], w[:2])+v[j-5]*w[2]
                out = mont(num, q)
                assert abs(out) < q and (out-digits[i]*scale) % q == 0
                assert (out-image[j][i]) % q == 0
                if j >= 5:
                    assert out == image[j][i]
                stats["changed representatives"] += out != image[j][i]
                image[j][i] = out
        return digits, bits, image


def one_plan(p, bits=16):
    return OnePlan(p, bits)


def parameters(p, a):
    whole, frac, psi = p.projection(a)
    outputs = [row(p.output_weights(a, i), 8 if i < 5 else 2) for i in range(len(p.fields))]
    values = [initializer(q for q, *_ in p.fields), "{}", "{}", "true", "{}",
              initializer(center(p.radix, q) for q in p.fixed),
              initializer(row(w, 4) for w in p.matrix),
              row(p.k, 6), row(psi, 6), 0, whole, frac, initializer(outputs)]
    return f"""template<>
DIRECT_STEP constexpr Plan parameters<{a}>() {{
    return {initializer(values)};
}}
"""


def carry(bits=16):
    """Keep K's six transfers, the even-plan parity bit and all entry points."""
    assert bits in ALPHA_LIMIT
    precision = FRACTION_BITS[bits]
    source = even.carry()
    start = source.index("    const W top = paired")
    stop = source.index("    return result;", start)
    return source[:start]+f"""    // alpha = sum(k_j*v_j) + M*beta modulo 2M.
    U sum = U(x.beta)<<{bits};
    #pragma unroll
    for (int j=0; j<6; ++j) sum += U(v[j])*U(plan.hi.weight[j]);
    const S alpha = S(sum<<{31-bits})>>{31-bits};
    const W low = paired<6>(v,plan.lo,result.common);
    const I extra = I(low+(W(draw)<<32))>>{48-precision};
    result.h = S(U(alpha)*U(plan.whole)+U((I(alpha)*plan.frac+extra)>>{precision}));
    v[6] = alpha;
    v[7] = x.beta;
"""+source[stop:]


def bounds(bits=16):
    """The guard forces a unique lift in the signed interval [-M, M)."""
    M = 1 << bits
    precision = FRACTION_BITS[bits]
    words = even.bounds()
    fixed = PRIMES[:6]
    u = max(words[q] for q in VARIABLE)
    t = prod(fixed)
    v = []
    for q in fixed:
        first = (5*u*(q//2)+LIMIT*q)//R
        sent = first+words[q]
        v.append((first*(q//2)+sent+LIMIT*q)//R)
    radius = sum(sorted(F(2*nonsquare(q)*words[q], q) for q in VARIABLE)[-5:])
    lift = GUARD+radius*F(HIGH+1, t)
    # D/T = (alpha - sum_j k_j*v_j/q_j)/M. The actual alpha differs
    # from the small weighted sum by M times a lift with parity beta.
    tail = sum(F(nonsquare(q)*w, q) for q, w in zip(fixed, v, strict=True))
    alpha = int(M*lift+tail)
    assert alpha == ALPHA_LIMIT[bits] and alpha < M
    mass = sum(v)
    mu = F(3*t, LOW)
    h = int(mu*lift)+2
    weight = max(mu*nonsquare(q)*(1 << 48)/(M*q)+1 for q in fixed)
    error = F(mass, 1 << 49)+F(M, 1 << (precision+1))+mu/(LOW-1)
    assert error < F(4, 65536) and h == 10_801_059
    assert weight < 1 << 30 and max(v)+weight < LIMIT
    low = mass*weight+(1 << 48)
    assert low < 2**63 and M*(1 << (precision-1))+low/(1 << (48-precision)) < 2**63
    assert M*(mu/M+1)+h < LIMIT
    # Both the device's alpha and the oracle's longer level fit the
    # signed inputs and the final signed Montgomery numerators.
    level = 1+sum(nonsquare(q)*w for q, w in zip(fixed, v, strict=True))//M
    assert max(level, M, h, *v)+max(fixed)//2 < LIMIT
    assert mass+max(M, level)+2*h < R
    print("M, alpha, projection error, maximum weight, low bound, device mass",
          M, alpha, float(error), int(weight), int(low), mass+M+2*h)
    return words


def one_prices(body, ops):
    code, pos = parse(body, ops)
    jumps = [(i, pos[branch(line)]) for i, line in enumerate(code) if branch(line) is not None]
    (first, publish), (odd, skip), (sign, negated), (last, finish), (back, start) = jumps
    assert publish == skip and first < odd < sign < negated < publish < start < last
    assert code[publish].startswith("barrier.sync 2, 512")
    assert all(code[i].startswith("@") for i in (first, odd, sign, last))
    assert back == last+1 and finish == back+1 and code[finish:] == ["ret"]
    assert any(x.endswith(", 31") and x.startswith("setp.gt.u32") for x in code[:first])
    assert any(x.endswith(", 128") and x.startswith("setp.") for x in code[start:last])
    negations = code[sign+1:negated]
    assert len(negations) == 7 and all(x.startswith("neg.s32") for x in negations)
    loop = code[start:finish]
    counts = Counter(x.split()[1 if x.startswith("@") else 0] for x in loop)
    assert counts["ld.global.b8"] == 2 and counts["st.global.b8"] == 1
    assert counts["bar.warp.sync"] == counts["shfl.sync.idx.b32"] == 1
    assert counts["ld.shared.v4.b32"] == counts["st.shared.v4.b32"] == 1
    assert counts["ld.shared.v2.b32"] == counts["st.shared.v2.b32"] == 1
    # Every warp visits the initial branch and common prologue. The final
    # return replaces the last back edge. Only one seed row negates.
    common = first+1+start-publish
    seed = publish-first-1-len(negations)
    overhead = 512*common+32*seed+len(negations)
    return len(loop), overhead, pressure(code, pos), counts


def compare(folder, original):
    d = original.d
    control = {a: prices(body, ops, False) for a, body, ops in compile_probe(folder, d, False)}
    results = [control]
    source = probe_source(folder, d, False)
    for p, header, params, price in (
        (even.even_plan(original), even.carry(), parity.parameters, even.even_prices),
        (one_plan(original, 16), carry(16), parameters, one_prices),
        (one_plan(original, 15), carry(15), parameters, one_prices),
    ):
        (folder/parity.kernel.CARRY).write_text(header)
        (folder/parity.kernel.PLAN).write_text("".join(params(p, a) for a in (1, 3)))
        results.append({int(name.split("ILi")[1][0]): price(body, ops)
                        for name, body, ops in parity.kernel_bodies(folder, source)})
    for a in (1, 3):
        cases = [r[a] for r in results]
        products = ("mul.wide.s32", "mul.wide.u32", "mul.lo.s64", "mad.lo.s64")
        wide = [sum(counts[k] for k in products) for _, _, _, counts in cases]
        assert wide[0] == wide[1] == wide[2]+4 == wide[3]+4
        totals = [loop*65536+setup for loop, setup, _, _ in cases]
        print(d, a, "PTX K/pair/one16/one15 loop, overhead, live, products, total, saved vs K %",
              [c[:3] for c in cases], wide, totals,
              *(round(100*(totals[0]-t)/totals[0], 6) for t in totals[2:]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    with TemporaryDirectory() as tmp:
        for bits in (16, 15):
            words = bounds(bits)
            stats = Counter()
            rng = Random(20261222092)
            for d, indices in (CASES | CELLS).items():
                pool = VARIABLE if d in CASES else VARIABLE[::-1]
                original = Plan([pool[i] for i in indices], list(PRIMES[:6]), d, stats)
                even.replay(one_plan(original, bits), words, rng, stats)
                if bits == 16 and d in CASES:
                    compare(Path(tmp), original)
            assert stats["positions"] == 3136 and stats["true squares"] == 84
            assert stats["inverse words"] == 29568 and min(stats.values()) > 0
            print("Integer check", bits, dict(stats))
            original = parity.plan()
            p = one_plan(original, bits)
            data = parity.sources(original)
            data[parity.kernel.CARRY] = carry(bits)
            data[parity.kernel.PLAN] = "".join(parameters(p, a) for a in (1, 3))
            parity.compile_paths(Path(tmp), data, True)
