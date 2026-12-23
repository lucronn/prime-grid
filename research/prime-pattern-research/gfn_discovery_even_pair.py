"""Even bases on both sides of K's five-by-six parity carry."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from math import prod
from operator import xor
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from flint import fmpz

import gfn_discovery_parity_kernel as parity
from gfn_discovery_float_carry_work import (
    CASES, branch, compile_probe, parse, pressure, prices, probe_source,
)
from gfn_discovery_parity_check import (
    BLOCK, CELLS, GUARD, HIGH, LIMIT, LOW, N, Plan, R, RATIO, center, dot,
    mont, nearest, nonsquare, output_limit, paired, recover, shift, square, value,
)
from gfn_discovery_parity_grid import PRIMES, VARIABLE
from gfn_five_sources import _replace


class EvenPlan(Plan):
    """Keep the original matrix and use even representatives of r and raw."""

    def __init__(self, original):
        assert tuple(original.fixed) == PRIMES[:6]
        assert all(w % 2 for w in original.parts+original.cofactors)
        self.s, self.t = original.s, original.t
        self.d, self.radix = original.d, original.radix
        self.fixed = list(original.fixed)
        self.parts = [2*x for x in original.parts]
        self.cofactors = [2*x for x in original.cofactors]
        self.fields = []
        for q, base, target, scale in original.fields:
            assert q % 8 == 1
            root = int(fmpz((q+1)//2).sqrtmod(q))
            adjusted = scale*root % q
            adjusted = min(adjusted, q-adjusted)
            assert adjusted and ((N//8)*adjusted**2*2*base-R*target) % q == 0
            assert ((N//8)*scale**2*2*base-R*target) % q != 0
            self.fields.append((q, 2*base, target, adjusted))
        self.matrix = [[center(R**2*x*pow(self.s*y, -1, q), q) for x in self.parts]
                       for q, y in zip(self.fixed, self.cofactors, strict=True)]
        assert self.matrix == original.matrix

    def transport(self, row, bit, stats):
        u = row[:5]
        r = dot(u, self.parts)
        p = [mont(paired(u[:4], w[:4])+u[4]*w[4], q)
             for q, w in zip(self.fixed, self.matrix, strict=True)]
        sent = [x-y for x, y in zip(row[5:], p, strict=True)]
        # The oracle passes the square coefficient's bit separately. The
        # kernel obtains this bit directly from the input parity map.
        return r, p, sent, bit

    def project(self, data, coefficients, draws, a, stats):
        c, t = self.radix, self.t
        weights = [nearest(a*x*BLOCK**2, c) for x in self.cofactors]
        hi = [nearest(w, BLOCK) for w in weights]
        lo = [w-h*BLOCK for w, h in zip(weights, hi, strict=True)]
        reciprocal = nearest(BLOCK**2*c, a*t)
        whole = nearest(a*t, c)
        frac = nearest((a*t-whole*c)*BLOCK, c)
        quotients = []
        for x, (r, _, _, bit) in zip(coefficients, data, strict=True):
            quotient, remainder = divmod(x-r, self.s)
            assert remainder == 0 and r % 2 == 0 and quotient % 2 == bit
            quotients.append(quotient)

        outputs = []
        for i, previous in enumerate(shift(quotients)):
            r, p, _, _ = data[i]
            _, _, incoming, beta = data[i-1]
            if i == 0:
                incoming = [-w for w in incoming]
            v = [mont(x*center(c, q)+y, q)
                 for x, y, q in zip(p, incoming, self.fixed, strict=True)]
            top, low = paired(v, hi), paired(v, lo)
            z = ((top >> 24)*reciprocal) >> 48
            level = -z-((z ^ beta) & 1)
            raw = dot(v, self.cofactors)
            exact = self.d*r+previous
            assert abs(level) <= 25 and raw+level*t == exact
            assert beta == level % 2 == exact % 2
            stats["stale incoming bit"] += (incoming[0] ^ beta) & 1
            stats["stale raw parity"] += reduce(xor, v) & 1
            remainder = top+((low+(draws[i] << 32)) >> 24)+level*frac
            h = level*whole+(remainder >> 24)
            projected = top*BLOCK+low+level*(whole*BLOCK+frac)*BLOCK
            assert abs(projected*c-a*exact*BLOCK**2)*65536 < 4*c*BLOCK**2
            assert h == (projected+(draws[i] << 32)) >> 48 and abs(h) <= 10_801_059
            outputs.append((exact, v, level, h, beta))
        return outputs


def even_plan(p):
    return EvenPlan(p)


def carry():
    """Retain K's public entry points and six shared words per coordinate."""
    source = _replace(parity.carry(), "S p[6], sent[6];", "S p[6], sent[6], beta;")
    start = source.index("    // Off-diagonal terms")
    stop = source.index("    return result;", start)
    source = source[:start]+"""    // D_i has the parity of the preceding square coefficient.
    result.beta = (index&1)&(parity[index/2]^parity[index/2+(1u<<20)]);
"""+source[stop:]
    source = _replace(source, "z^previous[0]^v[0]^v[1]^v[2]^v[3]^v[4]^v[5]", "z^x.beta")
    return _replace(source, "v[7] = previous[0]&1;", "v[7] = level&1;")


def bounds():
    """Repeat K's signed-word and fixed-point bounds over the full field pool."""
    fixed = PRIMES[:6]
    t = prod(fixed)
    minimum = (LOW-1)//prod(sorted(VARIABLE)[-5:])+1
    assert minimum == 344 and t//(RATIO*LOW) == 663
    words = {q: output_limit(q) for q in PRIMES}
    factors = {q: 2*nonsquare(q) for q in PRIMES}
    assert all(q % 8 == 1 and words[q] < q for q in PRIMES)
    u = max(words[q] for q in VARIABLE)
    v = []
    for q in fixed:
        first = 5*u*(q//2)
        p = (first+LIMIT*q)//R
        sent = p+words[q]
        second = p*(q//2)+sent
        assert max(first, second) < 2**63 and sent < LIMIT
        v.append((second+LIMIT*q)//R)

    # |r|/S and |raw|/T double when both sets of cofactors double.
    radius = sum(sorted(F(factors[q]*words[q], q) for q in VARIABLE)[-5:])
    lift = GUARD+radius*F(HIGH+1, t)
    mu, mu_min = F(3*t, LOW), minimum*RATIO
    mass = sum(v)
    y = sum(F(factors[q]*x, q) for q, x in zip(fixed, v, strict=True))
    level, h = int(y+lift), int(mu*lift)+2
    error = 1+F(mass, 2*BLOCK)+F(mass, 2*BLOCK**2)
    top = mu*y+error
    lift_error = error/mu_min+top/(2*BLOCK**2)
    final_error = F(mass, 2*BLOCK**2)+F(level, 2*BLOCK)+mu/(LOW-1)
    assert lift+lift_error < 1 and final_error < F(4, 65536)
    assert (level, h) == (25, 10_801_059)
    reciprocal = F(BLOCK**2, mu_min)+1
    hi = mu*BLOCK*max(factors.values())/min(fixed)+1
    assert max(u, *v)+max(max(fixed)//2, hi, BLOCK//2) < LIMIT
    assert max(top, reciprocal, level*(mu+1)+h) < LIMIT
    assert (mass//2+BLOCK)*BLOCK < 2**63
    assert top*reciprocal < 2**63
    assert top*BLOCK+mass//2+BLOCK+level*(BLOCK//2) < 2**63
    assert mass+level+2*h < R
    print("Lift including error, projection error, level, h, emission mass",
          float(lift+lift_error), float(final_error), level, h, mass+level+2*h)
    return words


def replay(p, words, rng, stats):
    """Guard corners followed by connected, signed negacyclic squares."""
    n = 32
    modulus = p.radix**n+1
    bound = int(GUARD*p.s*p.t)
    for first in (1, 3):
        # Only even coordinates can have an odd coefficient in a square.
        coeffs = [bound, 0, -bound, 0, bound-1, 2, 1-bound, -2]
        coeffs += [rng.randint(-bound, bound) for _ in range(n-len(coeffs))]
        for i in range(1, n, 2):
            coeffs[i] -= coeffs[i] & 1
        bits = [x & 1 for x in coeffs[::2]]+[0]*(n//2)
        inverse = [[center(x*target*pow(base, -1, q), q)
                    for q, base, target, _ in p.fields] for x in coeffs]
        draws = [4, 65532]+[rng.randrange(8192)*8+4 for _ in range(n-2)]
        for step, a in enumerate((first, 1, 3, 3, 1, 3, 1)):
            if step:
                coeffs = square(digits)
                inverse = recover(coeffs, image, p.fields, words, rng, stats)
                stats["true squares"] += 1
            assert max(map(abs, coeffs)) <= bound
            data = [p.transport(row, x & 1, stats)
                    for row, x in zip(inverse, coeffs, strict=True)]
            outputs = p.project(data, coeffs, draws, a, stats)
            for i, (_, _, level, _, beta) in enumerate(outputs):
                direct = (i & 1) & (bits[i//2] ^ bits[i//2+n//2])
                assert direct == beta == (level & 1)
            digits, bits, image = p.emit(outputs, a, stats)
            assert (value(digits, p.radix)-a*p.d*value(coeffs, p.radix)) % modulus == 0
            stats["positions"] += n


def even_prices(body, ops):
    """Charge both seed paths, the sole sign change and the short final tile."""
    code, pos = parse(body, ops)
    jumps = [dest for dest in map(branch, code) if dest is not None]
    assert jumps == [2, 1, 6, 5, 6, 8, 7] and list(pos) == [2, 5, 1, 6, 7, 8]
    assert branch(code[pos[2]-2]) == 2 and branch(code[pos[2]-1]) == 1
    assert any(x.startswith("setp.lt.u32") and x.endswith(", 32") for x in code[:pos[2]])
    assert code[pos[6]].startswith("barrier.sync 2, 512")
    assert code[pos[8]:] == ["ret"] and branch(code[pos[8]-1]) == 7
    assert branch(code[pos[8]-2]) == 8 and code[pos[8]-2].startswith("@")
    sign, = [i for i, line in enumerate(code) if branch(line) == 5]
    negations = code[sign+1:pos[5]]
    assert len(negations) == 7 and all(x.startswith("neg.s32") for x in negations)
    loop = code[pos[7]:pos[8]]
    assert any(x.startswith("setp.eq.b32") and x.endswith(", 128") for x in loop)
    counts = Counter(x.split()[1 if x.startswith("@") else 0] for x in loop)
    assert counts["ld.global.b8"] == 2 and counts["st.global.b8"] == 1
    assert counts["bar.warp.sync"] == counts["shfl.sync.idx.b32"] == 1
    assert counts["ld.shared.v4.b32"] == counts["st.shared.v4.b32"] == 1
    assert counts["ld.shared.v2.b32"] == counts["st.shared.v2.b32"] == 1
    setup = pos[7]-pos[6]+1  # include the final ret
    idle = pos[2]+pos[6]-pos[1]+setup
    seed = pos[1]-1+setup-len(negations)
    # Last iteration skips the unconditional back edge on each warp.
    overhead = 480*idle+32*seed+len(negations)-512
    return len(loop), overhead, pressure(code, pos), counts


def compare(folder, p):
    """Compile matched K probes with the same generated ring and Clang stubs."""
    control = {a: prices(body, ops, False)
               for a, body, ops in compile_probe(folder, p.d, False)}
    source = probe_source(folder, p.d, False)
    (folder/parity.kernel.CARRY).write_text(carry())
    (folder/parity.kernel.PLAN).write_text("".join(parity.parameters(p, a) for a in (1, 3)))
    for name, body, ops in parity.kernel_bodies(folder, source):
        a = int(name.split("ILi")[1][0])
        old, setup, live, before = control.pop(a)
        new, overhead, peak, after = even_prices(body, ops)
        products = ("mul.wide.s32", "mul.lo.s64", "mad.lo.s64")
        assert sum(before[k]-after[k] for k in products) == 0
        assert before["xor.b32"]-after["xor.b32"] == 13
        base = old*65536+setup
        trial = new*65536+overhead
        print(p.d, a, "PTX K/even loop, overhead, live, total and percent saved",
              old, new, setup, overhead, live, peak, base, trial, round(100*(base-trial)/base, 6))
    assert not control


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic and compiler checks")
    words = bounds()
    stats = Counter()
    rng = Random(20261222092)
    with TemporaryDirectory() as tmp:
        for d, indices in (CASES | CELLS).items():
            pool = VARIABLE if d in CASES else VARIABLE[::-1]
            p = even_plan(Plan([pool[i] for i in indices], list(PRIMES[:6]), d, stats))
            replay(p, words, rng, stats)
            if d in CASES:
                compare(Path(tmp), p)
        assert stats["positions"] == 3136 and stats["true squares"] == 84
        assert stats["inverse words"] == 29568 and min(stats.values()) > 0
        print("Integer check", dict(stats))
        data = parity.sources(even_plan(parity.plan()))
        data[parity.kernel.CARRY] = carry()
        parity.compile_paths(Path(tmp), data, True)
