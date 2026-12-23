"""Move the two-way octet carry's input weights into per-field digit scales."""

from collections import Counter
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction as F
from math import prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz

import gfn_discovery_scale_bridge as cost
from gfn_aligned_carry import paired
from gfn_aligned_octet_axes import POOL, grid
from gfn_discovery_direct_gain import (
    BLOCK, FIXED, GUARD, HIGH, LOW, N, Plan, R, SHIFT, T, TABLE, center, mont,
    nearest, shift, square, value,
)
from gfn_dither import dot
from gfn_five_sources import _replace
from gfn_inverse_scale import fourth_root


def nonsquare(q):
    return next(i for i in range(2, q) if pow(i, (q-1)//2, q) == q-1)


def choice(target, q):
    """Return k and the smaller square root of target/k modulo q."""
    k = 1 if pow(target, (q-1)//2, q) == 1 else nonsquare(q)
    root = int(fmpz(target*pow(k, -1, q) % q).sqrtmod(q))
    assert k*root**2 % q == target and root
    return k, min(root, q-root)


def join_limit(q):
    return (12 if 5*q >= R else 15)*q//8


def word_limit(q):
    x = join_limit(q)
    return max(x-q, (q*R+x*q)//(2*R))


class ShortPlan:
    """scale multiplies the ordinary signed digit. Rows include all factors."""

    def __init__(self, s, a, *, raw=False, two_roots=False):
        original = Plan(s, a)
        self.s, self.a, self.radix, self.raw = s, a, original.radix, raw
        self.primes, self.variable = original.primes, original.variable
        self.recip, self.whole, self.frac = original.recip, original.whole, original.frac
        self.mask = (not raw,)*3 + (False,)*3
        self.two_roots = two_roots
        self.scale, self.factors, self.roots = [], [], []
        for i, q in enumerate(self.primes):
            # The original recovery divides the inverse weight by R.
            target = original.inputs[i]*pow(R, -5, q) % q
            if two_roots:
                k, scale = 1, pow(R, -2, q)
            else:
                k, scale = choice(target, q)
            self.factors.append(k)
            self.scale.append(scale)
            weight = target*pow(k*scale**2, -1, q) % q
            psi = fourth_root(q)
            assert two_roots or weight == 1
            self.roots.append((center(weight, q), center(psi*weight, q)))
        self.parts = [k*d for k, d in zip(self.factors[:5], original.parts, strict=True)]
        self.cofactors = [k*d for k, d in zip(self.factors[5:], original.cofactors, strict=True)]
        self.rows, self.hi, self.lo = [], [], []
        for m, q in zip(self.cofactors, FIXED, strict=True):
            self.rows.append([center(R**2*d*pow(s*m, -1, q), q) for d in self.parts])
            weight = nearest(a*m*BLOCK**2, self.radix)
            upper = nearest(weight, BLOCK)
            self.hi.append(upper)
            self.lo.append(weight-upper*BLOCK)
        self.outputs = []
        for i, (scale, q) in enumerate(zip(self.scale, self.primes, strict=True)):
            weights = ([a*d for d in self.cofactors]+[a*T, 1] if i < 5
                       else [a*self.cofactors[i-5], -self.radix, 1])
            self.outputs.append([center(w*R*scale, q) for w in weights])

    def inverse(self, coefficients, rng, counts):
        """Synthesize the two final operands from exact convolution residues."""
        half = len(coefficients)//2
        rows = [[] for _ in coefficients]
        for j, q in enumerate(self.primes):
            weight = (N//8)*self.scale[j]**2*pow(R, -1, q) % q
            psi = fourth_root(q)
            first, second = self.roots[j]
            denominator = self.parts[j] if j < 5 else self.s*self.cofactors[j-5]
            target = 1 if j < 5 else R
            radius = (2 if 5*q >= R else 5)*q//8
            for i in range(half):
                total = coefficients[i]*weight % q
                # psi^(-1) = -psi. The oriented difference is b-a.
                delta = -psi*coefficients[i+half]*weight % q
                a = (total-delta)*((q+1)//2) % q
                b = (total+delta)*((q+1)//2) % q
                ra, rb = (radius, q//4) if rng.getrandbits(1) else (q//4, radius)
                a, b = representative(a, q, ra, rng), representative(b, q, rb, rng)
                x, y = a+b-q, b-a
                assert max(abs(x), abs(y)) <= join_limit(q)
                low = product(x, first, q) if self.two_roots else correct(x, q)
                high = product(y, second, q)
                for at, w in ((i, low), (i+half, high)):
                    assert abs(w) <= word_limit(q)
                    c = coefficients[at]
                    assert (w*denominator-c*target) % q == 0
                    rows[at].append(w)
                    counts["words"] += 1
                    counts["missing k"] += (w*(denominator//self.factors[j])-c*target) % q != 0
                    counts["missing R"] += j >= 5 and (w*denominator-c) % q != 0
                counts["reversed"] += (high*denominator+coefficients[i+half]*target) % q != 0
                counts["wide sum"] += a+b >= R//2
        return rows

    def step(self, coefficients, draws, rng, counts):
        assert max(map(abs, coefficients)) < GUARD*self.s*T
        words = self.inverse(coefficients, rng, counts)
        remainders, residue, columns, sent = [], [], [], []
        for c, row in zip(coefficients, words, strict=True):
            u = row[:5]
            r = dot(self.parts, u)
            assert (c-r) % self.s == 0
            p = [mont(paired(u[:4], w[:4])+u[4]*w[4], q)
                 for w, q in zip(self.rows, FIXED, strict=True)]
            transfer = [x-z for x, z in zip(row[5:], p, strict=True)]
            assert max(map(abs, transfer)) < R//2
            remainders.append((c-r)//self.s)
            residue.append(r)
            columns.append(p)
            sent.append(transfer)
        lifted = []
        for i, old in enumerate(shift(remainders)):
            d = SHIFT*residue[i]+old
            v = []
            for j, q in enumerate(FIXED):
                delta = sent[i-1][j] if i else -sent[-1][j]
                t = mont(columns[i][j]*center(self.radix, q)+delta, q)
                v.append(correct(t, q) if self.mask[j] else t)
            top, low = paired(v, self.hi), paired(v, self.lo)
            level = -nearest((top >> 24)*self.recip, BLOCK**2)
            assert abs(level) <= 31 and dot(v, self.cofactors)+level*T == d
            correction = top+((low+(draws[i] << 32)) >> 24)+level*self.frac
            h = level*self.whole+(correction >> 24)
            assert abs(h) <= 10_034_966
            exact = level*self.whole*BLOCK**2+top*BLOCK+low+level*self.frac*BLOCK
            assert abs(exact*self.radix-self.a*d*BLOCK**2)*TABLE < 4*self.radix*BLOCK**2
            counts["peak lift"] = max(abs(level), counts["peak lift"])
            counts["nonzero wrap"] += i == 0 and old != 0
            lifted.append((d, v, level, h))
        out, image = [], []
        for i, (d, v, level, h) in enumerate(lifted):
            prev = lifted[i-1][3] if i else -lifted[-1][3]
            e = self.a*d-self.radix*h+prev
            assert abs(e) <= self.radix
            digits = []
            for j, (q, row) in enumerate(zip(self.primes, self.outputs, strict=True)):
                num = (paired(v+[level, prev], row) if j < 5 else
                       v[j-5]*row[0]+paired([h, prev], row[1:]))
                word = mont(num, q)
                assert (word-e*self.scale[j]) % q == 0
                assert 16*abs(word) < (17 if self.raw and j < 5 else 16)*q
                counts["wrong output scale"] += (word*R**2-e) % q != 0
                counts["oversized outputs"] += abs(word) >= q
                digits.append(word)
            out.append(e)
            image.append(digits)
        return out, image


def representative(x, q, radius, rng):
    """Choose the other representative if it lies in [-radius,q+radius]."""
    if rng.getrandbits(1):
        if x <= radius:
            return x+q
        if x >= q-radius:
            return x-q
    return x


def correct(x, q):
    if x > q//2:
        return x-q
    if x < -(q//2):
        return x+q
    return x


def product(x, w, q):
    quotient = nearest(R*w, q)
    assert abs(quotient) < R//2 and abs(x*quotient)+R//2 < 1 << 63
    return x*w-q*nearest(x*quotient, R)


def shifted_bounds(primes):
    """At each shift discontinuity test the adjacent integers in the envelope."""
    width = 1 << 30
    worst = []
    checks = 0
    for q in primes:
        limit = join_limit(q)
        endpoints = {-limit, limit}
        for k in range(-2, 2):
            cut = k*width+width//2
            endpoints.update(x for x in (cut-1, cut) if abs(x) <= limit)
        for x in endpoints:
            k = ((x >> 29)+1) >> 1
            assert k == nearest(x, width)
            z = abs(x-k*q)
            assert z <= word_limit(q)
            worst.append((z, q, x, z-word_limit(q)))
        checks += len(endpoints)
    print("Shift endpoints, peak and tight example", checks, max(worst),
          max(item for item in worst if item[-1] == 0))


def intervals():
    axes = [[tuple(POOL[j] for j in row[1]) for row in axis]
            for axis in grid(1, 3350, 5300, 117*10**25)]
    variable = {q for axis in axes for row in axis for q in row}
    assert len(variable) == 115 and variable.isdisjoint(FIXED)
    nr = {q: nonsquare(q) for q in variable.union(FIXED)}
    assert max(nr.values()) == 29
    print("Nonresidues", sorted(Counter(nr.values()).items()), [nr[t] for t in FIXED])
    shifted_bounds(nr)
    for q in nr:
        assert 7*q < 2*R and join_limit(q) < R//2
        assert word_limit(q)+max(FIXED)//2 < R//2
        # Raw input plus the first two biased layers before the full fold.
        r = F(5, 4) if 5*q >= R else F(13, 8)
        assert F(25, 16)*q < R//2 and F(25, 16) < r+1
        for x in (join_limit(q), -join_limit(q)):
            assert abs(correct(x, q)) <= word_limit(q)
            for w in (1, q//2, -q//2+1, center(fourth_root(q), q)):
                assert abs(product(x, w, q)) <= word_limit(q)
    u = max(map(word_limit, variable))
    v = []
    for q in FIXED:
        numerator = 5*u*(q//2)
        p = (numerator+q*(R//2))//R
        sent = p+word_limit(q)
        raw = p*(q//2)+sent
        assert max(numerator, raw) < 1 << 63 and sent < R//2
        v.append((raw+q*(R//2))//R)
        assert v[-1]+q//2 < R//2
        print("q, p, transfer, v", q, p, sent, v[-1])
    sizes = {q: F(nr[q]*word_limit(q), q) for q in variable}
    bound = sum(max(sum(sizes[q] for q in row) for row in axis) for axis in axes)
    guard = GUARD+bound*F(1+SHIFT*HIGH, T)
    mu = F(3*T, SHIFT*LOW)
    minimum = 10953*SHIFT
    assert minimum*SHIFT*HIGH <= T
    h = int(mu*guard)+2
    assert h <= 10_034_966
    print("u, r/S, guard, h", u, float(bound), float(guard), h)
    for count in (0, 2, 3):
        words = [q//2 if j < count else v[j] for j, q in enumerate(FIXED)]
        mass = sum(words)
        y = sum(F(nr[q]*w, q) for q, w in zip(FIXED, words, strict=True))
        level = int(y+guard)
        assert level <= 31
        proj = 1+F(mass, 2*BLOCK)+F(mass, 2*BLOCK**2)
        top = mu*y+proj
        lift_error = proj/minimum+top/(2*BLOCK**2)
        error = F(mass, 2*BLOCK**2)+F(level, 2*BLOCK)+mu/(SHIFT*LOW-1)
        assert guard+lift_error < F(1, 2) and error < F(4, TABLE)
        assert max(top, F(BLOCK**2, minimum)+1, level*(mu+1)+h) < R//2
        assert mu*BLOCK*max(nr.values())/min(FIXED)+1+max(v) < R//2
        assert (mass//2+BLOCK)*BLOCK < 1 << 63
        assert top*(F(BLOCK**2, minimum)+1)+BLOCK**2//2 < 1 << 63
        assert top*BLOCK+mass//2+BLOCK+level*(BLOCK//2) < 1 << 63
        output = mass+level+2*h
        assert (output < R) == (count == 3)
        assert 8*output < 9*R and max(v)+2*h < R
        print("Centers, y, level, emission mass, lift error, final error", count,
              float(y), level, output, float(lift_error), float(error))
    return [prod(axes[0][i]+axes[1][j]) for i, j in ((1428, 1890), (2660, 1809), (454, 310))]


def bridge(plan, image, digits, rng, counts):
    adapter = cost.Adapter(plan)
    boundary = adapter.boundary
    boundary.scale = plan.scale
    # Every scale can be fused with an existing constant before the run.
    for i, (q, z) in enumerate(zip(plan.primes, plan.scale, strict=True)):
        if i < 5:
            boundary.factors[i] = center(pow(z*(plan.s//q), -1, q), q)
        elif i == 5:
            boundary.correction[-1] = center(pow(z*plan.s, -1, q), q)
        adapter.import_rows[i] = [center(x*z*R**2, q) for x in adapter.import_rows[i]]
    boundary.adjustment = {
        (h, v): [center((v-plan.radix*h)*z, q)
                 for z, q in zip(plan.scale, plan.primes, strict=True)]
        for h, v in boundary.adjustment
    }

    def narrow(row):
        for i, (w, q) in enumerate(zip(row, plan.primes, strict=True)):
            if 16*abs(w) >= (17 if plan.raw and i < 5 else 16)*q:
                raise ValueError("untrusted word outside the input envelope")
        return [correct(w, q) if abs(w) >= q else w
                for w, q in zip(row, plan.primes, strict=True)]

    def conventional(words):
        return [[center(x*pow(R**2*z, -1, q), q)
                 for x, z, q in zip(row, plan.scale, plan.primes, strict=True)] for row in words]

    compact = [narrow(row) for row in image]
    ordinary = adapter.export(compact)
    before, _ = adapter.check(conventional(compact), ordinary, True, length=len(compact))
    assert before == digits
    restored = adapter.restore(ordinary)
    after, _ = adapter.check(conventional(restored), ordinary, False, length=len(compact))
    assert value(after, plan.radix) == value(digits, plan.radix)
    carries = [boundary.outgoing(boundary.lift(row), 8*rng.randrange(8192)+4, counts)
               for row in restored]
    fresh = [boundary.refresh(row, h, prev) for row, h, prev in
             zip(restored, carries, shift(carries), strict=True)]
    recovered = [adapter.compact.digit(row) for row in conventional(fresh)]
    assert value(recovered, plan.radix) == value(after, plan.radix)
    counts["bridges"] += 1
    return recovered


def oversized(plan):
    """Inject both extreme representatives even if short random carries miss them."""
    digits, image = [], []
    for j, q in enumerate(plan.variable):
        for sign in (-1, 1):
            edge = sign*(17*q//16)
            digit = center(edge*pow(plan.scale[j], -1, q), q)
            row = [center(z*digit, p) for z, p in zip(plan.scale, plan.primes, strict=True)]
            row[j] = edge
            digits.append(digit)
            image.append(row)
    bridge(plan, image, digits, Random(20261221361), Counter())
    image[0][0] += plan.variable[0]*3
    try:
        bridge(plan, image, digits, Random(20261221361), Counter())
    except ValueError:
        return len(digits)
    raise AssertionError("undetected out-of-range input")


def physical(folder):
    """Run the generated octet under UBSan, using the two extreme input signs."""
    import gfn_aligned_octet_shift as layout

    plan = ShortPlan(HIGH, 1, raw=True)
    group = (4, 10)
    primes = [plan.primes[j] for j in group]
    assert 5*primes[0] < R and plan.factors[10] == 29
    roots = [plan.scale[j] for j in group]
    expected = [pow(plan.parts[4], -1, primes[0]),
                R*pow(plan.s*plan.cofactors[5], -1, primes[1]) % primes[1]]
    code = _replace(layout.source(False), "Last ? oriented::reduce(sum,q)",
                    "Last ? oriented::center(sum,q)")
    code = _replace(code, "template<bool Last>\nPAIR_INLINE void join", """
static int64_t peak_sum, peak_delta, wide;
template<bool Last>
PAIR_INLINE void join""")
    code = _replace(code, "    a = swap ? weighted : plain;", """
    if constexpr (Last) {
        const int64_t limit = (5LL*q >= (1LL<<32) ? 12LL : 15LL)*q/8;
        assert(std::abs(int64_t(sum)) <= limit && std::abs(int64_t(delta)) <= limit);
        wide += int64_t(a)+b >= (1LL<<31);
        peak_sum = std::max(peak_sum, std::abs(int64_t(sum)));
        peak_delta = std::max(peak_delta, std::abs(int64_t(delta)));
    }
    a = swap ? weighted : plain;""")
    host = layout.vector.host_source(layout.octet.host_source()).split("#ifdef DITHER_COMBINED")[0]
    body = _replace(layout.HOST, "ACTIVE", "{"+",".join(map(str, primes))+"}")
    body = _replace(body, "CHECK_SHIFT", f"""
        const W sigma = q=={primes[0]}u ? {roots[0]}u : {roots[1]}u;
        const W scale = q=={primes[0]}u ? {expected[0]}u : {expected[1]}u;
        const W inv = dither_ntt::detail::power(U(sigma),q-2,q);
        detail::peak_sum = detail::peak_delta = detail::wide = 0;""")
    body = _replace(body, "const W delta[] = {3,11,29};", """
        const W cap = q/16;
        const W delta[] = {(cap*inv+q-geometric[0])%q,
                           ((q-cap)*inv+q-geometric[17])%q,29};""")
    body = _replace(body, "for (U& item : data) if (rng()&1) item -= q;", """
        int excess = 0;
        for (U& item : data) {
            item = U(item*sigma%q);
            if (item<=cap) item += q;
            else if (item>=q-cap) item -= 2u*q;
            else if (rng()&1) item -= q;
            excess += std::abs(int64_t(S(item)))>=q;
        }
        assert(S(data[0])==S(q+cap) && S(data[17])==-S(q+cap));""")
    body = _replace(body, "const W scale = W(length)*dither_ntt::detail::power(U((W(1)<<32)%q),q-2,q)%q;",
                    "int64_t peak = 0;")
    body = _replace(body, "coefficient += at<0 ? -value : value;",
                    "coefficient += (at<0 ? -value : value)%int64_t(q);")
    body = _replace(body, "coefficient += index<size ? v : -v;",
                    "coefficient += (index<size ? v : -v)%int64_t(q);")
    body = _replace(body, "assert(-S(q)<=out && out<=S(q));", f"""
            peak = std::max(peak, std::abs(int64_t(out)));
            assert(peak <= (q=={primes[0]}u ? {word_limit(primes[0])}LL : {word_limit(primes[1])}LL));""")
    body = _replace(body, "assert(bad_scale>0);", """
        assert(bad_scale>0 && excess>0);
        std::cout << "oversized inputs, peak sum, delta, output, wide sums " << excess << " "
                  << detail::peak_sum << " " << detail::peak_delta << " " << peak << " "
                  << detail::wide << std::endl;""")
    (folder/layout.rounded.ARITHMETIC).write_text(layout.arithmetic(plan.primes))
    (folder/layout.rounded.LAYOUT).write_text(code)
    src = folder/"check.cpp"
    src.write_text("#include <cassert>\n#include <algorithm>\n#include <cstdlib>\n"+host+body)
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-I", layout.rounded.ROOT, src, "-o", folder/"check"], check=True, timeout=30)
    run([folder/"check"], check=True, timeout=30)


def replay(s, raw, two_roots, rng, counts):
    plans = {a: ShortPlan(s, a, raw=raw, two_roots=two_roots) for a in (1, 3)}
    control = {a: Plan(s, a, raw=True) for a in (1, 3)}
    b = SHIFT*s
    limit = int(GUARD*s*T)

    def compare(a, coefficients, draws):
        digits, image = plans[a].step(coefficients, draws, rng, counts)
        reference = control[a].step(coefficients, draws, rng, Counter())
        assert value(reference, b) == value(digits, b)
        counts["coordinates"] += len(coefficients)
        return digits, image

    for a in plans:
        coefficients = [limit, -limit, 0, 1, -1]+[rng.randint(-limit, limit) for _ in range(27)]
        compare(a, coefficients, [4, 65532]*16)
    for n in (8, 32):
        modulus = b**n+1
        for digits in ([0]*(n-1)+[s], [b//2]*n, [rng.randint(-b, b) for _ in range(n)]):
            expected = SHIFT*value(digits, b) % modulus
            for i, a in enumerate((1, 3)*4):
                digits, image = compare(a, square(digits), [8*rng.randrange(8192)+4 for _ in digits])
                expected = a*expected**2 % modulus
                assert SHIFT*value(digits, b) % modulus == expected
                if i in (2, 5):
                    digits = bridge(plans[a], image, digits, rng, counts)
                counts["steps"] += 1


def prices():
    """Source-product sensitivity, applied only to internal updates."""
    grid_count = int((D(2)**(cost.DEPTH-44)).to_integral_value(rounding=ROUND_CEILING))
    late = (grid_count-(1 << 26))*cost.FEE/cost.YEAR
    moment = cost.fourth_ceiling(cost.LIVE)
    mixed, overhead, retry, fixed = cost.proof_cost(LOW, HIGH, D("18.919517"))
    _, m, p = cost.V_RATES
    for density, jobs, budget in ((D(1), 1_600_003, D("112524.879600")),
                                  (D(".99"), 1_616_167, D("113642.206628"))):
        probability = (44+D(grid_count).ln()/D(2).ln())*cost.PROBABILITY*density
        score, starts, _ = cost.supply_score(jobs, probability, moment)
        plain = jobs*cost.PLAIN+D("1.05")*starts*cost.carry.SPAN
        phase = (m*mixed*jobs+p*plain)/(1000*cost.YEAR)
        internal = (m*mixed*jobs*32/33+p*plain*31/32)/(1000*cost.YEAR)
        # One second per primary for the changed plan is a sensitivity.
        other = (fixed+jobs*(overhead+1)+starts*retry+3*86400)/cost.YEAR+cost.EARLY
        print("Density, jobs, starts, score", density, jobs, starts, round(score, 13))
        for fraction in (D(".62"), D(1)):
            gross = other+phase+fraction*late
            for price, saved in ((D("963.5625"), 46), (D("1099.0625"), 61)):
                total = gross-internal*saved/price
                allowance = (budget-total)*price/internal
                print("Late, source cut %, years, saved %, speedup, extra source units",
                      fraction, round(100*saved/price, 7), round(total, 6),
                      round(100*(1-total/budget), 7), round(budget/total, 8), round(allowance, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    samples = intervals()
    assert samples[:2] == [LOW, HIGH]
    for raw, two_roots in ((False, True), (False, False), (True, False)):
        stats = Counter()
        generator = Random(20261221360)
        for sample in samples:
            replay(sample, raw, two_roots, generator, stats)
        assert stats["steps"] == 144 and stats["bridges"] == 36
        assert min(stats[k] for k in ("missing R", "reversed", "wide sum", "nonzero wrap"))
        if not two_roots:
            assert stats["missing k"] and stats["wrong output scale"]
        print("Raw, two roots", raw, two_roots, dict(stats))
    print("Synthetic oversized inputs", sum(oversized(ShortPlan(s, 1, raw=True)) for s in samples))
    with localcontext() as context:
        context.prec = 60
        prices()
    with TemporaryDirectory() as tmp:
        physical(Path(tmp))
