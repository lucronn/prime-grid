"""Use one small fixed residue to absorb the exact lift on packed emission."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from random import Random
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from gfn_discovery_float_carry import (
    CELLS, FIXED, GUARD, HIGH, LIMIT, LOW, OLD, Plan, R, RATIO, SMALL, T, VARIABLE, bounds,
    carry, center, nonsquare, square,
)
from gfn_discovery_float_carry_work import CASES, compile_probe, prices, probe_source
from gfn_discovery_float_chain import replay_prepared, seven_term_carry, stage as stage_chain
from gfn_discovery_float_native import HEADERS
from gfn_discovery_parity_kernel import kernel, kernel_bodies, parameters
from gfn_dither_device import row
from gfn_five_sources import _replace


def make_plan(d):
    if d in CASES:
        variable = [VARIABLE[i] for i in CASES[d]]
    else:
        variable = [VARIABLE[::-1][i] for i in CELLS[d]]
    p = Plan(variable, list(FIXED), d, Counter())
    assert p.s*OLD >= RATIO*p.radix**2
    return p


def folded_parameters(p, a):
    """Only the five variable rows change. Their last pair is now z, prev_h."""
    source = parameters(p, a)
    before = [a*f for f in p.cofactors]+[a*T, 1]
    after = [a*f for f in p.cofactors[:6]]+[a*(T//FIXED[-1]), 1]
    for q, _, _, scale in p.fields[:5]:
        old = row([center(f*R*scale, q) for f in before], 8)
        new = row([center(f*R*scale, q) for f in after], 8)
        source = _replace(source, old, new)
    return source


def folded_carry(p):
    k, rem = divmod(p.cofactors[-1], T//FIXED[-1])
    assert rem == 0 and k in (1, 5) and tuple(p.fixed) == FIXED
    source = _replace(seven_term_carry(),
                      "    const W common = x.common+W(I(x.terms[6])*x.terms[7]);",
                      f"""    const S last = x.terms[6], level = x.terms[7];
    // (T/q) * (k*last + q*level) = cofactor[6]*last + T*level.
    x.terms[6] = {k}*last + plan.q[11]*level;
    x.terms[7] = previous;
    const W common = x.common+W(I(x.terms[6])*previous);""")
    source = _replace(source, "paired<9>", "paired<8>")
    return _replace(source, "    const S correction[2] = {x.h,previous};",
                    """    x.terms[6] = last;
    x.terms[7] = level;
    const S correction[2] = {x.h,previous};""")


def write_headers(folder, p):
    (folder/kernel.CARRY).write_text(folded_carry(p))
    (folder/kernel.PLAN).write_text("".join(folded_parameters(p, a) for a in (1, 3)))


def stage(folder, d):
    """Stage the same isolated sm_75 probe with the shortened emission."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    source = probe_source(folder, d, True)
    write_headers(folder, make_plan(d))
    (folder/HEADERS[0]).write_bytes(Path(__file__).with_name(HEADERS[0]).read_bytes())
    (folder/"square.cu").write_text(source)


def emission_bounds(words):
    """Bound all legal scale choices, including the non-square k=5."""
    u = max(words[q] for q in VARIABLE)
    v = []
    for q in FIXED:
        first = (5*u*(q//2)+LIMIT*q)//R
        sent = first+words[q]
        v.append((first*(q//2)+sent+LIMIT*q)//R)
    radius = sum(sorted(Fraction(nonsquare(q)*words[q], q) for q in VARIABLE)[-5:])
    lift = (GUARD*OLD+radius*(HIGH+1))/T
    level = int(lift+sum(Fraction(nonsquare(q)*x, q) for q, x in zip(FIXED, v, strict=True)))
    h = int(Fraction(3*T, LOW)*lift)+2
    assert (level, h, nonsquare(FIXED[-1])) == (14, 10_800_829, 5)
    folded = 5*v[-1]+FIXED[-1]*level
    # All four paired products have signed-word operands. Intermediate
    # sums wrap unsigned. The final dot is below R*q/2, so |mont| < q.
    mass = sum(v[:-1])+folded+h
    operand = max(*v[:-1], folded, h)+max(VARIABLE)//2
    assert operand < LIMIT and mass < R
    assert mass*(max(VARIABLE)//2) < 2**63
    print("Worst folded term, operand and absolute emission mass", folded, operand, mass)
    return v+[level, h, h]


HOST = r"""
#include <cassert>
#include <iostream>
#include <gfn_discovery_direct_carry.cuh>
using namespace direct;

template<int A>
void send(Projection& x, S previous) {
    const S last = x.terms[6], level = x.terms[7];
    U out[12];
    emit<A>(x,previous,out,1);
    assert(x.terms[6]==last && x.terms[7]==level && x.terms[8]==previous);
    for (U word : out) std::cout << S(word) << ' ';
    std::cout << '\n';
}

template<int A>
void trial(int n) {
    if (n == 0) {
        Projection x{};
        S previous;
        for (int j=0; j<8; ++j) std::cin >> x.terms[j];
        std::cin >> x.h >> previous;
        for (int j=0; j<6; j+=2) x.common += W(I(x.terms[j])*x.terms[j+1]);
        send<A>(x,previous);
        return;
    }
    assert(n == 32);
    First x[32];
    Projection y[32];
    U draw[32];
    for (int i=0; i<n; ++i) {
        U words[12];
        std::cin >> draw[i];
        for (U& word : words) {
            S input;
            std::cin >> input;
            word = U(input);
        }
        x[i] = recover<A>(words,1);
    }
    for (S& word : x[n-1].sent) word = -word;
    for (int i=0; i<n; ++i) y[i] = project<A>(x[i],x[(i+n-1)%n].sent,draw[i]);
    for (int i=0; i<n; ++i) send<A>(y[i],i ? y[i-1].h : -y[n-1].h);
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int a, n;
    while (std::cin >> a >> n) {
        assert(a==1 || a==3);
        if (a==1) trial<1>(n);
        else trial<3>(n);
        assert(std::cin);
    }
}
"""


def corners(p, limits, a):
    """Compare the generated integer code with a full unprojected CRT sum."""
    for values in product(*[(-x, x) for x in limits]):
        level, h, previous = values[7:]
        raw = sum(x*f for x, f in zip(values[:7], p.cofactors, strict=True))
        digit = a*(raw+level*T)-p.radix*h+previous
        expected = [digit*scale % q for q, _, _, scale in p.fields]
        yield (a, 0, *values), [expected]


def short_chain(p, a, words):
    """Replay guarded coefficients, then feed six genuine short squares."""
    rng = Random(2026122200+p.d+a)
    limit = int(GUARD*p.s*OLD)
    coeffs = [limit, -limit, limit-1, 1-limit, 0, 1, -1]
    coeffs += [rng.randint(-limit, limit) for _ in range(32-len(coeffs))]
    stats = Counter()
    for factor in (a, 1, 3, 3, 1, 3, 1):
        assert max(map(abs, coeffs)) <= limit
        rows = [[] for _ in coeffs]
        for q, base, target, _ in p.fields:
            gain = target*pow(base, -1, q) % q
            for x, r in zip(coeffs, rows, strict=True):
                w = center(x*gain, q)
                other = w-q if w >= 0 else w+q
                if abs(other) <= words[q] and rng.getrandbits(1):
                    w = other
                assert abs(w) <= words[q]
                r.append(w)
        draws = [4, 65532]+[rng.randrange(8192)*8+4 for _ in range(30)]
        digits, image = carry(p, coeffs, rows, draws, factor, stats)
        inputs = [factor, len(coeffs)]
        for draw, r in zip(draws, rows, strict=True):
            inputs.extend([draw, *r])
        yield inputs, list(zip(*image, strict=True))
        coeffs = square(digits)
    assert stats["wrong wrap rejected"] > 0


def check_words(p, record, actual, expected, counts):
    a, length = record[:2]
    for j, ((q, _, _, scale), got, want) in enumerate(zip(p.fields, actual, expected, strict=True)):
        assert abs(got) < q and (got-want) % q == 0
        if q in SMALL:
            assert abs(got) < 2**23
        if length:
            if j >= 5:
                assert got == want
            counts["different representatives"] += got != want
            counts["short words"] += 1
            continue

        counts["corner words"] += 1
        if j < 5:
            # Remove each component of the lift separately in the reference.
            last, level = record[8:10]
            without_level = want-a*T*level*scale
            assert (got-without_level) % q
            counts["missing lift rejected"] += 1
            if p.cofactors[-1] != T//FIXED[-1]:
                without_k = want-a*(p.cofactors[-1]-T//FIXED[-1])*last*scale
                assert (got-without_k) % q
                counts["missing k rejected"] += 1


def check_host(folder, p, limits, words):
    write_headers(folder, p)
    binary = folder/"emit"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-x", "c++", "-", "-o", binary], input=HOST, text=True, check=True, timeout=30)
    counts = Counter()
    for a in (1, 3):
        cases = list(corners(p, limits, a))+list(short_chain(p, a, words))
        inputs = "\n".join(" ".join(map(str, record)) for record, _ in cases)
        result = run([binary], input=inputs+"\n", text=True, stdout=PIPE, check=True, timeout=15)
        rows = iter(result.stdout.splitlines())
        for record, expected in cases:
            for reference in expected:
                actual = list(map(int, next(rows).split()))
                check_words(p, record, actual, reference, counts)
        assert next(rows, None) is None
    assert counts["corner words"] == 24_576 and counts["short words"] == 5_376
    assert counts["missing lift rejected"] == 10_240
    assert counts["missing k rejected"] == (10_240 if p.cofactors[-1] != T//FIXED[-1] else 0)
    print(p.d, "UBSan integer replay", dict(counts))


def compare(folder, d):
    base = {a: prices(body, ops, True) for a, body, ops in compile_probe(folder, d, True)}
    stage(folder, d)
    for name, body, ops in kernel_bodies(folder, (folder/"square.cu").read_text()):
        a = int(name.split("ILi")[1][0])
        old, overhead, live, before = base.pop(a)
        new, overhead2, live2, after = prices(body, ops, True)
        assert overhead == overhead2 and live == live2
        products = ("mul.wide.s32", "mul.lo.s64", "mad.lo.s64")
        delta = sum(before[k]-after[k] for k in products)
        assert delta == 5 and new < old
        total = old*65536+overhead
        saved = (old-new)*65536
        print(d, a, "PTX loop, overhead, live, fewer products, visits saved, percent",
              old, new, overhead, live, delta, saved, round(100*saved/total, 6))
    assert not base


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all emission checks")
    words = bounds()
    limits = emission_bounds(words)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for d in (*CASES, 640):
            p = make_plan(d)
            assert p.cofactors[-1] == (5 if d == 640 else 1)*(T//FIXED[-1])
            check_host(folder, p, limits, words)
            if d in CASES:
                compare(folder, d)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        stage_chain(folder)
        write_headers(folder, make_plan(484))
        replay_prepared(folder)
