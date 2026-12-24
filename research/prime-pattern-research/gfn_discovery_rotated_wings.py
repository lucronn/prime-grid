"""Absorb the five-plane octet weights in the first corrected column layer."""

from fractions import Fraction

from gfn_discovery_parity_check import output_limit
from gfn_discovery_rotated_carry import FIXED, RADICES, VARIABLE
from gfn_five_sources import _replace
from gfn_half_fold_check import K, LIMIT, R, center, encode, folded_bound, raw_bounds, signed
from gfn_skip_layers import layers
from gfn_skip_middle_cut import root, times
from gfn_skip_wings import replace_count


def weights(q, radix):
    """Return the starting weight B and geometric ratio for the eight degrees."""
    step = radix % q
    if q in FIXED or not step:
        return 1, 1
    # Two of the first 4^7+1 points j*(C,...,C^7) fall in one of
    # 4^7 quarter-width boxes. Their index difference r also fits q/4.
    powers = [pow(step, i, q) for i in range(1, 8)]
    for r in range(1, 4**7+1):
        if all(abs(center(r*x, q)) <= q//4 for x in powers):
            return r*pow(R, -1, q) % q, step
    raise AssertionError("quarter-width box bound failed")


def prepare(radix):
    cases = []
    for q in VARIABLE:
        base, step = weights(q, radix)
        cases.append(f"    case {q}u: wings_base = {base}u; wings_step = {step}u; break;")
    return """
    U wings_base = 1, wings_step = 1;
    switch (q) {
"""+"\n".join(cases)+"""
    }
    W wings_weight = wings_base;
    for (int i=0; i<8; ++i) {
        for (int half=0; half<2; ++half) {
            bank->wings_front[8*half+i] = {
                oriented::encode(U(wings_weight),q),
                oriented::encode(U(wings_weight*powers[2+half]%q),q)
            };
        }
        // Both outputs of the last join remove B^2 C^i. The difference
        // uses b-a and the original fourth root, whose inverse is its negative.
        const W undo = power(U(wings_base*wings_weight%q),q-2,q);
        bank->wings_back[i] = {
            oriented::encode(U(undo),q), oriented::encode(U(undo*powers[1]%q),q)
        };
        wings_weight = wings_weight*wings_step%q;
    }
"""


PAIRS = """
PAIR_INLINE void wings_split(S& a, S& b, RootTwin roots, S q) {
    const U x = U(oriented::times(a,roots.a,q));
    const U partial = x+U(b)*U(roots.b.value);
    const U h = U(oriented::rounded_high(b,roots.b.quotient));
    const U sum = partial-h*U(q);
    a = S(sum);
    b = S(x+x-sum);
}

PAIR_INLINE void wings_join(S& a, S& b, RootTwin roots, S q) {
    const S sum = a+b, delta = b-a;
    a = oriented::times(sum,roots.a,q);
    b = oriented::times(delta,roots.b,q);
}

"""


def transform(header, radix):
    """Apply to the skipped layout before namespace isolation and terminal changes."""
    header = _replace(header, "    Root first[single_capacity];", """    Root first[single_capacity-48];
    RootTwin wings_front[16], wings_back[8];""")
    header = _replace(header, "static_assert(unit_slot < single_capacity);",
                      "static_assert(unit_slot < single_capacity-48);")
    marker = "    bank->first[1] = out[1];"
    header = _replace(header, marker, marker+prepare(radix))
    layer = "template<bool Inverse, int Base>\nPAIR_INLINE ColumnWords layer0("
    header = _replace(header, layer, PAIRS+layer)
    branches = []
    for test, table, index, pair in (
        ("!Inverse && Base==2", "front", "start-16", "split"),
        ("Inverse && Base==1", "back", "start-1", "join"),
    ):
        branches.append(f"    if constexpr ({test}) {{")
        branches.append(f"        const RootTwin twin = w->wings_{table}[{index}];")
        for i in range(8):
            branches.append(f"        wings_{pair}(x.r{i},x.r{i+8},twin,q);")
        branches.extend(["        return x;", "    }"])
    entry = "    const auto roots = layer_roots<Inverse,Base,0>(w,start);"
    header = _replace(header, entry, "\n".join([*branches, entry]))
    # Both the pitched and standalone column paths exchange lane bit 4.
    # The low three bits still name the same polynomial degree.
    header = replace_count(header, "column_run<false,4,2>(y,q,table,first)",
                           "column_run<false,4,2>(y,q,table,8*first+(lane&7))", 2)
    header = replace_count(header, "column_run<true,1,1>(x,q,table,1)",
                           "column_run<true,1,1>(x,q,table,1+(lane&7))", 2)
    call = "    x = layer0<Inverse,Base>(x,q,w,start);"
    return _replace(header, call, call+"\n    if constexpr (!Inverse && Base==2) start >>= 3;")


def bounds(q, *, first=None):
    """Use the guaranteed quarter-width error on every possible unaligned radix."""
    h = q//2
    error = abs(center(R, q)) if q in FIXED else q//4
    pad = max(q-K, 2*(K-q))

    def magnitude(x, e):
        return (LIMIT*q+x*e)//R

    if first is None:
        first = q+magnitude(q, h)
    assert 0 < first < LIMIT
    levels = [first, magnitude(first, error)+magnitude(first, h)]
    for depth in range(2, 17):
        x = levels[-1]
        if depth%2:
            levels.append(q+pad+(x*h+R-1)//R)
        else:
            levels.append(x+magnitude(x, h))
    assert max(levels) < LIMIT
    return levels


def terminal_bounds(q, radius):
    """The eighteenth split uses two exact wrapping products, then decodes."""
    # Each rounded product has error at most 1/2 + radius/(2R).
    slack = Fraction(LIMIT, q)-1-Fraction(radius, R)
    assert slack > 0
    raw = max(raw_bounds(q, q//2, 0))
    if q in VARIABLE:
        prefix = K//2+2*abs(q-K)
        correction = (LIMIT*q+prefix*(q//2))//R
        peak = max(raw+prefix, 2*correction, 3*prefix)
    else:
        peak = raw+folded_bound(raw, q)
    assert peak < LIMIT
    return slack, raw, peak


def check():
    pairs = joins = 0
    terminal = []
    for group in (VARIABLE, FIXED):
        peaks = []
        for q in group:
            levels = bounds(q)
            peaks.append((max(levels), levels[-1]))
            radius = max(levels[-1], layers(q, False)[-2])
            terminal.append(terminal_bounds(q, radius))
            m = levels[0]
            edges = (-m, 1-m, -K, -q//2, -1, 0, 1, q//2, K, m-1, m)
            w = root(q, 8)
            # The existing last difference already requires the general
            # rounded-product cap. It covers the newly weighted sum too.
            final = layers(q, True)[-1]
            cap = output_limit(q)
            assert final < LIMIT and (LIMIT*q+final*(q//2))//R <= cap
            for radix in RADICES if q in VARIABLE else (1,):
                base, step = weights(q, radix)
                for i in range(8):
                    d = base*pow(step, i, q) % q
                    assert abs(center(R*d, q)) <= q//4
                    undo = pow(base*d, -1, q)
                    assert base**2*step**i*undo % q == 1
                    for raw in (-final, 1-final, -1, 0, 1, final-1, final):
                        plain = times(raw, undo, q, True)
                        upper = times(-raw, undo*w*w, q, True)
                        assert max(abs(plain), abs(upper)) <= cap
                        assert (plain*base*d-raw) % q == (upper*base*d*w*w-raw) % q == 0
                        joins += 1
                    for v in (w, pow(w, 3, q)):
                        low, high = encode(d*v, q)
                        for a in edges:
                            x = times(a, d, q, True)
                            for b in edges:
                                h = (b*high+LIMIT)//R
                                s = signed(x+b*low-h*q)
                                t = signed(2*x-s)
                                assert max(abs(s), abs(t)) <= levels[1]
                                assert (s-d*(a+v*b)) % q == (t-d*(a-v*b)) % q == 0
                                pairs += 1
        print("Fields, peak forward and pre-wrap", len(group), *map(max, zip(*peaks)))
    slacks, raw, peak = zip(*terminal)
    print("Minimum exact decode slack, peak raw and join", float(min(slacks)), max(raw), max(peak))
    print("Signed depth-one pairs, last root pairs", pairs, joins)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed range checks")
    check()
