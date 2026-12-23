"""Move the degree scale to the first corrected butterfly of the middle pass."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_skip_divide8_native as base
from gfn_five_sources import _replace
from gfn_skip_layers import FIELDS, K, R, half, layers, rounded
from gfn_skip_scale_split import FIRST
from gfn_skip_slope import RADICES


# Small simultaneous encoding residuals for b*C^i, i=0,...,7.
FACTORS = {
    "one": (49835938, 238852237, 899715676, 251730101, 430003478, 1017258672),
    "four": (1040165774, 434774006, 783580814, 605660874, 301428080, 63654791),
}


def tail(q, error):
    """Depth 9 uses two floor products. Depths 10 through 17 are unchanged."""
    m = layers(q, False)[9]
    m = q+(m*(q//2+error)+R-1)//R
    path = [m]
    for depth in range(10, 18):
        if depth % 2:
            m = q+(q-K)+(m*(q//2)+R-1)//R
        else:
            m += (q*(R//2)+m*(q//2))//R
        path.append(m)
    return path


def residual(q, c, b):
    return max(abs(half.center(R*b*pow(c, i, q), q)) for i in range(8))


def prepare(source, point):
    source = _replace(source, "    U a, c;", "    U a, c;\n    U b = 1;")
    for q, b in zip(FIRST, FACTORS[point], strict=True):
        c = RADICES[point] % q
        assert b and max(tail(q, residual(q, c, b))) < R//2
        source = _replace(source, f"c = {c}u; break;", f"c = {c}u; b = {b}u; break;")
    source = _replace(source, """    Root first[single_capacity-104];
    RootTwin wings[20];
    RootTwin front[16];""", """    Root first[single_capacity-72-8192];
    RootTwin late[512*8];
    RootTwin wings[20];""")
    source = _replace(source, "    static_assert(single_capacity-104 >= head+2);",
                      "    static_assert(single_capacity-72-8192 >= head+3);")
    source = _replace(source, "    const U wrap = power(back,8,q);", """    const U wrap = power(back,8,q);
    const W undo = power(b,q-2,q);
    a = U(W(a)*undo%q*undo%q);
    bank->first[head+2] = oriented::encode(step,q);
    W weight = b;
    for (int i=0; i<8; ++i) {
        const Root plain = oriented::encode(U(weight),q);
        for (int row=0; row<512; ++row) {
            const W root = W(oriented::I(out[512+row].value)+q);
            bank->late[8*row+i] = {plain, oriented::encode(U(weight*root%q),q)};
        }
        weight = weight*step%q;
    }""")
    source = _replace(source, "        W weight = 1;\n", "")
    source = _replace(source, "        const U sign_root = h ? q-powers[1] : powers[1];",
                      """        const U sign_root = h ? q-powers[1] : powers[1];
        bank->first[head+h] = oriented::encode(sign_root,q);""")
    source = _replace(source, """            bank->front[j] = {oriented::encode(U(weight),q),
                              oriented::encode(U(weight*sign_root%q),q)};
""", "")
    return _replace(source, "            weight = weight*step%q;\n", "")


def transform(source, point):
    source = prepare(source, point)
    source = _replace(source, "table->front[start-1].b", "table->first[head+start-1]")
    source = base.wings.replace_count(source, "column_run<false,1,1>(x,q,table,1+8*(first-2)+(lane&7))",
                                      "column_run<false,1,1>(x,q,table,first-1)", 2)
    start = source.index("    if constexpr (!Inverse && Base==1) {")
    end = source.index("    const auto roots = layer_roots<Inverse,Base,0>", start)
    split = """PAIR_INLINE void late_pair(S& a, S& b, S q, RootTwin roots) {
    const S x = floor_times(a,roots.a,q);
    const S y = floor_times(b,roots.b,q);
    a = (x-q)+y;
    b = x-y;
}

"""
    first = """    if constexpr (!Inverse && Base==512) {
        const RootTwin roots = w->late[start-8*Base];
"""+"\n".join(f"        late_pair(x.r{i},x.r{i+8},q,roots);" for i in range(8))+"""
        return x;
    }
"""
    source = source[:start]+first+source[end:]
    declaration = "template<bool Inverse, int Base>\nPAIR_INLINE ColumnWords layer0("
    source = _replace(source, declaration, split+declaration)
    call = "    x = layer0<Inverse,Base>(x,q,w,start);"
    source = _replace(source, call, call+"\n    if constexpr (!Inverse && Base==512) start >>= 3;")
    return _replace(source, "run<false,4,512>(x,q,table,row);",
                    "run<false,4,512>(x,q,table,8*row+(lane&7));")


def sources(point):
    data = base.sources(point)
    data[rounded.LAYOUT] = transform(data[rounded.LAYOUT], point)
    return data


def host(*args, **kwargs):
    source = base.host(*args, **kwargs)
    source = _replace(source, "scalar_run<false,1,1>(x[lane].data(),q,w,1+8*(lane/256)+(lane&7));",
                      "scalar_run<false,1,1>(x[lane].data(),q,w,1+lane/256);")
    source = _replace(source, "run<false,4,512>(x[lane].data(),q,w,row);",
                      "run<false,4,512>(x[lane].data(),q,w,8*row+(lane&7));")
    return _replace(source, "w->front[1].a.value", "w->first[head+2].value")


def find_factor(q, c):
    import numpy as np

    low, high = 0, q//2
    while low+1 < high:
        middle = (low+high)//2
        if max(tail(q, middle)) < R//2:
            low = middle
        else:
            high = middle
    # Search only the small first residual, then reject as soon as another exceeds the cap.
    block = 1 << 16
    for start in range(1, low+1, block):
        initial = np.arange(start, min(start+block, low+1), dtype=np.int64)
        value = initial
        for _ in range(7):
            value = value*c % q
            keep = (value <= low) | (value >= q-low)
            initial, value = initial[keep], value[keep]
            if not len(initial):
                break
        if len(initial):
            return int(initial[0])*pow(R, -1, q) % q
    raise ValueError("no admissible scalar in the first residual interval")


def ranges():
    for q in FIELDS[6:]:
        assert half.encode(1, q) == (1, 4)
    for point, factors in FACTORS.items():
        print(point, "field, scale, max residual, peak, residual input, naive peak")
        for q, b in zip(FIRST, factors, strict=True):
            c = RADICES[point] % q
            assert find_factor(q, c) == b
            error = residual(q, c, b)
            values = tail(q, error)
            assert max(values) < R//2 and values[-1] < 3*K//2
            folded = half.folded_bound(values[-1], q)
            assert folded == half.folded_bound(layers(q, False)[-1], q)
            assert max(half.raw_bounds(q, folded, 0xff)) <= 1_203_574_873
            print(q, b, error, max(values), values[-1], max(tail(q, residual(q, c, 1))))


def geometric(folder, point):
    """Exercise all layers in the first two S fields and one T field."""
    data = sources(point)
    for key in (rounded.ARITHMETIC, rounded.LAYOUT, "gfn_dither_ntt.h"):
        (folder/key).write_text(data[key])
    active = FIRST[:2]+FIELDS[6:7]
    source = host(True, row=True)
    source = _replace(source, ",".join(map(str, FIELDS)), ",".join(map(str, active)))
    c = RADICES[point]
    source = _replace(source, "// CHECK_RADIX",
                      "constexpr U expected[] = {"+",".join(str(c % q) for q in FIELDS)+"};\n"
                      "        assert(c==(divide ? expected[field] : 1u));")
    path = folder/"late.cpp"
    path.write_text(source)
    binary = folder/"late"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", path, "-o", binary],
        check=True, timeout=15)
    run([binary], check=True, timeout=15)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    ranges()
    with TemporaryDirectory() as tmp:
        geometric(Path(tmp), "one")
