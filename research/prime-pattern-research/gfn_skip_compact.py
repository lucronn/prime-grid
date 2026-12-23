"""Generate paired root dictionaries for the packed column square."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import gfn_skip_bank as bank
import gfn_skip_bias_scout as bias
import gfn_skip_column_offsets as offsets
from gfn_five_sources import _replace
from gfn_skip_signal import front, moved
from gfn_skip_stripe import PACK


# Number a root at depth d and group g by 2**d + g. Slot zero carries (q,-q).
# Slots (9,10) and (13,14) agree between directions at both bases.
# The pair (5,6) also agrees at base 32. All pairs stay within one depth.
PAIRS = ((0, 1), (2, 3), (4, 7), (8, 11), (12, 15), (5, 6), (9, 10), (13, 14))
LAYOUTS = ("short", "common", "grouped", "aligned")
ARITHMETIC = {
    "negative": {},
    "biased": {"biased": True},
    "lower": {"common": True},
    "upper": {"common": True, "upper": True},
    "funnel": {"funnel": True},
    "reverse": {"funnel": True, "reverse": True},
    "clower": {"common": True, "native": True},
    "cfunnel": {"funnel": True, "native": True},
    "creverse": {"funnel": True, "reverse": True, "native": True},
}
ADDRESS = ("origin", "lane", "wide")
SINGLE = (*LAYOUTS, *ARITHMETIC, *ADDRESS, "readonly")
SELECTED = "lane-negative"
PIN = "434324b90ff627700d44996711649314c76ceaf292ec4b52bcf4f4764f518984"


def dimensions(layout):
    """Return planes at the two bases, the table size and alignment gap in bytes."""
    if layout not in LAYOUTS:
        raise ValueError(layout)
    shared = layout in ("common", "grouped")
    planes = {2: 14 if shared else 16, 32: 13 if shared else 16}
    rows = 32 if layout == "aligned" else 2
    size = 16*(rows*planes[2]+32*planes[32])
    return planes, size, (278_880-size) % 128


def dictionary(layout):
    planes, size, gap = dimensions(layout)
    grouped = layout in ("grouped", "aligned")
    first = 32*planes[32]
    small = f"{first}+(j&1)"
    large = "j"
    stride = "Base"
    if grouped:
        large = f"{2*planes[32]}*(j>>1)+(j&1)"
        stride = "2"
        if layout == "aligned":
            small = f"{first}+{large}"
    # The first eight slots select the forward run. Inverse uses a second
    # private prefix and refers back to the same common suffix, if present.
    fields = f"""    static_assert(single_capacity-104-{(size+gap)//8} >= head+2);
    Root first[single_capacity-104-{(size+gap)//8}];
    RootTwin stripe[{size//16}];
    RootTwin gap[{gap//16}];"""
    functions = f"""
template<int Base>
#if defined(__CUDACC__) || defined(__CUDA__)
__host__ __device__
#endif
inline constexpr int stripe_row(int j) {{
    static_assert(Base==2 || Base==32);
    return Base==2 ? {small} : {large};
}}

template<bool Inverse, int Base>
#if defined(__CUDACC__) || defined(__CUDA__)
__host__ __device__
#endif
inline constexpr int stripe_offset(int plane) {{
    constexpr int count = Base==2 ? {planes[2]} : {planes[32]};
    const int side = Inverse && plane<count-8 ? 8 : 0;
    return (plane+side)*{stride};
}}

template<bool Inverse, int Base>
inline void fill_column(Bank* bank, int j, int start) {{
    RootTwin* row = bank->stripe+stripe_row<Base>(j);
    const auto a = layer_roots<Inverse,Base,1>(bank,start);
    const auto b = layer_roots<Inverse,Base,2>(bank,start);
    const auto c = layer_roots<Inverse,Base,3>(bank,start);
"""
    roots = ["bank->first[0]", "layer_roots<Inverse,Base,0>(bank,start).group[0]"]
    for depth, var in enumerate("abc", 1):
        roots.extend(f"{var}.group[{g}]" for g in range(1<<depth))
    for k, (a, b) in enumerate(PAIRS):
        functions += f"    row[stripe_offset<Inverse,Base>({k})] = {{{roots[a]}, {roots[b]}}};\n"
    small_rows = 32 if layout == "aligned" else 2
    functions += f"""}}

inline void fill_stripes(Bank* bank) {{
    for (int j=0; j<{small_rows}; ++j) {{
        fill_column<false,2>(bank,j,2+(j&1));
        fill_column<true,2>(bank,j,2+(j&1));
    }}
    for (int j=0; j<32; ++j) {{
        fill_column<false,32>(bank,j,32+j);
        fill_column<true,32>(bank,j,32+j);
    }}
}}
"""
    return fields, functions


def install(source, layout):
    """Rewire only the column tables. Retain the full-pitch and middle lookups."""
    fields, functions = dictionary(layout)
    start = source.index("    static_assert(single_capacity-104-2048")
    end = source.index("    RootTwin wings", start)
    source = source[:start]+fields+"\n"+source[end:]
    source = _replace(source, PACK, functions)
    start = source.index("PAIR_INLINE ColumnWords stripe_run(")
    end = source.index("    return x;", start)
    body = source[start:end]
    slot = {v: (k, component) for k, pair in enumerate(PAIRS) for v, component in zip(pair, "ab")}
    # Both twins of a given four-root group are loaded before either is used.
    # Keep the original variable names and remap all consumers simultaneously.
    order = (0, 1, 2, 5, 3, 6, 4, 7)

    def member(match):
        index = 2*int(match[1])+int(match[2] == "b")
        plane, part = slot[index]
        return f"root{order.index(plane)}.{part}"

    body = re.sub(r"root([1-7])\.([ab])", member, body)
    for k, plane in enumerate(order):
        old = f"row[{32*k}]"
        assert body.count(old) == (1 if k == 0 else 2)
        body = body.replace(old, f"row[stripe_offset<Inverse,Base>({plane})]")
    source = source[:start]+body+source[end:]
    source = _replace(source, "    const RootTwin* row = table->stripe[int(Inverse)]+(second-32);\n", "")
    for direction in ("false", "true"):
        for base, var, expr in ((2, "y", "row"), (32, "x", "row+256")):
            call = f"stripe_run<{direction},{base}>({var},"
            source = _replace(source, call+expr+")", call+f"table->stripe+stripe_row<{base}>(second-32))")
    return source


def sources(arm, point):
    parts = arm.split("-")
    groups = (LAYOUTS, ARITHMETIC, ADDRESS, ("readonly",))
    if any(key not in SINGLE for key in parts) or any(sum(k in g for k in parts) > 1 for g in groups):
        raise ValueError(arm)
    data = bank.sources("packed", point)
    body = data[front.LAYOUT]
    for key in parts:
        if key in LAYOUTS:
            body = install(body, key)
        if key in ARITHMETIC:
            body = bias.install(body, **ARITHMETIC[key])
    data[front.LAYOUT] = body
    if "readonly" in parts:
        ring = data[front.RING]
        data[front.RING] = _replace(ring, "U* work, U* scratch, const Bank* roots, const uint16_t* draws,",
                                   "U* work, U* scratch, const Bank* __restrict__ roots, const uint16_t* draws,")
    if set(parts).intersection(ADDRESS):
        data = offsets.install(data, compact="origin" not in parts, wide="wide" in parts)
    return data


def check_files(root):
    """Match the selected launch sources, both disassemblies and the two binary pairs."""
    from gfn_skip_compact_counts import audit_selected
    from gfn_skip_scale_sass import EXIT

    pin = sha256()
    for point in moved.POINTS:
        folder = root/f"{SELECTED}_{point}"
        data = sources(SELECTED, point)
        assert all((folder/k).read_text() == source for k, source in data.items())
        assert (folder/"exit.cu").read_text() == EXIT
        audit_selected(folder)
        pin.update(moved.fingerprint(data).encode())
        for name in ("square.cubin", "exit.cubin"):
            pin.update(sha256((folder/name).read_bytes()).digest())
    assert pin.hexdigest() == PIN
    print("Matched lane sources and native code", PIN)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable source and arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--stage", type=Path)
    mode.add_argument("--join", action="store_true")
    parser.add_argument("--point", choices=moved.POINTS, default="one")
    parser.add_argument("arms", nargs="+")
    args = parser.parse_args()
    for arm in args.arms:
        data = sources(arm, args.point)
        if args.stage:
            target = args.stage/f"{arm}_{args.point}"
            target.mkdir(parents=True)
            moved.stage(target, data)
            print(target.name, moved.fingerprint(data))
        else:
            from gfn_skip_signal_join import check

            with TemporaryDirectory() as tmp:
                check(Path(tmp), arm, args.point, data=data, paired_reference=True)
