"""Generate a weighted three-slot carry and examine actual Clang sm_75 assembly."""

from pathlib import Path
from decimal import Decimal
from textwrap import indent
from tempfile import TemporaryDirectory

from gfn_byte_scale import CASES, Plan
from gfn_byte_scale_layout import table
from gfn_dither_columns_ptx import kernel_bodies
from gfn_dither_device import initializer, row
from gfn_five_sources import _replace
from gfn_ring_banks import EXTRA, RUNTIME, STUB, UNIT, WARP
from gfn_ring_campaign_t4 import SPLIT
from gfn_ring_interval_t4 import configuration


PROBE = UNIT.replace("gfn_ring_kernel.cuh", SPLIT).replace("ring::", "split::")
HEADER = Path(__file__).with_suffix(".cuh")


def unsigned(values):
    if isinstance(values, (list, tuple)):
        return initializer(unsigned(v) for v in values)
    return f"{int(values) & 0xffffffff}u"


def plan_header(point):
    shift, d, _ = CASES[point]
    output = []
    catalog = []
    for a in (1, 3):
        plan = Plan((d << shift)**4, a)
        catalog.append(unsigned(table(plan)))
        pairs = [(e & 65535) | ((f & 65535) << 16)
                 for e, f in zip(plan.e, plan.d, strict=True)]
        data = [row([*plan.high[:-1], 0], 10), row(plan.low),
                row(plan.frac_hi), row(plan.frac_lo), f"{plan.high[-1]}LL",
                plan.reciprocal, 128*sum(plan.e), unsigned(pairs)]
        output.append(f"template<> BYTE_INLINE constexpr Projection factors<{a}>() "
                      f"{{ return {initializer(data)}; }}")
    # Distinct addresses per lane would serialize through constant memory.
    output.append(f"__device__ Catalog byte_tables[2] = {initializer(catalog)};")
    return "\n".join(output)+"\n"


def kernel(source, pinned, overwrite):
    """Use one common grid barrier. Only the upper carry warps consume panel words."""
    assert 0 <= pinned <= 18
    start = source.index("// Positions 0..511")
    stop = source.index("// Inserted after the three-slot")
    source = source[:start]+HEADER.read_text()+"\n"+source[stop:]
    source = _replace(source, "    #pragma unroll 1", f"""    Panel held{{}};
    const int worker = physical%threads;
    if (carry) {{
        auto& state = storage[1].carry;
        load_catalog<A>(state,worker);
        read_panel<0,{pinned}>(held,state.catalog,worker);
    }}
    #pragma unroll 1""")
    left = source.index("                if (epoch==1) initialize")
    right = source.index("            }\n        } else if (physical", left)
    source = source[:left]+f"""                Panel active = held;
                read_panel<{pinned},18>(active,state.catalog,worker);
                if (epoch==1) initialize<A>(work,draws,state,id*warps,worker,active);
                const int t = epoch-1;
                advance<A>(work,scratch+(t%slots)*fields*plane,draws,state,id*warps,t,worker,active);
"""+source[right:]
    if overwrite:
        # Assign on the column path before the merge. Repeating the role test
        # after that point leaves a live control-flow edge back to the carry.
        begin = source.index("if (physical<threads+threads/2)")
        end = source.index("\n    }\n}\n#endif", source.index("for (int epoch="))
        columns = indent(source[begin:end], "    ").lstrip()
        source = source[:begin]+"{\n            "+columns+f"""
            #pragma unroll
            for (int j=0; j<{pinned}; ++j)
                asm volatile("mov.u32 %0, 0;" : "=r"(held.word[j]));
        }}"""+source[end:]
    return source


def compile_variants(point, folder, variants):
    trial = configuration(point)
    data = trial.payload()
    for name, content in data.items():
        (folder/name).write_text(content)
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/"cooperative_groups.h").write_text(STUB)
    (folder/"gfn_byte_scale_plan.h").write_text(plan_header(point))
    flags = [flag for flag in trial.build("g++-13", False) if flag.startswith("-D")]
    for pinned, overwrite in variants:
        code = data[SPLIT] if pinned is None else kernel(data[SPLIT], pinned, overwrite)
        (folder/SPLIT).write_text(code)
        seen = set()
        for name, body, ops in kernel_bodies(folder, PROBE, *flags):
            if "5split8pipeline" not in name:
                continue
            a = int(name.split("ILi")[1][0])
            seen.add(a)
            assert ops["bar.sync"] == 1
            yield pinned, overwrite, a, body, ops
        assert seen == {1, 3}

def check():
    from gfn_byte_scale_live import controls, profile
    controls()
    variants = ((None, False), (0, False), (18, False), (16, True), (18, True))
    print("Pinned, overwrite, body, steady, grid, column, steady peak, startup,"
          " column local, steady local, panel at column")
    expected = {}
    for point in CASES:
        with TemporaryDirectory() as tmp:
            for k, overwrite, a, body, ops in compile_variants(point, Path(tmp), variants):
                result = profile(body, ops, k)
                assert result[-1] == (0 if overwrite or not k else k)
                key = k, overwrite
                if key not in expected:
                    print(k, overwrite, *result)
                    expected[key] = result
                assert result == expected[key], (point, a, key, result)
    assert len(expected) == len(variants)
    print("Matching cases", len(CASES)*2*len(variants))
    sensitivity()


def sensitivity():
    from gfn_byte_scale_cost import N, OLD, START, charge, savings
    for k in (16, 18):
        cost = charge(k, "vector")
        slack = Decimal(".9")*OLD*N/(N+START)-cost
        # Nine warp barriers replace two counted barriers in advance.
        # Charge 11 moves for DP2A coefficients when not folded by the assembler.
        dummy = Decimal(k*(40*1024-32*512)*130)/N
        print("Pinned words, local margin, dummy moves per live digit", k, float(slack), dummy)
        for extra in (7, 11, 18, 18+dummy):
            local, _, _ = savings(cost+extra, "vector")
            print("Extra work, affected saving %", extra, round(100*local, 6))
            assert local < Decimal(".1")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assembly checks")
    check()
