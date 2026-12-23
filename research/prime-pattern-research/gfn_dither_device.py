"""Build and check both fixed-point carry variants for the folded CUDA square."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_dither import AXES, COFACTORS, FIELDS, N, Plan, center, dot, nearest, proof


R = 1 << 32
LIMITS = [q//2 for q in FIELDS]+[6]


def initializer(values):
    return "{"+", ".join(map(str,values))+"}"


def row(values, count=12):
    cross = sum(values[k]*values[k+1] for k in range(0,count,2))
    assert abs(cross) < 1 << 63
    assert all(abs(x) < (1 << 30) for x in values)
    return initializer([initializer(values),f"{cross}LL"])


def specialization(d, multiplier, *, shift=8):
    plan = Plan((d << shift)**4, multiplier)
    weight, folded, raw, cancel, recenter = [], [], [], [], []
    for j,q in enumerate(FIELDS):
        # The unnormalized two-term fold returns c*(N/2)/R^5.
        w = center(pow(R,6,q)*pow(COFACTORS[j]*(N//2),-1,q),q)
        weight.append(w)
        folded.append(f"{w*(2-q)%R}u")
        raw.append(center(multiplier*COFACTORS[j]*pow(R,-1,q),q))
        cancel.append(center(-plan.base,q))

        # Before centering, signed Montgomery adds at most q/2 to |dot|/R.
        numerator = dot(LIMITS,map(abs,plan.matrix[j]))+6_507_000_000
        bound = (2*numerator+q*R)//(2*R)
        recenter.append("true" if bound >= 1 << 31 else "false")
        if recenter[-1] == "true":
            assert 2*bound < 3*q
            bound = q//2
        outgoing = q//2*abs(raw[-1])+bound*(1+abs(cancel[-1]))
        assert outgoing < 1 << 63 and 2*outgoing < R*q
    hi,lo = map(list,zip(*plan.slope,strict=True))
    frac_hi,frac_lo = map(list,zip(*plan.frac,strict=True))
    last = hi[-1]
    hi[-1] = 0
    lines = [initializer(values) for values in
             (FIELDS,weight,folded,raw,cancel,recenter,plan.parity)]
    lines += [str(nearest(1 << 56,last)),f"{last}LL",row(hi,10),row(lo),
              row(frac_hi),row(frac_lo),"{\n            "+
              ",\n            ".join(row(r) for r in plan.matrix)+"\n        }"]
    data = ",\n        ".join(lines)
    return f"""template<>
DITHER_STEP constexpr Plan parameters<{multiplier}>() {{
    return {{
        {data}
    }};
}}
"""


def header(d):
    if d not in AXES:
        raise ValueError("unknown packed benchmark input")
    guard = f'static_assert(PACKED_D == {d}u, "wrong dither carry plan");\n'
    return guard+specialization(d,1)+specialization(d,3)


def check(combined):
    proof()
    folder = Path(__file__).resolve().parent
    with TemporaryDirectory() as tmp:
        program = Path(tmp)/"check"
        for d in AXES:
            (Path(tmp)/"gfn_dither_plan.h").write_text(header(d))
            extras = ["-fsanitize=undefined","-fno-sanitize-recover=all"]
            if combined:
                import gfn_dither_export
                import gfn_dither_refresh
                import gfn_t4
                from gfn_packed_sources import adapt

                archive = folder.parent/"eff-prime-search"
                sources = {name: (archive/name).read_text() for name in gfn_t4.QUARTET}
                adapt(sources,d)
                for name in ("quartet_radix.h","quartet_lazy_validate.cpp"):
                    (Path(tmp)/name).write_text(sources[name])
                (Path(tmp)/"gfn_export_plan.h").write_text(gfn_dither_export.header(d))
                (Path(tmp)/"gfn_refresh_plan.h").write_text(gfn_dither_refresh.header(d))
                extras = ["-DDITHER_COMBINED",folder/"gfn_dither_transform_test.cpp",
                          folder/"gfn_dither_equivalent.cpp",Path(tmp)/"quartet_lazy_validate.cpp"]
            run(["clang++","-std=c++17","-O3","-Wall","-Wextra","-Werror",
                 *extras,
                 f"-DPACKED_D={d}","-I",tmp,"-isystem","/opt/homebrew/include",
                 "-L/opt/homebrew/lib",folder/"gfn_dither_device_test.cpp",
                 "-lgmpxx","-lgmp","-o",program],check=True,timeout=35)
            run([program],check=True,timeout=45)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions for the carry checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--combined",action="store_true",
                        help="replay two full CUDA-layout steps against a closed-form oracle")
    check(parser.parse_args().combined)
