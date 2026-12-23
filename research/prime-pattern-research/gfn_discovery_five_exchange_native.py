"""Compile and check the complete signed 11-plane exchange on a single host thread."""
from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz

import gfn_skip_divide8_native as split
from gfn_discovery_five_exchange import (
    Exchange, FIXED, M, N, PIVOT, R, S, VARIABLE, first, output_limit, prod, second,
)
from gfn_discovery_parity_grid import axis, select
from gfn_five_sources import _replace
from gfn_skip_layers import arithmetic, rounded

HERE = Path(__file__).parent


def geometry():
    """A low-word counterexample on the selected geometry, before sieving."""
    columns = axis()
    row = select(columns)[2605]
    factor, triple = columns[2629]
    assert row.unique >> 2629 & 1 and row.d == 638
    assert sorted(row.pair+triple) == [3, 12, 14, 43, 56]
    assert row.key*factor == 482821797557027414895492126422916786977894302334
    return row.key*factor


def layout(plan, unsigned, uniform=False):
    """Supply the lane power either in the stored planes or at the first split."""
    source = split.sources("one")[rounded.LAYOUT]
    source = _replace(source, f"first_min = {PIVOT}u", f"first_min = {FIXED[-1]}u")
    start = source.index("    U a, c;")
    end = source.index("    static_assert(single_capacity", start)
    cases = []
    for j, q in enumerate(plan.fields):
        # The final S roots remove both the unnormalized m/R and L_i S_i.
        # The input scales on T already supply its entire transformation.
        scale = R*pow((N//8)*plan.parts_s[j], -1, q) % q if j < 5 else 1
        cases.append(f"    case {q}u: a = {scale}u; c = {plan.base % q}u; break;")
    source = source[:start]+"""    U a, c;
    switch (q) {
"""+ "\n".join(cases) + """
    default: throw std::invalid_argument("unknown exchange field");
    }
"""+source[end:]
    if not uniform:
        start = source.index("    if constexpr (!Inverse && Base==1) {")
        end = source.index("    const auto roots = layer_roots<Inverse,Base,0>", start)
        source = source[:start]+source[end:]
        source = _replace(source, "weight = weight*step%q;", "// Input planes already include the lane power.")
    source = _replace(source, "a = oriented::times(sum,last.a,q);",
                      """a = q>=S(first_min) ? oriented::times(sum,last.a,q)
            : S(U(sum)-U(((sum>>29)+1)>>1)*U(q));""")
    if unsigned:
        source = _replace(source, "const S z = oriented::finish(value,q);", """if (q>=S(first_min)) {
            const U low = U(value)*(2u-U(q));
#if defined(__CUDA_ARCH__)
            return S(value>>32)-S(__umulhi(low,U(q)));
#else
            return S(value>>32)-S((W(low)*U(q))>>32);
#endif
        }
        const S z = oriented::finish(value,q);""")
        source = _replace(source, "total = wide_fold(S(U(total)+U(v[i])),nq);",
                          "total = fold(total+v[i],nq);")
        source = _replace(source, "common = wide_fold(da+db,nq);",
                          """const U level = (U(da+db)+(3u<<29))>>30;
        common = S(U(da+db)+level*U(nq));""")
        source = _replace(source, "difference = wide_fold(da-db,nq);",
                          "difference = half_fold(da-db,nq);")
    return source


def initializer(values):
    if isinstance(values, (list, tuple)):
        return "{"+",".join(map(initializer, values))+"}"
    return str(values)


def constants(plan, uniform=False):
    # Separate ordinary radix-two oracle, with twist for X^N = -1.
    extra = [q for q in range((1 << 30)+1, 1 << 31, 2*N)
             if q > max(plan.fields) and fmpz(q).is_prime()][-12:]
    assert len(extra) == 12 and prod(extra) > N*plan.base**2 + S*plan.t
    out = [
        f'const mpz_class base("{plan.base}");',
        f'const mpz_class bank_s("{S}");',
        f'const mpz_class bank_t("{plan.t}");',
        f'constexpr S d = {plan.d};',
        f'constexpr S M = {M};',
        f'constexpr bool narrow = {str(plan.low_bound < R//2).lower()};',
        f'constexpr U oracle_primes[] = {initializer(extra)};',
    ]
    assert plan.rotations == tuple(q for q in VARIABLE if plan.base % q == 0)
    lanes = [0]*8 if uniform else range(8)
    arrays = {
        "kappa[6]": plan.kappa,
        "factors[5]": [x//(S//q) for x, q in zip(plan.parts_s, FIXED, strict=True)],
        "matrix[5][5]": plan.matrix,
        "pivot[2]": plan.pivot_row,
        "limits[11]": [3*q//4 for q in FIXED]+[output_limit(q) for q in plan.right],
        "scale[11][8]": [[plan.scale_at(j, i) for i in lanes] for j in range(11)],
        "alternate_scale[8]": [plan.scale_at(0, i if uniform else 0) for i in range(8)],
        "project[2][8]": [[g, f, *psi] for g, f, psi in (plan.projection(a) for a in (3, 1))],
        "left[2][5][8][7]": [
            [[plan.output_weights(a, j, i) for i in lanes] for j in range(5)] for a in (3, 1)],
        "right[2][6][3]": [
            [plan.output_weights(a, j, 0) for j in range(5, 11)] for a in (3, 1)],
    }
    out.extend(f"constexpr S {name} = {initializer(seq)};" for name, seq in arrays.items())
    return "\n".join(out)+"\n"


def replay(folder, plan, unsigned, uniform=False):
    (folder/rounded.ARITHMETIC).write_text(arithmetic(plan.fields))
    (folder/rounded.LAYOUT).write_text(layout(plan, unsigned, uniform))
    (folder/"exchange_plan.h").write_text(constants(plan, uniform))
    flags = []
    if uniform:
        from gfn_discovery_five_exchange_work import exchange_source, parity
        header, params = exchange_source(plan, False, False)
        (folder/parity.kernel.CARRY).write_text(header)
        (folder/parity.kernel.PLAN).write_text(params)
        flags.append("-DEXCHANGE_UNIFORM")
    host = split.host(True, row=True).split("#ifdef DITHER_COMBINED")[0]
    (folder/"exchange_host.h").write_text(host)
    source = HERE / "gfn_discovery_five_exchange_native.cpp"
    binary = folder/"replay"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", *flags,
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-I", HERE, "-isystem", "/opt/homebrew/include", source, "-L/opt/homebrew/lib",
         "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=60)
    print("d, ell, unsigned prefix, uniform output, low-word bound",
          plan.d, plan.ell, unsigned, uniform, plan.low_bound)
    run([binary], check=True, timeout=160)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=(484, 538, 638), type=int, default=484)
    parser.add_argument("--centered", action="store_true")
    parser.add_argument("--uniform", action="store_true",
                        help="Preweight the first split and feed the generated carry to the next square.")
    args = parser.parse_args()
    radix = {484: lambda: first().radix, 538: lambda: second().radix, 638: geometry}[args.case]()
    with TemporaryDirectory() as work:
        replay(Path(work), Exchange(radix, N), not args.centered, args.uniform)
