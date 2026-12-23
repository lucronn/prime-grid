"""Replay the shifted public radices through the full signed parity transform."""

from collections import Counter
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_parity_check import LIMIT, N, R, output_limit
from gfn_discovery_parity_transform import parity_layout
from gfn_discovery_rotated_carry import FIXED, RADICES, VARIABLE, OnePlan, Plan
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_skip_layers import arithmetic, padded_host, rounded


def cases(radices=(min(RADICES), max(RADICES)), *, plan=None):
    if plan is None:
        assert all(radix % q for q in VARIABLE for radix in radices)
        plan = OnePlan(Plan(VARIABLE, FIXED, 344, Counter()), bits=15)
    else:
        assert radices == (plan.radix,) and tuple(plan.fixed) == FIXED
    records = []
    for q, denominator, target, sigma in plan.fields:
        scale = target*pow(denominator, -1, q) % q
        assert (sigma**2*(N//8)-R*scale) % q == 0
        limit = output_limit(q)
        # Separate outer multiplications preserve the forward and inverse caps.
        assert (LIMIT*q+q*(q//2))//R < q
        assert (LIMIT*q+limit*(q//2))//R <= limit
        # The six ordinary planes are identical at both endpoints.
        for radix in (radices if q not in FIXED else (0,)):
            assert pow(radix, N, q) != q-1
            records.append(initializer([q, sigma, scale, limit, radix % q]))
    assert len(records) == len(VARIABLE)*len(radices)+len(FIXED)
    return "constexpr Field cases[] = "+initializer(records)+";\n"


def replay(folder):
    (folder/rounded.ARITHMETIC).write_text(arithmetic(VARIABLE+FIXED))
    (folder/rounded.LAYOUT).write_text(parity_layout())
    (folder/"cases.hpp").write_text(cases())
    # Replace just the terminal call. Both column passes, the middle splits,
    # physical lane exchanges and inverse joins remain the parity host code.
    host = padded_host(True, row=True).split("#ifdef DITHER_COMBINED")[0]
    host = _replace(host, "void replay(U* data, const Bank* w) {",
                    "template<class Terminal>\nvoid replay(U* data, const Bank* w, Terminal terminal) {")
    host = _replace(host, "detail::terminal(x[lane].data(),q,w,start);",
                    "terminal(x[lane].data(),q,w,start);")
    (folder/"replay.hpp").write_text(host)
    binary = folder/"rotated"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-I", rounded.ROOT, Path(__file__).with_suffix(".cpp"), "-o", binary],
        check=True, timeout=30)
    run([binary], check=True, timeout=45)
    print("Full-length coefficients, rotated and ordinary", 10*N, 6*N)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all signed transform checks")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
