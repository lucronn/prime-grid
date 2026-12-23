"""Run the unmodified integrated transform headers through the dense CPU oracle."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_parity_check import N
from gfn_discovery_rotated_carry import RADICES
from gfn_discovery_rotated_native import sources
from gfn_discovery_rotated_transform import cases
from gfn_five_sources import _replace
from gfn_skip_layers import padded_host, rounded


ENDPOINT = {"front": min(RADICES), "wings": max(RADICES)}


def columns(mode, layout):
    """The physical and logical lane numbers have the same three low bits."""
    host = padded_host(True, row=True).split("#ifdef DITHER_COMBINED")[0]
    # Mirror the actual pitched and standalone launch indices in the CPU loop.
    inverse_calls = {"front": ("false", "true"), "wings": ("true",), "control": ()}
    for inverse in inverse_calls[mode]:
        assert layout.count(f"column_run<{inverse},1,1>(x,q,table,1+(lane&7))") == 2
        call = f"scalar_run<{inverse},1,1>"
        host = _replace(host, f"for (auto& a : x) {call}(a.data(),q,w,1);",
                        f"for (int lane=0; lane<512; ++lane) {call}(x[lane].data(),q,w,1+(lane&7));")
    if mode == "wings":
        assert layout.count("column_run<false,4,2>(y,q,table,8*first+(lane&7))") == 2
        host = _replace(host, "scalar_run<false,4,2>(x[lane].data(),q,w,2+lane/256);",
                        "scalar_run<false,4,2>(x[lane].data(),q,w,8*(2+lane/256)+(lane&7));")
    if "const S nq = -q;" in layout:
        # The shared column signature still takes the bank in variants
        # that synthesize -q. Keep the exact header compiled for the T4.
        include = '#include "gfn_pair_transform.cuh"'
        host = _replace(host, include, f"""#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
{include}
#pragma clang diagnostic pop""")
    return host


CHECK = r"""
void check(const Field& f, Bank& bank, std::mt19937& rng) {
    const U q = f.q;
    detail::make_roots(&bank,q);
    assert(bank.first[0].value==S(q) && bank.first[0].quotient==-S(q));
    assert(bool(f.radix)==(S(q)<=last_variable));
    std::vector<U> data(size), expected(size);
    dense(f,data,expected,rng);
    auto damaged = data;
    replay(data.data(),&bank);
    // In the rotated fields damage only the positive prefix correction.
    // Elsewhere damage one ordinary octet root.
    auto& slot = f.radix ? bank.ends[7].plus : bank.ends[7].root;
    assert(slot);
    slot = -slot;
    replay(damaged.data(),&bank);
    int faults = 0, positive = 0, negative = 0;
    I peak = 0;
    for (int i=0; i<size; ++i) {
        const S x = S(data[i]);
        peak = std::max(peak,std::abs(I(x)));
        assert(peak<=f.limit && residue(x,q)==expected[i]);
        faults += residue(S(damaged[i]),q)!=expected[i];
        positive += x>0;
        negative += x<0;
    }
    assert(positive && negative && faults);
    std::cout << q << " " << f.radix << " " << peak << " " << f.limit << " "
              << faults << std::endl;
}
"""


def source(*, split_loads=False):
    # Share only the direct reference and runner. In particular the host
    # performs no extra weighting or change to the terminal arithmetic.
    code = Path(__file__).with_name("gfn_discovery_rotated_transform.cpp").read_text()
    preamble = code[:code.index("struct Correction {")]
    dense = code[code.index("U residue("):code.index("void check(")]
    main = code[code.index("} // namespace\n\nint main()"):]
    main = _replace(main, "bad_root bad_scale omitted_undo prefix sign", "damaged")
    main = _replace(main, "for (const auto& f : cases) check(f,bank[0],rng);", """
    static_assert(std::size(cases)==fields);
    for (int j=0; j<fields; ++j) {
        assert(cases[j].q==primes[j]);
        check(cases[j],bank[0],rng);
    }""")
    check = CHECK
    if split_loads:
        check = _replace(check, "bank.ends[7].plus", "bank.correction[7].plus")
    return preamble+dense+check+main


def check(folder, mode, *, radix=None, generate=sources):
    if radix is None:
        radix = ENDPOINT[mode]
    data = generate(mode, radix)
    layout = data[rounded.LAYOUT]
    for name in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(data[name])
    (folder/"cases.hpp").write_text(cases((radix,)))
    (folder/"replay.hpp").write_text(columns(mode, layout))
    print("Mode, C, layout SHA-256", mode, radix, sha256(layout.encode()).hexdigest(), flush=True)
    binary = folder/"chain"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-x", "c++", "-", "-o", binary], input=source(split_loads="Correction correction[deep]" in layout),
        text=True, check=True, timeout=30)
    run([binary], check=True, timeout=45)
    print("Full-length coefficients", mode, 11*N)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all integrated header checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=tuple(ENDPOINT))
    with TemporaryDirectory() as tmp:
        check(Path(tmp), parser.parse_args().mode)
