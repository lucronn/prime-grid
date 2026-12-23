"""Replay the staged byte columns at full size, including both carry directions."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_discovery_byte_resident as trial
from gfn_discovery_parity_chain import compile_staged, stage
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_parity_kernel import ROOT, kernel, sources
from gfn_discovery_signed_branch import variant
from gfn_five_sources import _replace


def check_signed_pairs():
    """Check integer negation after packing, including the asymmetric low byte."""
    count = ties = 0
    for q in PRIMES:
        for inverse in (False, True):
            panels = trial.coefficients(q, inverse)
            for k in (0, 1):
                positive, negative = panels[2+k], panels[4+k]
                for low in range(0, 8, 2):
                    columns = positive[low:low+2] + negative[low:low+2]
                    for a, b, c, d in zip(*columns, strict=True):
                        assert all(-128 <= byte < 128 for byte in (a, b, c, d))
                        assert a + 256*b == -(c + 256*d)
                        if a == -128:
                            assert c == -128 and b + d == 1
                            ties += 1
                        count += 1
    assert count == 64 * 2 * 2 * 4 * 16 and ties > 0
    # Two independent 16-term packed sums, added or subtracted in signed int32.
    assert 2 * 16 * 255 * 128 * 257 < 1 << 31
    print("Opposite private coefficients and low-byte -128 cases", count, ties, flush=True)


def prepare(folder, *, four=False):
    data = trial.sources(four=four)
    products = data[trial.FAN].count("product<")
    assert products == (4 if four else 6)
    print("Matrix products per output pair", products, flush=True)
    scalar = variant(sources(), "skipped")
    assert data[trial.PLAN].startswith(scalar[trial.PLAN])
    for name in (kernel.CARRY, "gfn_discovery_direct_exit.cuh"):
        assert data[name] == scalar[name]
    scalar[trial.PLAN] = data[trial.PLAN]
    scalar[kernel.RING] = data[trial.RING].replace("folded_ring", "ring")
    stage(folder, scalar)
    for name in (trial.FAN, trial.HEADER, trial.PANELS, trial.LAYOUT,
                 "gfn_parity_oriented.cuh", "gfn_parity_dither_ntt.h", "gfn_family_column.inc",
                 "gfn_reuse_transform.cuh", "gfn_discovery_boundary.cuh",
                 "gfn_discovery_boundary_tables.h"):
        (folder/name).write_text(data[name])

    cooperative = folder/"cooperative_host.hpp"
    cooperative.write_text(_replace(cooperative.read_text(), "advance<A>(", "advance<A,true>("))

    # Retain the existing serial K and signed outer edges. Execute the B
    # middle with the same packed banks that supply the staged columns.
    path = folder/"tiled.hpp"
    tiled = path.read_text().split("template<int A>\nvoid boundary(")[0]
    begin = tiled.index("void middle(")
    body = _replace(tiled[begin:], "const Banks& table", "const std::vector<folded_transform::Bank>& table")
    for call in ("run<false,4,512>", "run<false,4,8192>", "run<false,1,131072>",
                 "terminal", "run<true,4,8192>", "run<true,4,512>"):
        body = _replace(body, f"tr::{call}(", f"reuse_transform::detail::{call}(")
    path.write_text(tiled[:begin] + body + "} // namespace\n")

    # Keep the analytical oracle, transfer fault controls and sparse witness
    # checker independent of the shuffled schedule and the tensor implementation.
    reference = (ROOT/"gfn_discovery_parity_chain.cpp").read_text().split("int main() {")[0]
    reference = reference[:reference.index("void witness_wrap(")] + reference[reference.index("void populate("):]
    (folder/"checks.hpp").write_text(reference)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--four", action="store_true", help="Subtract the packed private sums")
    args = parser.parse_args()
    check_signed_pairs()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        prepare(folder, four=args.four)
        compile_staged(folder, source=Path(__file__).with_suffix(".cpp"))
