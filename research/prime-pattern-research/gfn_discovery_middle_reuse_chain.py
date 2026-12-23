"""Compare the shared-offset middle with serial K through two full-width squares."""

from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_discovery_middle_reuse_t4 import HEADER, Trial
from gfn_discovery_parity_chain import compile_staged, stage
from gfn_discovery_parity_kernel import ROOT, sources
from gfn_discovery_signed_branch import variant
from gfn_five_sources import _replace


def checked_chain():
    """Compare the final carry explicitly and send the wrap witness through both squares."""
    source = (ROOT/"gfn_discovery_parity_chain.cpp").read_text()
    exit_call = "    standalone<3>(work,draws,ordinary,current,next);"
    source = _replace(source, exit_call, exit_call+"""
    // The tiled inverse is consumed. Reuse its storage for the serial exit.
    std::fill(comparison.begin(),comparison.end(),3);
    standalone<3>(reference,draws,work,current,comparison);
    assert(ordinary==work && next==comparison);
    std::cout << "Exit multiplier 3 matched inverse and carried words "
              << 2*fields*length << std::endl;""")
    source = _replace(source, "void witness_wrap(Image& image,",
                      "void witness_wrap(Image& work, const Banks& table, Image& image,")
    source = _replace(source, "witness_wrap(ordinary,", "witness_wrap(work,table,ordinary,")
    source = _replace(source, "    square(inverse);", """    square(inverse);
    edge_columns<false>(work,image,table);
    middle(work,table);
    edge_columns<true>(work,work,table);
    assert(inverse==work);""")
    return _replace(source, "standalone<1>(inverse,draws,image,", "standalone<1>(work,draws,image,")


def replay(folder):
    stage(folder, variant(sources(), "skipped"))
    # Both device entries share the arithmetic and the K bank. Their only
    # difference is a restrict qualifier on one kernel argument.
    header = Trial.payload()[HEADER]
    header = header.replace("parity_", "").replace("folded_transform", "pair_transform")
    (folder/HEADER).write_text(header)

    path = folder/"tiled.hpp"
    tiled = path.read_text()
    tiled = _replace(tiled, '#include "chain.hpp"', f'#include "chain.hpp"\n#include "{HEADER}"')
    start = tiled.index("void middle(")
    end = tiled.index("\nvoid tile(", start)
    middle = tiled[start:end]
    for call in ("run<false,4,512>", "run<false,4,8192>", "run<false,1,131072>",
                 "terminal", "run<true,4,8192>", "run<true,4,512>"):
        assert header.count(f"    {call}(x,q,table,") == 2
        middle = _replace(middle, f"tr::{call}(", f"reuse_transform::detail::{call}(")
    path.write_text(tiled[:start]+middle+tiled[end:])
    unit = folder/"mixed.cpp"
    unit.write_text(checked_chain())
    compile_staged(folder, source=unit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the full-length trajectory checks")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
