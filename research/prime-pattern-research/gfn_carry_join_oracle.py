"""Check the combined centered grid against exact signed and ordinary full-pitch replays."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_carry_mid_ptx as transforms
import gfn_skip_signal_join as grid
from gfn_five_sources import _replace


def columns():
    """Use the ordinary, uncompressed transpose and the unfused integer butterfly."""
    host = grid.front.base.terminal.host(True, row=True)
    start = host.index("template<bool Inverse>\nvoid columns(")
    body = host[start:host.index("\n}", start)+2]
    assert body.count("scalar_run<") == 6
    body = _replace(body, "void columns(", "void centered_columns(")
    return ('#include "gfn_carry_join_oracle.h"\nnamespace reference {\n'
            + body.replace("scalar_run<", "centered_scalar<") + "\n}\n")


INVERSE = """
    std::vector<U> ordinary(fields*length);
    std::vector<uint8_t> old_bits(length);
    int inverse_changes = 0, forward_changes = 0;
    for (bool centered : {false,true}) {
        auto inverse = work;
        for (int j=0; j<fields; ++j) {
            U* words = inverse.data()+j*length;
            if (!centered) {
                reference::columns<true>(words,roots+j);
                continue;
            }
            std::vector<U> baseline(words,words+length);
            reference::columns<true>(baseline.data(),roots+j);
            reference::centered_columns<true>(words,roots+j);
            inverse_changes += reference::aliases(baseline.data(),words,length,roots[j].first[0].value);
        }
"""


FORWARD = """
        for (int j=0; j<fields; ++j) {
            U* words = expected.data()+j*length;
            if (centered) reference::centered_columns<false>(words,roots+j);
            else reference::columns<false>(words,roots+j);
        }
        if (!centered) {
            ordinary = expected;
            old_bits = bits;
        }
    }
    assert(old_bits==bits);
    for (int j=0; j<fields; ++j)
        forward_changes += reference::aliases(ordinary.data()+j*length,expected.data()+j*length,
                                               length,roots[j].first[0].value);
    assert(inverse_changes > 0);
    std::cout << "Different representatives in inverse and next forward "
              << inverse_changes << " " << forward_changes << std::endl;
"""


def chain_harness(code, data):
    """Resume both post-forward images at the middle, then take the ordinary exit."""
    host = grid.front.base.terminal.host(True, row=True)
    start = host.index("void replay(")
    finish = host[start:host.index("\n}", start)+2]
    finish = _replace(finish, "void replay(", "void finish_square(")
    finish = _replace(finish, "    columns<false>(data,w);", "")
    assert "columns<true>(data,w);" in finish
    exit_lanes = grid.front.base.host_exit(data[grid.front.KERNEL])
    helpers = ("namespace reference {\n"+finish+"\n}\n"+exit_lanes
               +'\n#include "gfn_carry_join_chain.h"\n')
    code = _replace(code, "namespace ring {", helpers+"\nnamespace ring {")
    code = _replace(code, "    int inverse_changes", """    chain::Samples samples;
    chain::PackedSquare exact;
    int inverse_changes""")
    code = _replace(code, "expected.data(),bits.data(),draws.data());",
                    """expected.data(),bits.data(),draws.data(),
            [&](int i, const scale_oracle::Big& digit) {
                if (centered) exact.save(i,digit);
            });""")
    code = _replace(code, FORWARD, """
        if (centered) samples.square(expected);
"""+FORWARD)
    return _replace(code, "    assert(work==expected);", """    assert(work==expected);
    chain::check<A>(roots, work, ordinary, next, old_bits, draws, expected, samples, exact);""")


def run(point, arm, *, chain=False, data=None):
    if data is None:
        data = transforms.sources(arm, point)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        code = grid.stage_grid(folder, data, paired_reference=True)
        include = '#include "gfn_skip_scale_oracle.h"'
        code = _replace(code, include, include+"\n"+columns())
        code = _replace(code, """    {
        auto inverse = work;
        for (int j=0; j<fields; ++j) reference::columns<true>(inverse.data()+j*length,roots+j);
""", INVERSE)
        code = _replace(code, """    }
    for (int j=0; j<fields; ++j) reference::columns<false>(expected.data()+j*length,roots+j);
""", FORWARD)
        assert "assert(work==expected);" in code and "assert(next==bits);" in code
        if chain:
            code = chain_harness(code, data)
        source = folder/"check.cpp"
        source.write_text(code)
        grid.joined.run_reference(folder, "center-"+arm, point, data, source)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable source and arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--point", choices=("one", "four"), required=True)
    cli.add_argument("--arm", choices=("both", "ordinary"), default="both")
    cli.add_argument("--chain", action="store_true", help="continue through a second square and paired exit")
    args = cli.parse_args()
    run(args.point, args.arm, chain=args.chain)
