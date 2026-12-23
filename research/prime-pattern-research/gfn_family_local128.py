"""Run the 128-row host experiment against the staged B transform."""

from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_discovery_middle_reuse import variant
from gfn_discovery_middle_reuse_t4 import HEADER, Trial
from gfn_discovery_parity_chain import compile_staged
from gfn_discovery_parity_kernel import ROOT, rounded, sources
from gfn_discovery_resident import prepare_host
from gfn_discovery_shift_slice import host_layout
from gfn_five_sources import _replace


def replay(folder):
    prepare_host(folder, False, "four")
    candidate = variant(sources(), "skipped_negate")
    (folder / rounded.LAYOUT).write_text(host_layout(candidate[rounded.LAYOUT]))
    # Staged B uses the K columns, but the shared-offset arithmetic inside
    # its middle. Source those six operations from the actual trial header.
    header = Trial.payload()[HEADER]
    header = header.replace("parity_", "").replace("folded_transform", "pair_transform")
    (folder / HEADER).write_text(header)
    path = folder / "tiled.hpp"
    tiled = path.read_text()
    start = tiled.index("void middle(")
    end = tiled.index("\nvoid tile(", start)
    body = tiled[start:end]
    for call in ("run<false,4,512>", "run<false,4,8192>", "run<false,1,131072>",
                 "terminal", "run<true,4,8192>", "run<true,4,512>"):
        body = _replace(body, f"tr::{call}(", f"reuse_transform::detail::{call}(")
    tiled = tiled[:start]+body+tiled[end:]
    path.write_text(_replace(tiled, '#include "chain.hpp"', f'#include "chain.hpp"\n#include "{HEADER}"'))
    compile_staged(folder, source=ROOT / "gfn_family_local128.cpp")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the host replay")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
