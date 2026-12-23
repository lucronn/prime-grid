"""Exercise the ordinary front/back substitution on both dense host replays."""

from pathlib import Path
from sys import argv
from tempfile import TemporaryDirectory
from textwrap import indent

from gfn_family_square_link import (
    cases, dense, endpoints, function, index_dispatch, panels, port_data, rounded, specialize,
)
from gfn_five_sources import _replace


ROTATED = "(q==primes[0] || q==primes[1] || q==primes[2])"
ROOT_CHECK = """
    if (!ROTATED) {
        const auto same = [](Root x, Root y) {
            return x.value==y.value && x.quotient==y.quotient;
        };
        const Root one = oriented::encode(1,q);
        for (int i=0; i<8; ++i) {
            for (int half=0; half<2; ++half) {
                const RootTwin front = bank->wings_front[8*half+i];
                assert(same(front.a,one) && same(front.b,bank->first[2+half]));
            }
            const RootTwin back = bank->wings_back[i];
            assert(same(back.a,one) && same(back.b,bank->first[1]));
        }
    }
""".replace("ROTATED", ROTATED)


def plain(data):
    """Select the ordinary butterflies on the host by the exact field predicate."""
    result = data.copy()
    header = data[rounded.LAYOUT]
    original = function(header, "PAIR_INLINE ColumnWords layer0(")
    layer = original
    for side in ("front", "back"):
        start = layer.index("        const RootTwin twin = w->wings_"+side)
        stop = layer.index("\n    }", start)
        special = layer[start:stop]
        assert special.endswith("return x;") and special.count("        wings_") == 8
        branch = "        if "+ROTATED.replace("q==", "U(q)==")+" {\n"
        branch += indent(special, "    ")+"\n        }"
        if side == "front":
            # The argument encodes parent index and three lane bits.
            # column_run shifts its own copy for the following depths.
            branch += "\n        start >>= 3;"
        layer = _replace(layer, special, branch)
    updated = _replace(header, original, layer)
    anchor = "    U octet_weight = 1;"
    result[rounded.LAYOUT] = _replace(updated, anchor, ROOT_CHECK+anchor)
    return result


def verify(mask):
    template = port_data(panels()["public"], False)
    for name, plan in endpoints(mask).items():
        data = plain(index_dispatch(specialize(template, plan), plan))
        print("Endpoint", name)
        with TemporaryDirectory() as work:
            dense(Path(work), plan.radix, data, field_cases=cases((plan.radix,), plan=plan),
                  rotated_test=ROTATED)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    verify(Path(argv[1]))
