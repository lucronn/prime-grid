"""Audit the direct rectangular conversions against the measured T4 control."""

import gfn_skip_direct as standalone
import gfn_skip_held_replay as held
from gfn_skip_direct_t4 import configuration


MANIFESTS = {
    "one": {"382686e03f7b6cdcc43e75f498fc799dd6d896140c7b61be5c31ca09049fb048"},
    "four": {"91a52884835cd8b2ca41f4127dbad03cbb0ad2a373db7528c2d0941a7e28e2fb"},
}
KERNELS = {
    "one": ("4cc4c1a5bb1659a71d6c2ab11f865adcbe0dc84ae5a0628e152239d7b67810b7", 8808),
    "four": ("9bde97deb08c970c8bbe875e6191b7d2ea72b9e4dbbbeaef900b5984ef5fe0ad", 8808),
}
EDGES = {
    "one": "17932e3f47269e1e74bb93dcc90d2adcfc8ff7b46fcdf48e6b496dc370946391",
    "four": "f2f0ac2406738c5a94a32888656ea3919d58f9f0f6ef4c33540365898a3e4261",
}
reader = held.timing.build_parser(configuration, MANIFESTS)


if __name__ == "__main__":
    held.main(reader, description=__doc__, kernels=KERNELS, arm=standalone.SELECTED,
              verifier=standalone, file_count=75, edges=EDGES, edge_sites=3784)
