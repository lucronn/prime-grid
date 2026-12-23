"""Check both centered workers and replay their independent T4 receipts."""

import gfn_carry_join_native as native
import gfn_skip_held_replay as held
from gfn_carry_join_t4 import configuration


MANIFESTS = {
    "one": {"cc906f89b95a0b944847e2942dae6c335c5060d85b0922cd7c2e97e9ed1f7a24"},
    "four": {"7260257ddade1acc46f1cb2e7a599e8a8a9008deca8294e5f2adce87ad369cfc"},
}
KERNELS = {
    "one": ("dc18d78d3985be3cbf1d9dd9c5c078c9cf7295faf6a523ae4a4575aac5725d25", 8008),
    "four": ("a42a053d89091fed15962699f36c2ae7fc698ca4360505e8c3a5732eea088b49", 8008),
}
EDGES = {
    "one": "144070dd28ad185575249990a6298a8362e171a4a4f174e0ee1063516027b81c",
    "four": "cb4e882dcdbbd1e69eb90c6c2874a2bc98a680ca3bda042c9e23c59554be6016",
}
reader = held.timing.build_parser(configuration, MANIFESTS)


if __name__ == "__main__":
    held.main(reader, description=__doc__, kernels=KERNELS, arm="both", verifier=native,
              file_count=78, edges=EDGES, edge_sites=3592)
