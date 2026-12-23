"""Validate and price folded lane-address workers and independent T4 receipts."""

import gfn_skip_compact as standalone
import gfn_skip_held_replay as held
from gfn_skip_compact_t4 import configuration


MANIFESTS = {
    "one": {"76be0913dacc3421bb82cc1af902395611dcd1344756662bc0571273a5c4d9e5"},
    "four": {"a830f4b4e5e907cb272edab6c8a330fdaac6fddfe6694a1d6c8e203c49aabad8"},
}
KERNELS = {
    "one": ("57ea454cbf4504ff859c5bde9d9b50f7cb08bd53e230f18ec14cdba30383775e", 8216),
    "four": ("2f62148c9d882d84acbad102e9d260b05b381b41b629692b4868bafebfd59012", 8216),
}
EDGES = {
    "one": "aabb8429e813653d8035aea15f642bb5e1ac55518414f0e5e1dd1b6c65696893",
    "four": "169f942acc5f811b77d29373128dd3103e52f09893acd9c2c6e22c5da3eadbbb",
}
reader = held.timing.build_parser(configuration, MANIFESTS)


if __name__ == "__main__":
    held.main(reader, description=__doc__, kernels=KERNELS, arm=standalone.SELECTED,
              verifier=standalone, file_count=77, edges=EDGES, edge_sites=3672)
