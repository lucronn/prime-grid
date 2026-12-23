"""Verify the paired inverse-aligned row trial and price only accepted T4 reports."""

import gfn_skip_held_replay as held
import gfn_skip_weave as standalone
from gfn_skip_weave_t4 import configuration


MANIFESTS = {
    "one": {"876c0ba0a7615f7196499a68b749d46e83e562083cad0e98a2312516dae8ebd2"},
    "four": {"4c0037ae43bd377d5d17ff604d790c01a562ec03034aa6994443a52e2f880e35"},
}
KERNELS = {
    "one": ("13126c9597dbd1cfa2ba72c2cee3fa8aa1898b1c81f6ecec718a366d7731aecc", 9232),
    "four": ("4a292cd57c905d04ba143e3cbc7cab6b139fead6f39eb32bd3108fad7452f4de", 9232),
}
reader = held.timing.build_parser(configuration, MANIFESTS)


if __name__ == "__main__":
    held.main(reader, description=__doc__, kernels=KERNELS, arm="inverse", verifier=standalone,
              file_count=74)
