"""Stage, verify and price the paired four-slot ring worker."""

import gfn_skip_held_replay as held
import gfn_skip_rotor_sass as standalone
from gfn_skip_rotor_t4 import configuration


MANIFESTS = {
    "one": {"0e521a067ce0a727e2db3a2277fe5ec6e203426e74be23257cc52da439a47610"},
    "four": {"37655dd53480c661c7472a0cf49e6e261129b5d17f320eb01c14d5a8bf03f4cf"},
}
KERNELS = {
    "one": ("dfe5554e380c7e73e3e137393a98dff114ae94ca5344073478dff69053eb54e7", 8896),
    "four": ("1302563ff77f952a0456278ca659e6d9a1b948288d584ddfcef64f86f922b7ca", 8896),
}
reader = held.timing.build_parser(configuration, MANIFESTS)


if __name__ == "__main__":
    held.main(reader, description=__doc__, kernels=KERNELS, arm="flat", verifier=standalone,
              file_count=72)
