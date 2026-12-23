"""Verify and price the separate-wait GFN worker with full paired schedules."""

import gfn_skip_held_replay as held
import gfn_skip_signal as standalone
from gfn_skip_signal_t4 import configuration


MANIFESTS = {
    "one": {"3795c4e6bf8ff96204f05b362c75cb29a7fbb4949e271e9b23e69b87715dd148"},
    "four": {"3b169cf4cd575a86dd8203c8da325ac89a3896b7efe71372418b457a6944e749"},
}
KERNELS = {
    "one": ("08b5906661b89eefa041496522a78b9350eb7d76b057a782397d2f4ddee2edfc", 9264),
    "four": ("3d247c10f8f7a7fb75498fd32033a8f7a28bd75801a0efee45ff56a68ab6edec", 9264),
}
reader = held.timing.build_parser(configuration, MANIFESTS)


if __name__ == "__main__":
    held.main(reader, description=__doc__, kernels=KERNELS, arm="separate", verifier=standalone,
              file_count=73)
