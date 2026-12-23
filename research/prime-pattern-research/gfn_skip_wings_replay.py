"""Verify both unconditional column workers and compare matched T4 trials."""

from functools import partial

import gfn_skip_root_replay as root
from gfn_skip_wings_t4 import configuration
from gfn_warp_replay import receipt_parser


MANIFESTS = {
    "one": {"86b6a937fbb887c26c61c0dbc1adc75eb75b61934b403c2797da78d8bcb32b2a"},
    "four": {"cbd0aeeda681102f0ad086a437ec5ec398bcc1ed1b23c6f3a405ed3fbe691ec3"},
}
# Extracted from the independently compiled and disassembled five-kernel builds.
KERNELS = {
    "one": ("d1d2436d6672ae615192e4ecf7c49ad3dccc261cf7dfc71dd78acd4df4b7eef1", 9344),
    "four": ("d7ff7cee0fb4d6397c118c56f3dd8cd7a299f81c76462eb372d249fffb7acb55", 9344),
}
parser = receipt_parser(configuration, MANIFESTS)
parser.KERNELS = root.parser.KERNELS
parser.measurements = partial(root.slope.baseline.read_run, reader=parser)


if __name__ == "__main__":
    root.main(parser, KERNELS, wings=True, description=__doc__)
