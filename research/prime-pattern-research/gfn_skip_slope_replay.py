"""Verify compact parity row interval receipts at matched cost and discovery odds."""

from functools import partial

import gfn_skip_interval_replay as baseline
from gfn_skip_slope_t4 import configuration
from gfn_warp_replay import receipt_parser


MANIFESTS = {
    "one": {"a72f99a86f7f21162edc5df83d0a9c484e756a65df3358392ea5f037f0f99d34"},
    "four": {"d288cd633cdad3bd3235ece659cadcd3541ffc1deda959a24134831a6710b55a"},
}
# Independent disassembly of the five kernels in each row-layout build.
ROW_KERNELS = {
    "one": ("9c65aedc5a0c493f539ac651932065c97f190a7b352961ed76f8e8e76f7fe989", 9720),
    "four": ("9cc4f924c7d3c84a423098110178749b3310c246f080c4c424fc713fe288dc26", 9720),
}
parser = receipt_parser(configuration, MANIFESTS)
# The regular ring uses 32 KiB. The two exit kernels store a single slope
# word, eleven field words and a parity word per lane.
parser.KERNELS = tuple((threads, 13 if index in (15, 16) else kib, prefix)
                       for index, (threads, kib, prefix) in enumerate(baseline.parser.KERNELS))
parser.measurements = partial(baseline.read_run, reader=parser)


if __name__ == "__main__":
    baseline.main(parser, __doc__)
