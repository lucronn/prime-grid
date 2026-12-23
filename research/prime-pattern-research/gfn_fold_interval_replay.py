"""Verify supervised T4 receipts for the combined GFN fold and paired-root interval."""

from functools import partial

import gfn_fixed_interval_replay as fixed
from gfn_fold_interval_t4 import configuration
from gfn_warp_replay import receipt_parser


MANIFESTS = {
    "one": {"504e018cf8b69190b0ca51fb3ee32479dbd482fdd04d5cc04aea7c938f9a1ea7"},
    "four": {"5e37418141d451aead970c27fd83aafa26bc9fe2edf631c12e57b7e68a49a6ef"},
}
parser = receipt_parser(configuration, MANIFESTS)
parser.KERNELS = fixed.sustained.parser.KERNELS + (
    (512, 32, "14fold_transform6detail7columnsILb0E"),
    (512, 32, "14fold_transform6detail7columnsILb1E"),
    (256, 17, "14fold_transform6detail6middleE"),
    (512, 32, "9fold_ring8pipelineILi1EEE"),
    (512, 32, "9fold_ring8pipelineILi3EEE"),
)
parser.measurements = partial(fixed.read_run, reader=parser)


if __name__ == "__main__":
    fixed.main(parser, "Combined fold and paired roots", __doc__)
