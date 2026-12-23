"""Check which parts of the staged middle schedule depend on the chosen radix."""

from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from gfn_discovery_match_t4 import PREPARE, manifest
from gfn_discovery_middle_reuse_sass import SYMBOLS
from gfn_discovery_mont_pair import FUNNEL
from gfn_discovery_parity_extremes import setup
from gfn_dither_columns_ptx import kernel_bodies
from gfn_family_column_extrema import boundary_cases, headers
from gfn_family_column_middle import UNIT
import gfn_family_column_middle_confirm as second
from gfn_family_column_middle_t4 import Trial


ORIENTED = "gfn_parity_oriented.cuh"
EXPECTED = {
    "K": "d03f303f77ecb733ac7d4471bb10fd901ddf7ce45856f9106c28b568bca66a87",
    "N": "eb878c2e8a773624196d0e30f2d22c85ba7aa0982a2adfc791b3ffec89540d0a",
    "B": "a19f0fbe2bffb71de6336730eb94f7d626be1aebe4245b1bb1787a2e7530f8c5",
}
SOURCE = """#include <gfn_skipped_pair_transform.cuh>
#include <gfn_reuse_transform.cuh>
"""


def opaque(text):
    """Remove the physical prime list from device compilation."""
    pattern = (r"constexpr U primes\[\] = \{[0-9, ]+\};\n"
               r"static_assert\(7\*W\(primes\[0\]\) < 2\*\(W\(1\)<<32\)\);")
    changed, count = re.subn(pattern, "extern const U primes[11];", text)
    assert count == 1
    return changed


def check():
    with redirect_stdout(None):
        a, b = Trial.payload(), second.Trial.payload()
    assert manifest(a) == second.FORWARD
    assert manifest(b) == "9a5f1550018e6adaf37a3a4cd61bcc72373e242afd2ddc921c7c5dd52dca735a"
    assert b.keys() - a.keys() == {second.DRIVER}
    assert {name for name in a if b[name] != a[name]} == {UNIT, PREPARE}
    for filename in (UNIT, PREPARE):
        left, right = a[filename].splitlines(), b[filename].splitlines()
        changes = [(x, y) for x, y in zip(left, right, strict=True) if x != y]
        assert len(changes) == 1
        print("Only change in", filename, changes[0])
    base = a[ORIENTED]
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        setup(folder, a)
        with (folder/"cuda_runtime.h").open("a") as header:
            header.write(FUNNEL)
        cases = {"d484": base, "runtime only": opaque(base)}
        for c, plan in boundary_cases().items():
            case = headers(plan)[ORIENTED]
            assert opaque(case) == opaque(base)
            cases[str(c)] = case
        for key, text in cases.items():
            (folder/ORIENTED).write_text(text)
            kernels = {name: (body, ops) for name, body, ops in kernel_bodies(folder, SOURCE)}
            row = []
            for arm, symbol in SYMBOLS.items():
                body, ops = kernels[symbol]
                assert not any(op.startswith("ld.const") for op in ops)
                assert ops["bar.sync"] == ops["bar.warp.sync"] == 2
                assert "primes" not in body
                row.append(ops.total())
                assert sha256(body.encode()).hexdigest() == EXPECTED[arm], arm
            print(key, row, "PTX matches full d484 trial")
        # A live alteration to a field-independent stage must be detected.
        file = folder/"gfn_reuse_transform.cuh"
        altered, count = re.subn(r"const S q = table->first\[0\].value;",
                                 "const S q = table->first[1].value;", file.read_text())
        assert count == 2
        file.write_text(altered)
        kernels = {name: body for name, body, _ in kernel_bodies(folder, SOURCE)}
        for arm, symbol in SYMBOLS.items():
            same = sha256(kernels[symbol].encode()).hexdigest() == EXPECTED[arm]
            assert same == (arm == "K")
        print("Wrong modulus source detected on both altered routines")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable field independence checks")
    check()
