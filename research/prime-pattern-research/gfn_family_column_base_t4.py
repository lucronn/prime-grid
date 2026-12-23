"""Compare hoisted, paired column exchanges against S and K on the d=484 composite."""

from pathlib import Path
import sys
from unittest.mock import patch

import gfn_family_column_pairs_t4 as harness
from gfn_family_column_pairs_t4 import Trial as PairedTrial, pilot, repeat
import gfn_t4


DRIVER = Path(__file__).name
SEED = 20261222913
EXPECTED = {
    **harness.EXPECTED,
    "S1": "921e02a8dc4d9f88db5fc922e9de2946c3ef424f4b74d69accf924b52b379998",
    "S3": "b717c80f991e7af10771f3f359d0004a8cdf8f0b1165f3b9eeb24f87761f1cce",
}


def hardware(profiles, log):
    registers = pilot.resources(log)
    gfn_t4.require({k: v["digest"] for k, v in profiles.items()} == EXPECTED, "kernel change")
    for key, profile in profiles.items():
        gfn_t4.require(registers[key] == {"K": 64, "D": 60, "S": 62}[key[0]], "register change")
        gfn_t4.require(profile["ops"]["LDG.E.U8.SYS"] == 4, "byte loads")
    return registers


class Trial(PairedTrial):
    name = "gfn-family-column-base"
    driver = DRIVER
    identity = dict(PairedTrial.identity, calibration=name, seed=SEED, arms=["global", "staged", "BP"])
    files = (*PairedTrial.files, DRIVER)

    @staticmethod
    def payload():
        from gfn_family_column import rounded, sources_for
        from gfn_family_column_base import transform
        from gfn_family_column_pairs import transform as paired
        from gfn_five_sources import _replace

        data = PairedTrial.payload()
        original = repeat.typed_copy(sources_for("S")[rounded.LAYOUT])
        assert data[rounded.LAYOUT] == paired(original, "P")
        data[rounded.LAYOUT] = transform(original, "BP")
        unit = pilot.parent.UNIT
        data[unit] = _replace(data[unit], f"{harness.SEED}ULL", f"{SEED}ULL")
        data[DRIVER] = Path(__file__).read_text()
        data[gfn_t4.DRIVER] = _replace(
            data[gfn_t4.DRIVER], "from gfn_family_column_pairs_t4 import hardware, repeat",
            "from gfn_family_column_base_t4 import hardware, repeat")
        return data


def preflight(data):
    def check(kernels, *, typed):
        assert typed
        found = set()
        for name, (body, ops) in kernels.items():
            if "pipeline" not in name:
                continue
            key = pilot.identify(name)
            found.add(key)
            assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
            assert ops["bar.warp.sync"] == 1 and ops["shfl.sync.bfly.b32"] == 16
            assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
            assert ops["bar.sync"] == ops["ld.const.b32"] == 1+int(key[0] != "K")
            print(key, "PTX", ops.total())
            assert ops.total() == {"K": 2549, "D": 2590, "S": 2477}[key[0]]
            if key[0] in "DS":
                n = 8 if key[0] == "S" else 0
                assert ops["ld.shared.v2.b32"] == 7+n and ops["ld.shared.b32"] == 35-2*n
                assert ops["st.shared.v2.b32"] == 2+n and ops["st.shared.b32"] == 33-2*n
        assert found == set(EXPECTED)

    with patch("gfn_family_column.check_pipelines", check):
        pilot.preflight(data, Trial, typed=True)


if __name__ == "__main__":
    if "--remote" in sys.argv or "--status" in sys.argv:
        gfn_t4.main(Trial, __doc__)
    else:
        # Reuse the unchanged balance guard, source binding, image checks and scoring.
        with patch.multiple(harness, Trial=Trial, hardware=hardware, preflight=preflight):
            harness.main()
