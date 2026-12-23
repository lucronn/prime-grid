"""Package or supervise the seven-versus-nine full-width GFN check trial."""

from pathlib import Path

import gfn_live_t4
import gfn_t4


def extended_schedule():
    import gfn_prepare

    # The six existing 64-bit words end 16 bits before our final transition.
    head = gfn_prepare.power(gfn_prepare.D, gfn_prepare.L).head(429)
    gfn_t4.require(head >> 16 == gfn_prepare.prefix(), "different starting prefix")
    words = [(head >> (20*i)) & 0xfffff for i in reversed(range(20))]
    return gfn_prepare.schedule() + (
        "namespace quartet_schedule {\n"
        "constexpr uint32_t coded_words[] = {" + ", ".join(map(str, words)) + "};\n"
        "}\n"
    )


class Trial(gfn_live_t4.Trial):
    name = "gfn-coded"
    driver = Path(__file__).name
    extra = (*gfn_live_t4.Trial.extra, driver)
    files = (*gfn_t4.Trial.files, *extra)
    identity = {"calibration": name, "odd": gfn_t4.ODD}
    success = "PASS CODED"

    @classmethod
    def payload(cls):
        data = super().payload()
        data[gfn_t4.SCHEDULE] = extended_schedule()
        return data

    @staticmethod
    def build(compiler, local_gmp):
        command = gfn_live_t4.Trial.build(compiler, local_gmp)
        command.insert(1, "-DGFN_CODED_TRIAL")
        return command


if __name__ == "__main__":
    gfn_t4.main(Trial, __doc__)
