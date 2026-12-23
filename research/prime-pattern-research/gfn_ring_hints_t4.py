"""Compare wide-image streaming hints to duplicate three-slot controls on a free T4."""

from pathlib import Path
import sys

import gfn_ring_rows_t4 as rows
import gfn_t4


def columns(source):
    """Keep original columns intact and duplicate only the wide access instructions."""
    from gfn_five_sources import _replace
    from gfn_ring_stream_kernel import PACKED

    start = source.index("template<bool Inverse, bool Held>\nPAIR_INLINE void ring_columns")
    stop = source.index("__global__ void __launch_bounds__(256,3) middle", start)
    body = _replace(source[start:stop], "void ring_columns", "void hinted_columns")
    for index in range(16):
        src = f"(Inverse ? inside : outside)+{index}*32*input_pitch"
        dst = f"(Inverse ? outside : inside)+{index}*32*output_pitch"
        body = _replace(body, f"S(src[{src}])", f"S(column_read<Inverse>(src+{src}))")
        body = _replace(body, f"dst[{dst}] = U(x.r{index});",
                        f"column_write<Held || !Inverse>(dst+{dst},U(x.r{index}));")
    operators = PACKED[PACKED.index("template<bool Stream>"):]
    return source[:stop]+operators+body+source[stop:]


def hinted_kernel(source):
    """Ordinary cache policy for scratch and roots. Stream the wide image and draws."""
    assert source.count("ring_columns<") == 3
    assert source.count("dither_carry::lift<") == source.count("draws[index]") == 2
    source = source.replace("namespace ring", "namespace row")
    source = source.replace("ring_columns<", "hinted_columns<")
    source = source.replace("dither_carry::lift<", "dither_carry::ring_lift<")
    return source.replace("draws[index]", "__ldcs(draws+index)")


class Trial(rows.Trial):
    name = "gfn-ring-hints-four"
    driver = Path(__file__).name
    files = (*rows.Trial.files, driver)
    identity = {"calibration": name}
    success = "PASS RING HINTS"
    window = 210

    @classmethod
    def payload(cls):
        import gfn_ring_stream_kernel as stream
        from gfn_five_sources import _replace

        data = rows.Trial.payload()
        data[cls.driver] = (gfn_t4.DIR/cls.driver).read_text()
        data[stream.LAYOUT] = columns(data[stream.LAYOUT])
        data[stream.CARRY] = stream.carry(data[stream.CARRY])
        # The row trial supplies the duplicate controls and the midpoint redraw.
        # Replace its entire experimental arm with the original three-slot kernel plus hints.
        data[rows.ROWS] = hinted_kernel(data[stream.KERNEL])
        unit = "gfn_ring_probe.cu"
        data[unit] = _replace(data[unit], rows.Trial.success, cls.success)
        data[gfn_t4.DRIVER] = _replace(data[gfn_t4.DRIVER], "task.stderr[-16000:]", "task.stderr[-64000:]")
        return data


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["--run"]:
        from gfn_inverse_t4 import run_free

        run_free(Trial)
    else:
        gfn_t4.require(not any("--run".startswith(arg) for arg in args if arg.startswith("--")),
                       "use --run alone for a supervised free trial")
        gfn_t4.main(Trial, __doc__)
