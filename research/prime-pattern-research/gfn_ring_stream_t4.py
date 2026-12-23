"""Time the original and both retimed carry pipelines on one free T4."""

from pathlib import Path
import sys

import gfn_ring_chain_t4 as chain
import gfn_t4


HINTED = "gfn_stream_hinted.cuh"
NORMAL = "gfn_stream_normal.cuh"
DISPATCH = "gfn_stream_dispatch.cuh"


def combined_layout(source):
    """Retain the original unsplit transform and specialize the split cache operators."""
    import gfn_ring_stream_kernel as stream
    from gfn_five_sources import _replace

    start = source.index("template<bool Inverse, bool Held>\nPAIR_INLINE void ring_columns")
    marker = "__global__ void __launch_bounds__(256,3) middle"
    ordinary = source[start:source.index(marker, start)]
    text = _replace(stream.layout(source), marker, ordinary+marker)
    text = _replace(text, "template<bool Before, bool Inverse, bool Held>",
                    "template<bool Before, bool Inverse, bool Held, bool Hints=true>")
    assert text.count("column_read<Inverse>") == text.count("column_write<Held || !Inverse>") == 16
    text = text.replace("column_read<Inverse>", "column_read<Hints && Inverse>")
    return text.replace("column_write<Held || !Inverse>", "column_write<Hints && (Held || !Inverse)>")


def pipelines(original):
    """Both versions use the same compact root table, schedule and scratch."""
    from gfn_ring_stream_kernel import kernel

    text = kernel(original)
    assert text.count("ring_lift<") == text.count("__ldcs(draws+index)") == 2
    assert text.count(",Inverse,Held>(") == 2
    normal = text.replace(",Inverse,Held>(", ",Inverse,Held,false>(")
    normal = normal.replace("ring_lift<", "lift<").replace("__ldcs(draws+index)", "draws[index]")
    return {HINTED: text.replace("namespace ring", "namespace hinted"),
            NORMAL: normal.replace("namespace ring", "namespace normal")}


def connected(source):
    """Change only the internal boundaries of the three-arm timing harness."""
    from gfn_five_sources import _replace

    source = _replace(source, "    auto* scratch = allocate<U>(ring::scratch_words);", """
    stream_resources('R',1,reinterpret_cast<const void*>(hinted::pipeline<1>));
    stream_resources('R',3,reinterpret_cast<const void*>(hinted::pipeline<3>));
    stream_resources('D',1,reinterpret_cast<const void*>(normal::pipeline<1>));
    stream_resources('D',3,reinterpret_cast<const void*>(normal::pipeline<3>));
    auto* scratch = allocate<U>(hinted::scratch_words);
    auto* packed = stream_roots();""")
    source = _replace(source, "0xa5,ring::scratch_words", "0xa5,hinted::scratch_words")
    source = _replace(source, "    check(cudaFree(scratch));",
                      "    check(cudaFree(packed));\n    check(cudaFree(scratch));")
    source = _replace(source, "        void* args[] = {&work,&scratch,&roots,&table};\n", "")
    start = source.index("            if (arm==1 && !last) {")
    exit_start = source.index("            } else {", start)
    exit_end = source.index("                if (!last) {", exit_start)
    ordinary_exit = source[exit_start:exit_end]
    tail = source.index("            }\n        }\n    };", exit_end)
    dispatch = """            if (!last) {
                require(a==1 || a==3,"invalid chain multiplier");
                if (a==3) stream_boundary<3>(arm,work,scratch,roots,packed,table);
                else stream_boundary<1>(arm,work,scratch,roots,packed,table);
"""
    return source[:start]+dispatch+ordinary_exit+source[tail:]


class Trial(chain.Trial):
    name = "gfn-ring-stream-four"
    driver = Path(__file__).name
    files = (*chain.Trial.files, driver, DISPATCH, HINTED, NORMAL)
    identity = {"calibration": name}
    success = "PASS RING STREAM"

    @classmethod
    def payload(cls):
        import gfn_ring_stream_kernel as stream
        from gfn_five_sources import _replace

        data = chain.Trial.payload()
        for name in (cls.driver, DISPATCH):
            data[name] = (gfn_t4.DIR/name).read_text()
        data[stream.LAYOUT] = combined_layout(data[stream.LAYOUT])
        data[stream.CARRY] = stream.carry(data[stream.CARRY])
        data.update(pipelines(data[stream.KERNEL]))
        unit = "gfn_ring_probe.cu"
        includes = '#include "gfn_ring_kernel.cuh"'
        text = _replace(data[unit], includes, includes+f'\n#include "{HINTED}"\n#include "{NORMAL}"')
        harness = "gfn_ring_chain.cuh"
        text = _replace(text, f'#include "{harness}"', f'#include "{DISPATCH}"\n#include "{harness}"')
        data[unit] = _replace(text, chain.Trial.success, cls.success)
        data[harness] = connected(data[harness])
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
