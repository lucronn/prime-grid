"""Build the matched ordinary and one-wave generalized Fermat screens."""

from array import array
from pathlib import Path
from random import Random
import sys

import gfn_progression_t4 as original
import gfn_t4


DRIVER = Path(__file__).name
BANDS = range(73, 85)
WIDTH = 1 << 22
CASE = "gfn_wave_case.py"
HEADER = "gfn_wave_plan.h"


def windows(run):
    rng = Random(202612212810+run)
    raw = []
    for band in (*BANDS, 81, 82, 83, 84):
        first = 1 << (band-25)
        stop = first+first//4 if band == 84 else 2*first
        raw.append((band, WIDTH*rng.randrange(first//WIDTH, stop//WIDTH)))
    rng.shuffle(raw)
    assert len(set(raw)) == len(raw)
    for index, (band, start) in enumerate(raw):
        yield band, start, (index+run) % 2


def header(run):
    from gfn_group_seeds import schedule

    plan, *_ = schedule()
    table_bytes = 2*283076
    words = array("I", plan[:-table_bytes])
    checksum = 0
    for value in array("H", plan[-table_bytes:]):
        checksum = ((checksum ^ value)*1099511628211) % (1 << 64)
    codes = ",".join(map(str, words))
    starts = ",\n".join(f"    {{{b},{k}ULL,{arm}}}" for b,k,arm in windows(run))
    return f"""static const U wave_words[] = {{{codes}}};
static const W wave_table_hash = {checksum}ULL;
struct Window {{ U band; W start; U arm; }};
static const Window windows[] = {{
{starts}
}};
"""


TIMINGS = r"""
    resources("gate",gate<false>,256);
    resources("inverse",gate<true>,256);
    resources("join",join,threads);
    resources("wave",wave_join<false>,threads);
    resources("transfer",wave_join<true>,threads);
    Screen screen;
    const auto ordinary = Clock::now();
    screen.wave_data = upload_wave();
    const auto ready = Clock::now();
    std::printf("SETUP %.9f %.9f\n",std::chrono::duration<double>(ordinary-begin).count(),
                std::chrono::duration<double>(ready-ordinary).count());
    for (U b=73; b<=84; ++b) {
        for (U arm : {0u,1u}) screen.run(b,W(1)<<(b-25),width,arm,fixtures[b-73]);
    }
    for (U b : {45u,46u}) {
        for (U arm : {0u,1u}) screen.run(b,W(1)<<(b-25),U(1)<<(b-25),arm);
    }
    for (U arm : {0u,1u}) screen.run(83,W(13)<<55,large,arm);
    for (auto row : windows) {
        for (U arm : {row.arm,1-row.arm,1-row.arm,row.arm})
            screen.run(row.band,row.start,large,arm);
    }
"""

DISPATCH = r"""            if (!arm) {
                join<<<n,threads>>>(positions,plans,parameters,out,records,control,audit);
            } else if (transfer) {
                wave_join<true><<<n,threads>>>(positions,wave_data,parameters,out,records,control,audit);
            } else {
                wave_join<false><<<n,threads>>>(positions,wave_data,parameters,out,records,control,audit);
            }"""

FINGERPRINT = r"""
        // Check the full pass list outside the measured path, including repeats.
        std::vector<W> passed(n);
        if (n) check(cudaMemcpy(passed.data(),positions,n*sizeof(W),cudaMemcpyDeviceToHost));
        std::sort(passed.begin(),passed.end());
        W digest = 0;
        for (U i=0; i<n; ++i) {
            require(start<=passed[i] && passed[i]<start+length && (!i || passed[i-1]<passed[i]),
                    "bad pass set");
            digest = fold(digest,passed[i]);
        }
        std::printf("PASSES %u %u %u %016llx\n",arm,masked,n,Print(digest));
"""


def instrument(data):
    """Preserve the archived kernel sources and specialize the generated trial only."""
    from gfn_five_sources import _replace

    gate = data["gfn_progression_gate.cuh"]
    gate = _replace(gate, "__global__ void gate(", "template<bool Inverse>\n__global__ void gate(")
    gate = _replace(gate, "if (gate_detail::euler(k))",
                    "if (Inverse ? inverse_gate::passes(k) : gate_detail::euler(k))")
    data["gfn_progression_gate.cuh"] = '#include "gfn_inverse_gate.cuh"\n'+gate

    unit = data["gfn_progression.cu"]
    unit = _replace(unit, "#include <algorithm>",
                    '#include <algorithm>\n#include <cstring>\n#include "gfn_group_seeds.h"')
    unit = _replace(unit, "struct Screen {",
                    '#include "gfn_wave.cuh"\nstruct Screen {\n    WaveTables* wave_data = nullptr;')
    unit = _replace(unit, "U length, Fixture control={}", "U length, U arm, Fixture control={}")
    unit = _replace(unit, "        const bool transfer = b==41 || b==42;\n", "")
    unit = _replace(unit, "        const U blocks = length/width;", """        const U blocks = length/width;
        const bool transfer = b==45 || b==46;
        require(transfer || (b>=73 && b<=84),"wave width");""")
    launch = "gate<<<blocks,256>>>(rows,row_count,start,counts,used,positions,length);"
    unit = _replace(unit, launch, "if (arm && !transfer) "+launch.replace("gate<","gate<true><")+
                    "\n        else "+launch.replace("gate<","gate<false><"))
    unit = _replace(unit, "            join<<<n,threads>>>(positions,plans,parameters,out,records,control,audit);",
                    DISPATCH)
    unit = _replace(unit, "        }\n    }\n};\n\ntemplate<typename Kernel>",
                    "        }"+FINGERPRINT+"    }\n};\n\ntemplate<typename Kernel>")
    start = unit.index('    resources("gate",')
    stop = unit.index('    std::printf("WALL', start)
    data["gfn_progression.cu"] = _replace(unit[:start]+TIMINGS+unit[stop:], "PASS PROGRESSION",
                                          "PASS WAVE")


def configuration(run):
    if run not in (0, 1):
        raise ValueError("expected run 0 or 1")

    class Trial(original.Trial):
        name = "gfn-wave-"+str(run)
        driver = DRIVER
        files = (*original.Trial.files, DRIVER, CASE, HEADER, "gfn_wave.cuh",
                 "gfn_inverse_gate.cuh", "gfn_group_seeds.h")
        identity = {"calibration": name}
        success = "PASS WAVE"
        window = 150

        @classmethod
        def payload(cls):
            data = original.Trial.payload()
            for name in cls.files:
                if name not in data and name not in (HEADER, CASE):
                    data[name] = (gfn_t4.DIR/name).read_text()
            data[HEADER] = header(run)
            data[CASE] = f"RUN = {run}\n"
            instrument(data)
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_wave_case import RUN

        gfn_t4.main(configuration(RUN), __doc__)
    else:
        from argparse import ArgumentParser

        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        parser.add_argument("--replication", action="store_true")
        modes = parser.add_mutually_exclusive_group()
        modes.add_argument("--run", action="store_true")
        modes.add_argument("--status", action="store_true")
        args = parser.parse_args()
        trial = configuration(int(args.replication))
        if args.run:
            from gfn_inverse_t4 import run_free

            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else []
            gfn_t4.main(trial, __doc__)
