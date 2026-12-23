"""Compare split and original cooperative schedules over complete checked intervals."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_ring_campaign_t4 as campaign
import gfn_t4


DRIVER = Path(__file__).name
WARMUP = 4
ROUNDS = 12


INTERVAL = r"""
#include "gfn_warp_sensor.cuh"

// Both cooperative engines must agree bitwise. The paired engine can use a
// different representative and was checked separately against the six fields.
void check_octets(U* input, SoakImage reference, U* alarm, const char* message) {
    const SoakImage actual{input,input,input};
    const SoakImage expected{reference.octet,reference.vector,reference.octet};
    check_image(actual,expected,alarm,message);
}

// Use the same input, work, scratch, roots and draw addresses for both arms.
// Each complete timing starts after a checked restore and has one signed exit.
void interval_pair(Phase& current, Boundary& boundary, SoakImage start,
                   SoakImage finish, int round, int phase) {
    std::vector<U> multipliers;
    int triples = 0;
    for (int block=0; block<4; ++block) {
        const Block plan(phase,block);
        multipliers.insert(multipliers.end(),plan.multiplier,plan.multiplier+plan.count);
        triples += plan.triples;
    }
    const int count = phase ? 1537 : 1584;
    require(multipliers.size()==count,"incomplete interval");
    constexpr int order[] = {0,1,1,0, 0,1,1,0,1,0,0,1};
    const int first = order[round]^phase^(1-DITHER_REVERSE);
    std::printf("REPLAY %d %d %d %d\n",round,phase,count,triples);
    double rates[2] = {};
    for (int slot=0; slot<2; ++slot) {
        const int arm = first^slot;
        auto* measure = arm ? split_slice : ring_slice;
        auto& engine = current.octet;
        check(cudaMemcpy(engine.input,start.octet,bytes,cudaMemcpyDeviceToDevice));
        check_octets(engine.input,start,boundary.alarm,"interval restore failed");
        rates[arm] = measure(engine,current.scratch,multipliers.data(),count);
        check_octets(engine.input,finish,boundary.alarm,"continuous interval mismatch");
    }
    std::printf("INTERVAL %d %d %.7f %.7f\n",first,count,rates[0],rates[1]);
    std::printf("MATCH %d %d\n",round,phase);
}
"""


def configuration(point):
    baseline = campaign.configuration(point)

    class Trial(baseline):
        name = "gfn-ring-interval-"+point
        driver = DRIVER
        files = (*baseline.files, DRIVER)
        identity = dict(baseline.identity, calibration=name)
        success = "PASS RING INTERVAL"
        window = 780

        @staticmethod
        def payload():
            from gfn_five_sources import _replace

            data = baseline.payload()
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            data["gfn_pair_trial.cu"] = _replace(data["gfn_pair_trial.cu"], baseline.success, Trial.success)
            # The last plain reference slice takes 65 steps instead of 64.
            common = "gfn_pair_common.cuh"
            data[common] = _replace(data[common], "count(phase ? 384 : 396)",
                                    "count(phase ? 384+(index==3) : 396)")
            data["gfn_warp_cross.cuh"] = INTERVAL
            soak = "gfn_warp_soak.cuh"
            text = _replace(data[soak], "if (block==3) copy_image(snapshot(phase,0)",
                            "if (block==0) copy_image(snapshot(phase,0)")
            text = _replace(text, "round<20;", f"round<{ROUNDS};")
            text = _replace(text, "phase = j^DITHER_REVERSE;", "phase = j^(round&1)^DITHER_REVERSE;")
            data[soak] = _replace(text, "four_way(current,Block(phase,3),boundary,",
                                  "interval_pair(current,boundary,")
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        parser.add_argument("--point", choices=("one", "four"), required=True)
        mode = parser.add_mutually_exclusive_group()
        mode.add_argument("--run", action="store_true", help="one supervised free T4")
        mode.add_argument("--status", action="store_true", help="read Colab usage only")
        mode.add_argument("--verify", nargs="?", const="", metavar="ATTEMPT")
        args = parser.parse_args()
        trial = configuration(args.point)
        if args.run:
            from gfn_inverse_t4 import run_free
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else []
            if args.verify is not None:
                sys.argv[1:] = ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
