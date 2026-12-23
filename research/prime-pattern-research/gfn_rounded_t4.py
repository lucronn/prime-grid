"""Compare rounded signed GFN roots and the paired incumbent at matching steps."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_pair_t4 as prior
import gfn_t4


DRIVER = Path(__file__).name


def trial_source(source):
    from gfn_five_sources import _replace

    source = source.replace("oriented::Root", "pair_transform::Bank")
    source = _replace(source, "pair_transform::pitch*pair_transform::fields", "pair_transform::fields")
    start = source.index("        double original, revised, left, right;")
    end = source.index("\n    }\n};", start)
    return source[:start]+r"""        double original = 0, revised = 0, left, right;
        double a[4], btime[4];
        int start = 0;
        for (int j=0; j<4; ++j) {
            const int count = j==3 ? plan.count-start : plan.count/4;
            const auto measure_slice = [&](auto& engine) {
                return elapsed([&] {
                    for (int i=start; i<start+count; ++i) engine.step(plan.multiplier[i]);
                },count);
            };
            if (signed_first ^ (j==1 || j==2)) {
                btime[j] = measure_slice(branch);
                a[j] = measure_slice(state.paired);
            } else {
                a[j] = measure_slice(state.paired);
                btime[j] = measure_slice(branch);
            }
            original += a[j]*count;
            revised += btime[j]*count;
            start += count;
        }
        require(start==plan.count,"incomplete slice schedule");
        if (signed_first) {
            b.reference.read(state.six);
            right = branch.audit(b);
            left = b.audit(state);
        } else {
            left = b.audit(state);
            right = branch.audit(b);
        }
        std::printf("MATCH %d %d %d %d %d %.7f %.7f %.7f %.7f %.7f",
                    block,phase,int(signed_first),plan.count,plan.triples,six,
                    original/plan.count,revised/plan.count,left,right);
        for (int j=0; j<4; ++j) std::printf(" %.7f %.7f",a[j],btime[j]);
        std::puts("");"""+source[end:]


def configuration(point):
    original = prior.configuration(point)

    class Trial(original):
        name = "gfn-rounded-"+point
        driver = DRIVER
        files = (*original.files, DRIVER)
        identity = dict(original.identity, calibration=name)

        @staticmethod
        def payload():
            import gfn_rounded as rounded

            data = original.payload()
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            data[rounded.ARITHMETIC] = rounded.arithmetic()
            data[rounded.LAYOUT] = rounded.layout()
            data[prior.TRIAL] = trial_source(data[prior.TRIAL])
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
    else:
        parser = ArgumentParser(add_help=False)
        parser.add_argument("--point", choices=prior.prior.prior.POINTS, default="high")
        args, sys.argv[1:] = parser.parse_known_args()
        POINT = args.point
    gfn_t4.main(configuration(POINT), __doc__)
