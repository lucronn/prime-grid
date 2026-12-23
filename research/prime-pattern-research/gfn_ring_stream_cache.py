"""Measure how the retimed trace responds to partial bypass of one-use data."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace


MAIN = r"""
int main() {
    check_cache();
    const auto schedule = retimed();
    verify_retimed(schedule,80);
    const Layout records{Plan::records};
    check_lifetime(records);
    for (auto order : {Order::phase,Order::striped}) {
        report("prior",2560,order,8,replay_retimed(schedule,4*mib,order),1);
        narrow_exit = true;
        for (int half : {8,6}) {
            const int capacity = half*mib/2;
            for (bypass = 0; bypass<=4; ++bypass) {
                report("control",bypass,order,half,Boundary{records,Cache(capacity)}.run(order),1);
                report("retimed",bypass,order,half,replay_retimed(schedule,capacity,order),1);
            }
        }
        narrow_exit = false;
        bypass = 0;
    }
}
"""


def source():
    code = Path(__file__).with_name("gfn_warp_ring.cpp").read_text().split("int main(")[0]
    code = _replace(code, "class Cache {", "int bypass = 0;\nbool narrow_exit = false;\nclass Cache {")
    # Select whole logical sectors consistently across reads, stores and both layouts.
    code = _replace(code, "        ++counts.requests;", """        ++counts.requests;
        if ((index<image || index>=draw_base) && index%4<bypass) {
            counts.fills += !write;
            counts.drains += write;
            return;
        }""")
    code = _replace(code, "if (external || task >= held)", "if (external || (!narrow_exit && task>=held))")
    code = _replace(code, "    return work_groups*group_size+((task%ring_size)*rows+row)*2+s;",
                    """    const int slots = narrow_exit ? 4*tasks : ring_size;
    return work_groups*group_size+((task%slots)*rows+row)*2+s;""")
    code = _replace(code, "pair(j,row,!write,write);", "pair(j,row,!write || j>=held,write);")
    return _replace(code, "pair(e.carry*tasks+g,row,false,write);",
                    "pair(e.carry*tasks+g,row,!write && e.carry==tiles-1,write);")+MAIN


def compare(output):
    controls = {}
    for line in output.splitlines():
        role, quarters, order, capacity, issued, fills, drains, total, _ = line.split()
        assert issued == "708.187500"
        assert abs(176+float(fills)+float(drains)-float(total)) < 0.000002
        value = float(total)
        if role == "prior":
            expected = {"phase": 529.953, "striped": 572.018}
            assert abs(value-expected[order]) < .000501
            print("Original retimed", order, value)
            continue
        key = order, int(capacity), int(quarters)
        if role == "control":
            controls[key] = value
            if quarters == "0":
                expected = 360.140625 if order=="phase" and capacity=="4096" else 445.390625
                assert value == expected
            continue
        assert role == "retimed"
        if quarters == "4":
            assert value == 360.3125 and controls[key] == 359.625
        extra = (value-controls[key])*3.2768
        print(*key, controls[key], value, round(extra, 6))
    assert len(controls) == 20


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable cache checks")
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"cache"
        run(["clang++", "-std=c++17", "-O3", "-x", "c++", "-", "-o", binary],
            input=source(), text=True, check=True, timeout=25)
        result = run([binary], text=True, capture_output=True, check=True, timeout=60)
        compare(result.stdout)
