"""Time serialized CUDA stages on synthetic windows, including the new 83-bit range."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run, PIPE
from tempfile import TemporaryDirectory

from gfn_discovery_fingerprint_preflight import BOUNDARIES
from gfn_discovery_fingerprint_t4 import HEADER, configuration, windows
from gfn_discovery_grid_preflight import SERIAL_GATE, serial_source
from gfn_discovery_grid_reference import WIDTH, fold, gate
from gfn_discovery_match_t4 import manifest
from gfn_five_sources import _replace


PRIMARY = "7a059069ec6b715a9e22da0d96075fe17630d05503346bf3126e548bf87f9133"

TIMING = r"""
#include <ctime>
int main() {
    Screen screen;
    __BOUNDARIES__
    screen.run(81,W(3)<<57,width,0);
    screen.run(81,W(3)<<57,width,1);
    const Window selected[] = {__SCHEDULE__};
    for (U panel=0; panel<2; ++panel) {
        for (const Window& window : selected) {
            const U b = window.bits;
            const U first = window.first^panel;
            Result base;
            W checks[2]{};
            for (U slot=0; slot<4; ++slot) {
                const U arm = (slot==0 || slot==3) ? first : 1-first;
                const auto before = std::clock();
                const auto result = screen.run(b,window.start,width,arm);
                const auto ticks = std::clock()-before;
                std::printf("CPU %.9f\n",double(ticks)/CLOCKS_PER_SEC);
                if (slot==0) base = result;
                else require(base==result,"different pass set, keys or hits");
                if (slot<2) checks[arm] = result.checks;
                else require(checks[arm]==result.checks,"repeat mismatch");
            }
        }
    }
}
"""


def measure(data, folder, schedule, *, dispatch=None):
    for name, body in data.items():
        (folder/name).write_text(body)
    (folder/HEADER).write_text("#define FINGERPRINT_SERIAL\n"+data[HEADER])
    if dispatch is None:
        dispatch = _replace(SERIAL_GATE, "if (arm) join<true>", "if (arm) fingerprint::screen")
        dispatch = _replace(dispatch, "else join<false>", "else join<true>")
    source = serial_source(folder, data, dispatch)
    cases = ", ".join(f"{{{bits}, {start}ULL, {order}}}" for bits,start,order in schedule)
    body = TIMING.replace("__BOUNDARIES__", BOUNDARIES).replace("__SCHEDULE__", cases)
    (folder/"trial.cpp").write_text(source+body)
    run(["clang++", "-std=c++17", "-O3", "trial.cpp", "-o", "host"], cwd=folder,
        check=True, timeout=45)
    result = run([folder/"host"], cwd=folder, check=True, text=True, stdout=PIPE, timeout=90)
    return iter(result.stdout.splitlines())


def compare(lines, schedule):
    for arm in range(2):
        assert next(lines).startswith(f"TRIAL 81 {3 << 57} {WIDTH} {arm} ")
    seen = {}
    totals = [[0.,0.],[0.,0.]]
    for panel in range(2):
        for bits, start, first in schedule:
            a = first^panel
            masked, passing = gate(start, WIDTH)
            cpu, wall, checks = [0.,0.], [0.,0.], [0,0]
            for arm in (a, 1-a, 1-a, a):
                row = next(lines).split()
                assert row[:5] == ["TRIAL",str(bits),str(start),str(WIDTH),str(arm)]
                assert list(map(int,row[5:7])) == [masked,len(passing)]
                assert int(row[9],16) == fold(passing)
                assert int(row[8]) == int(row[10],16) == int(row[11],16) == 0
                checks[arm] = int(row[7])
                assert seen.setdefault((start,arm),checks[arm]) == checks[arm]
                label, seconds = next(lines).split()
                assert label=="CPU" and float(seconds)>0 and float(row[12])>0
                cpu[arm] += float(seconds)
                wall[arm] += float(row[12])
            print("Panel, bits, k, passes, checks, CPU and elapsed ratios",
                  panel, bits, start, len(passing), *checks,
                  round(cpu[1]/cpu[0],6), round(wall[1]/wall[0],6))
            for total, costs in zip(totals,(cpu,wall),strict=True):
                for arm in (0,1):
                    total[arm] += costs[arm]
    assert len(seen)==2*len(schedule) and next(lines,None) is None
    for label, (old, new) in zip(("CPU","wall"),totals,strict=True):
        print(label,"seconds, saved %, speedup", *(round(x,8) for x in
              (old,new,100*(1-new/old),old/new)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable every host check")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path, help="Existing frozen primary source archive")
    cli.add_argument("--replication", action="store_true", help="Use all 16 fresh windows")
    args = cli.parse_args()
    trial = configuration(0)
    payload = ({key: (args.source/key).read_text() for key in trial.files}
               if args.source else trial.payload())
    assert manifest(payload)==PRIMARY
    schedule = windows(1) if args.replication else [
        item for item in windows(0) if item[0] in (71,75,79,83)]
    assert len(schedule) == (16 if args.replication else 5)
    with TemporaryDirectory() as temp:
        compare(measure(payload, Path(temp), schedule), schedule)
