"""Run or replay one zero-balance T4 comparison of eight independent K middle passes."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from math import comb, isfinite, prod
from pathlib import Path
from statistics import median
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_t4


DRIVER = Path(__file__).name
UNIT = "gfn_family_batch.cu"
HEADER = "gfn_pair_transform.cuh"
FIXTURES = "gfn_family_fixtures.h"
ORDERS = ("KGID", "GDKI", "DIGK", "IKDG")
JOBS = 8
WORDS = 11 << 21
STRIDE = WORDS+129*32
REPEATS = 4


def fixtures():
    from gfn_discovery_parity_grid import HIGH, LOW, PRIMES, RATIO, T, VARIABLE
    from gfn_family_power import CORE, LINE

    same = [q for q in VARIABLE if CORE % q == 0]
    assert prod(same) == CORE
    lines = []
    for label, common in (("same",11), ("mixed",9)):
        groups = []
        for j in range(JOBS):
            varied = [VARIABLE[t] for t in (0,2,14,15+j,30-j)]
            group = (same if common == 11 else varied) + list(PRIMES[:6])
            s = prod(group[:5])
            d = LINE[j]
            assert len(set(group)) == 11 and LOW <= s*d <= HIGH and RATIO*d*d*s <= T
            groups.append(group)
        assert len(set.intersection(*map(set,groups))) == common
        assert len(set.union(*map(set,groups))) == common+JOBS*(11-common)
        values = ",\n".join(", ".join(str(q) for q in group) for group in groups)
        lines.append(f"constexpr unsigned {label}_fields[88] = {{\n{values}\n}};\n")
    return "".join(lines)


def transform(source):
    """Keep every arithmetic operation. Replace only the block address calculation."""
    from gfn_five_sources import _replace

    begin = source.index("__global__ void __launch_bounds__(256,3) middle(")
    end = source.index("\n#endif\n} // namespace detail",begin)
    kernel = _replace(source[begin:end], " middle(", " batch(")
    kernel = _replace(kernel, "const int field = blockIdx.y;", "const Route route = schedule[blockIdx.y];")
    kernel = _replace(kernel, "physical_row(blockIdx.x)", "physical_row(blockIdx.z*gridDim.x+blockIdx.x)")
    kernel = _replace(kernel, "((permuted/32)*fields+field)*16384", "route.offset+(permuted/32)*fields*16384")
    kernel = _replace(kernel, "roots+field", "roots+route.bank")
    return source[:end]+"""
struct alignas(8) Route { U offset, bank; };
__constant__ Route schedule[88];
"""+kernel+source[end:]


class Trial(gfn_t4.Trial):
    name = "gfn-family-batch-eight"
    driver = DRIVER
    identity = dict(calibration=name, orders=list(ORDERS), jobs=JOBS, repeats=REPEATS)
    files = (DRIVER, gfn_t4.DRIVER, UNIT, HEADER, FIXTURES, "gfn_oriented.cuh", "gfn_dither_ntt.h")
    needs_gmp = False
    window = 105
    success = "PASS FAMILY BATCH"

    @staticmethod
    def build(compiler, local_gmp):
        gfn_t4.require(compiler in gfn_t4.COMPILERS and not local_gmp,"unexpected host build")
        return ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75",
                "-Xptxas=-v", "-o", "check", UNIT]

    @staticmethod
    def payload():
        from gfn_discovery_centered_pair import variant
        from gfn_discovery_parity_kernel import sources

        base = variant(sources(),"skipped")
        data = {n:(gfn_t4.DIR/n).read_text() for n in (DRIVER,gfn_t4.DRIVER,UNIT)}
        data.update({key:base[key] for key in ("gfn_oriented.cuh","gfn_dither_ntt.h")})
        data[HEADER] = transform(base[HEADER])
        data[FIXTURES] = fixtures()
        return data


def bounds():
    from gfn_discovery_prefix42 import limits

    # After no further batch with t common variables can be removed,
    # at most seven jobs remain containing any given t-subset.
    quota = 1_582_313
    blocks = [n for n,_ in limits(quota)]
    assert blocks == [100_000]*15+[82_313]
    for t in (3,2,1,0):
        maximum = (JOBS-1)*comb(58,t)//comb(5,t)
        guaranteed = sum(max(0, (n-maximum+JOBS-1)//JOBS)*JOBS for n in blocks)
        threshold = .01*95_411.991247*31_557_600_000_000/(guaranteed*312_013_152)
        print("Shared fields, maximum remainder/block, jobs guaranteed, 1% microseconds",
              t+6, maximum, guaranteed, round(threshold,6))


def preflight(data):
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_middle_nine_map import check_masks, check_source
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, WARP
    from gfn_dither_columns_ptx import kernel_bodies

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for filename, source in data.items():
            (folder/filename).write_text(source)
        check_source(folder/HEADER)
        check_masks()
        worker = f"""from gfn_family_batch import Trial
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert Trial.build('g++',False) == {Trial.build('g++',False)!r}
"""
        run([sys.executable,"-B","-E","-S","-c",worker],cwd=folder,check=True,timeout=10)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS)
        run([CLANG,"-std=c++17","-I.","-x","cuda","--cuda-gpu-arch=sm_75",
             "-nocudainc","-nocudalib","-fsyntax-only",UNIT],cwd=folder,check=True,timeout=30)
        kernels = list(kernel_bodies(folder, f"#include <{UNIT}>\n"))
        assert len(kernels) == 6
        for label in ("middle","batch"):
            body, = [ops for symbol,_,ops in kernels if label in symbol]
            print(label, "virtual visits, barriers, global stores",sum(body.values()),
                  body["bar.sync"],body["st.global.b32"])
            assert body["bar.sync"] == body["bar.warp.sync"] == 2
            assert body["st.global.b32"] == 16
            assert body["ld.const.v2.b32"] == (label == "batch")
            assert body["ld.global.v4.b32"] == 28

    import numpy as np

    # The tile and row mask permutations have the same 128 strips of
    # 32 words for both directions in any fixed plane and physical row.
    for span in (512,8):
        logical = [z*span+x for z in range(512//span) for x in range(span)]
        physical = [(b>>1) ^ (511 if b&1 else 0) for b in logical]
        assert sorted(physical) == list(range(512))
    for job in range(JOBS):
        offsets = np.arange(11)*16384 + job*STRIDE
        planes = offsets[:,None] + np.arange(128)*11*16384
        assert np.array_equal(np.sort(planes.flatten()),job*STRIDE+np.arange(0,WORDS,16384))
    assert JOBS*STRIDE*4 < 2**31
    print("Job, field, tile and physical row ownership passed")


def assess(report):
    lines = iter(report["trial"].splitlines())
    for label in "KI":
        tag, arm, regs, shared, local, active = next(lines).split()
        assert tag == "RESOURCE" and arm == label and 0 < int(regs) <= 85
        assert (int(shared),int(local)) == (17408,0) and int(active) >= 3
        print("Kernel, registers, resident blocks",arm,regs,active)
    promote = {arm:True for arm in "GDI"}
    shared_wins = True
    for fields in (9,11):
        tag, n, union, count, setup = next(lines).split()
        assert (tag,int(n),int(union),int(count)) == ("FIXTURE",fields,fields+8*(11-fields),JOBS*STRIDE)
        assert 0 < float(setup) < Trial.window*1000
        rows = []
        for index in range(-4,16):
            sample = {}
            for slot in ORDERS[index%4]:
                tag, common, round_id, arm, gpu, host = next(lines).split()
                assert (tag,int(common),int(round_id),arm) == ("TIME",fields,index,slot)
                sample[arm] = tuple(1000*float(x)/(JOBS*REPEATS) for x in (gpu,host))
                assert all(0 < x < 1e5 and isfinite(x) for x in sample[arm])
            if index >= 0:
                rows.append(sample)
        for clock, label in enumerate(("GPU","host")):
            means = {arm:sum(row[arm][clock] for row in rows)/16 for arm in "KGDI"}
            print(fields, label, "us per job", {arm:round(value,5) for arm,value in means.items()})
            for arm in "GDI":
                diff = [row["K"][clock]-row[arm][clock] for row in rows]
                wins = sum(x > 0 for x in diff)
                groups = [diff[:8],diff[8:]]
                for first in (True,False):
                    groups.append([d for j,d in enumerate(diff) if
                                   (ORDERS[j%4].index("K") < ORDERS[j%4].index(arm)) == first])
                assert all(len(g)==8 for g in groups)
                worst = min(sum(g)/8 for g in groups)
                saving = sum(diff)/16
                promote[arm] &= saving >= 30 and wins >= 12 and worst > 0
                print(arm,"mean, median, worst group us, wins",round(saving,5),
                      round(median(diff),5),round(worst,5),wins)
            shared_wins &= means["I"] < min(means["D"],means["G"])
    assert list(lines) == [Trial.success]
    print("Integrated timing gate",promote,"shared-address and ordering contrasts positive",shared_wins)
    return promote,shared_wins


def verify(attempt):
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name),attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder,runner)
    assert report["source"] == {k:sha256(v.encode()).hexdigest() for k,v in Trial.payload().items()}
    print("Released attempt, digest",folder.name,entry["report_sha256"])
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"],report["trial_seconds"],entry["released"]-entry["started"],
          len(entry["meter_checks"]),ledger["elapsed_estimate"],ledger["metered"])
    return assess(report)


def main():
    if "--remote" in sys.argv:
        return gfn_t4.main(Trial,__doc__)
    if not __debug__:
        raise RuntimeError("Enable verification checks")
    cli = ArgumentParser(description=__doc__,allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--status",action="store_true")
    mode.add_argument("--run",metavar="MANIFEST")
    mode.add_argument("--verify",metavar="ATTEMPT")
    args = cli.parse_args()
    if args.status:
        return gfn_t4.main(Trial,__doc__)
    if args.verify:
        return verify(args.verify)
    from gfn_discovery_match_t4 import manifest

    bounds()
    data,_ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest",digest)
    preflight(data)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(digest == args.run,"batch sources changed")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"])


if __name__ == "__main__":
    main()
