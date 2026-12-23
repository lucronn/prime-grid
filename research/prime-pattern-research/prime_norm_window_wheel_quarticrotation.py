"""Replay the two rotation layers of each 512-point transform and price sensitivity."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from pathlib import Path
from statistics import median
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticlimb as limb
import prime_norm_window_wheel_quarticlimbcost as prices


HERE = Path(__file__).resolve().parent
TRIALS = {
    "original": ("ordinary", "online", "expanded", "packed"),
    "centered": ("ordinary", "expanded", "centered_four", "centered_three"),
    "quarter": ("ordinary", "expanded", "contiguous", "masked"),
}
FIELDS = {"original": (0, 2), "centered": (1, 3), "quarter": (0, 1, 2, 3)}


def header(directory, trial):
    """Use the exact paired control, radix-eight code and scalar field products."""
    device = (HERE / "prime_norm_window_wheel_quarticdevice.cu").read_text()
    fft = (HERE / "prime_norm_window_wheel_quarticdevicefft.cuh").read_text()
    start = device.index("template<auto P> BOTH U add(")
    end = device.index("template<auto P> BOTH Pair square(")
    begin = fft.index("template<auto P, bool fold = false>")
    stop = fft.index("} // namespace fft512_detail")
    source = (
        "#define QUARTIC_LIMB 2\n#define BOTH inline\n"
        "using U = unsigned long long;\nstruct alignas(16) Pair { U x, y; };\n"
        + device[start:end] + fft[begin:stop].replace("__device__ __forceinline__", "inline")
    )
    (directory / "row_primitives.hpp").write_text(source)
    rows = []
    for index, (p, rho, _) in enumerate((*limb.FIELDS, *limb.CONFIRM_FIELDS)):
        x, y = limb.gpu.phase_power(rho, 4*512, p)
        assert limb.gpu.phase_power((x, y), 128, p) == (0, 1)
        timed = int(index in FIELDS[trial])
        rows.append(f"check<{p}ULL>({index},{{{x}ULL,{y}ULL}},{timed},instrumented);")
    (directory / "row_fields.hpp").write_text("\n".join(rows)+"\n")


def report(rounds, arms, arm, control):
    first = [r for r in rounds if list(r).index(arm) < list(r).index(control)]
    last = [r for r in rounds if list(r).index(arm) > list(r).index(control)]
    assert len(first) == len(last) == 6
    groups = (rounds, rounds[:6], rounds[6:], first, last)
    savings = [1-sum(r[arm] for r in rows)/sum(r[control] for r in rows) for rows in groups]
    savings.append(median(1-r[arm]/r[control] for r in rounds))
    print(arms[arm], "against", arms[control], "pooled, halves, lead groups, median %",
          *(round(100*s,5) for s in savings), "wins", sum(r[arm] < r[control] for r in rounds))


def pilot(trial):
    arms = TRIALS[trial]
    with TemporaryDirectory(prefix="quartic-rotation-") as folder:
        directory = Path(folder)
        header(directory, trial)
        exe = directory / "rows"
        flags = ["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror",
                 "-I", directory, "-I", HERE, Path(__file__).with_suffix(".cpp"), "-o", exe]
        if trial == "centered":
            flags.append("-DCENTERED")
        if trial == "quarter":
            flags.append("-DQUARTER_TURN")
        run([*flags, "-O1", "-fsanitize=undefined", "-fno-sanitize-recover=all"], check=True)
        control = check_output([exe, "instrumented"], text=True).splitlines()
        run([*flags, "-O3"], check=True)
        output = check_output([exe], text=True).splitlines()
    assert [line for line in output if line.startswith("CHECK")] == control
    assert len(control) == 4
    print("Address counts and wrong-direction faults", control)
    if trial == "quarter":
        assert "QUARTER 524288 510" in output
        print("Dense matrix and wrong turns", "524288 510")
    if trial == "centered":
        assert "COLUMNS 524288 512" in output
        print("Dense matrix and bad shifts", "524288 512")
    assert len(output) == 4+len(FIELDS[trial])*12*4+int(trial != "original")
    for index in FIELDS[trial]:
        rounds = [dict() for _ in range(12)]
        for row in output:
            if row.startswith(f"TIME {index} "):
                _, _, visit, arm, ns = row.split()
                rounds[int(visit)][int(arm)] = int(ns)
        assert all(set(r) == set(range(4)) and min(r.values()) > 0 for r in rounds)
        assert all(Counter(list(r)[k] for r in rounds) == Counter({a: 3 for a in range(4)})
                   for k in range(4))
        print("Field", index, "ns per", 48 if trial == "original" else 96, "forward and inverse rows in order", arms)
        for row in rounds:
            print(*(row[i] for i in range(4)))
        for arm in range(1,4):
            report(rounds, arms, arm, 0)
        if trial != "original":
            report(rounds, arms, 3, 1)
            if trial == "quarter":
                report(rounds, arms, 2, 1)
            else:
                report(rounds, arms, 3, 2)


def replay():
    text = Path(__file__).with_suffix(".md").read_text()
    saved = text.split("### Recorded quarter-turn visits")[1].split("~~~text\n")[1].split("~~~")[0]
    arms = TRIALS["quarter"]
    timings = [[] for _ in range(4)]
    for line in saved.splitlines():
        field, visit, *values = map(int,line.split())
        assert len(values) == 4 and min(values) > 0 and visit == len(timings[field])
        order = [0,1,3,2]
        if (4 <= visit < 8) != (field >= 2):
            order.reverse()
        keys = [(arm+visit)%4 for arm in order]
        timings[field].append({k: values[k] for k in keys})
    for rounds in timings:
        assert len(rounds) == 12
        report(rounds, arms, 2, 0)
        base = sum(r[0] for r in rounds)
        trial = sum(r[2] for r in rounds)
        print("Minimum saving % omitting one pair",
              min(100*(1-(trial-r[2])/(base-r[0])) for r in rounds))
    all_rows = sum(timings, [])
    base = sum(r[0] for r in all_rows)
    trial = sum(r[2] for r in all_rows)
    print("Ordinary ns, contiguous ns, saving %, factor, median %",
          base, trial, 100*(1-trial/base), base/trial, median(100*(1-r[2]/r[0]) for r in all_rows))


def layout():
    # One direct prefix through exponent m and a unit-stride tail for each column.
    sizes = {}
    for m in range(442):
        sizes[m] = m+1+sum(max(0, 63-m//j) for j in range(1,8))
        slots = set(range(m+1))
        offset = m+1
        for j in range(1,8):
            tail = [s for s in range(64) if j*s > m]
            for k, s in enumerate(tail):
                assert s == m//j+1+k and offset+k not in slots
                slots.add(offset+k)
            offset += len(tail)
        assert sizes[m] == len(slots)
    print("Best slots, prefix ends", min(sizes.values()),
          [m for m, n in sizes.items() if n == min(sizes.values())])
    print("314 slots, bytes", 24*sizes[252], "frontier",
          [(k, min(n for m,n in sizes.items() if m >= 63*(7-k))) for k in range(8)])
    assert sizes[252] == 314 and min(n for m,n in sizes.items() if m >= 315) > 8192//24
    # Two fields and two directions. Outer rows cover every plane. The inner
    # launches have one extra copy of each self-paired row per group of three.
    outer = 2*2*12*512
    inner = 2*2*4*2*(512+257)
    assert inner == outer+2*2*4*2
    rotations = (outer+inner)*2*7*64
    print("Outer, inner, rotations, short products removed, extra logical MiB",
          outer, inner, rotations, 6*rotations, 8*rotations/2**20)
    print("Products per row", *(3*4*64+2*7*64*m for m in (4,3)))


def signed_addresses():
    # Check the centered input, both shared transposes and natural-order partners.
    for shift in (36,32):
        inputs = set()
        first = set()
        second = set()
        sectors = set()
        lines = set()
        for z in range(8):
            for warp in range(2):
                words = [(32*warp+i+64*z-shift)%512 for i in range(32)]
                sectors.add(len({n//2 for n in words}))
                lines.add(len({n//8 for n in words}))
                for i,n in enumerate(words):
                    lane = 32*warp+i
                    low, high = lane%8, lane//8
                    carry = low//4 if shift == 32 else 0
                    x = low-8*carry if shift == 32 else low-4
                    y = high-4+carry
                    assert n == (x+8*y+64*z)%512
                    assert -4 <= x <= 3 and -4 <= y <= 4
                    if abs(y) == 4:
                        assert y == 8*carry-4
                    inputs.add(n)
        for a in range(8):
            for high in range(8):
                blocks = []
                for low in range(8):
                    carry = low//4 if shift == 32 else 0
                    # Scatter the original high digit to its signed slot.
                    slot = (high+4+carry)%8
                    destination = low+8*a+64*slot
                    assert slot == (high-4+carry)%8
                    assert (destination//64+4-carry)%8 == high
                    blocks.append(destination)
                    first.add(destination)
                assert {index%8 for index in blocks} == set(range(8))
            for b in range(8):
                indices = [(x^a)+8*b+64*x for x in range(8)]
                assert {index%8 for index in indices} == set(range(8))
                second.update(indices)
                for x in range(8):
                    assert indices[x] == ((a+8*b)^x)+64*x
        assert inputs == first == second == set(range(512))
        assert sectors == {16} and lines == ({5} if shift == 36 else {4})
        print("Shift, warp sectors and aligned 128-byte lines", shift, sectors, lines)


def footprint():
    # The two-row kernel only needs the first 257 rows of h=0 and all of h=1.
    first_rows = [*range(257), *range(512,1024)]
    partners = set()
    for r in first_rows:
        h,u = divmod(r,512)
        opposite = (-h%3)*512+(-u%512)
        assert (-(opposite//512))%3 == h and (-opposite)%512 == u
        partners.add(opposite)
    assert set(first_rows) | partners == set(range(1536))
    assert set(first_rows) & partners == {0,256}
    bridge = 512*512
    correction = 512*len(first_rows)
    control = 16*(4*bridge+512)
    new = 24*(bridge+correction)+8*(442+570)
    extra = 2*2*12*bridge + 2*4*correction
    rotations = (24576+24608)*896
    print("Resident bytes per field in these tables, ordinary and contiguous",control,new)
    print("Bridge and center rotations, all saved field and short products",
          extra,extra+rotations,6*(extra+rotations))
    print("Extra logical MiB with contiguous and centered",
          8*(extra+rotations)/2**20,8*(extra-2*rotations//7)/2**20)


def calendar():
    with localcontext() as ctx, redirect_stdout(None):
        ctx.prec = 60
        first = prices.verified("bbd3736e334a464b80252f0eeed18ae0")
        second = prices.verified("2a3db0a29f91420a8f1e202eada3676f", confirm=True)
        sample = prices.matched_prices(first, second)
        prior = prices.prior_charge()
    queue = prices.queue
    with localcontext() as ctx:
        ctx.prec = 60
        times = queue.physical_times(queue.physical_calls(prices.MASK),
                                     lambda i,j: queue.CLOCK*sum(queue.WIDTH[i:j+1]))
        cuts = list(prices.releases(queue.CLOCK, times))
        rates, build, setup = sample
        print("Hypothetical reduction %, ms/square, binding release, years, saved %, factor")
        for pct in (0, 1, 5, 10, 20):
            prices_now = dict(rates, limb=rates["limb"]*(100-pct)/100)
            charge = prices.charges((prices_now,build,setup), prior)["limb"]
            rate, fixed, slot = charge
            cpu, years = queue.elapsed(times, charge)
            delay, binding = max((arrival-work*rate, i)
                                 for i,(arrival,work) in enumerate(cuts,1))
            independent = (delay+rate*sum(queue.WORK)+fixed+slot*queue.inner.SLOTS)/prices.YEAR
            assert abs(years-independent) < D("1e-24")
            if pct == 0:
                assert round(years,2) == D("290324.77")
                baseline = years
            print(pct, round(1000*rate,9), binding, round(years,5),
                  round(100*(1-years/baseline),6), round(baseline/years,7))
        print("CPU years, extra years per setup second per slot", round(cpu,6),
              round(queue.inner.SLOTS/prices.YEAR,9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--centered", dest="trial", action="store_const", const="centered")
    group.add_argument("--quarter", dest="trial", action="store_const", const="quarter")
    group.add_argument("--replay", dest="trial", action="store_const", const="replay")
    parser.add_argument("--rows-only", action="store_true", help="omit the archived T4 calendar")
    parser.set_defaults(trial="original")
    options = parser.parse_args()
    layout()
    signed_addresses()
    footprint()
    if options.trial == "replay":
        replay()
    else:
        if not options.rows_only:
            calendar()
        pilot(options.trial)
