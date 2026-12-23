"""Check full-size quartic square inputs and price the frozen 53-bin schedule."""

from argparse import ArgumentParser
from decimal import Decimal as D, localcontext
from json import loads
from math import prod
from pathlib import Path
from statistics import mean
from subprocess import run
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticdevice as gpu
import prime_norm_window_wheel_quarticdevicecost as cost
import prime_norm_window_wheel_quarticeven as even
from prime_norm_window_wheel_quarticnegfields import JOINT_ORDER, catalog, endpoints
from prime_norm_window_wheel_quarticwide import bounds_for, m, q

# The schedule and all three runs were selected before this comparison.
ENDS = (1, 3, 7, 14, 25, 35, 43, 49, 53)
DEPTHS = (52, 56, 59, 59, 59, 60, 60, 60, 60)
SLOTS = (51_513, 94_954, 178_540, 306_871, 469_681, 407_674, 317_288, 233_987, 143_670)
LENGTH = ENDS[-1]*4096
TIMINGS = (
    ("outer", "dceea17b61974a57baa7693ec412bba1"),
    ("confirm", "e5c21a695d7f449fa830acf2c8810b99"),
    ("stress", "59931524f8f849109b1f217f2b78e367"),
)
FIXTURES = ((-238, 83_056_058), (193, 83_265_289))


def parameters(fields, v, a):
    """Use the negative and positive twist pairs, each with its four split roots."""
    t = q.high_sign(v, a%2)
    text = []
    for sign in (-1, 1):
        for p, raw in fields[v, -sign*t]:
            roots = tuple(t*x%p for x in raw)
            z = q.exact_root(p, JOINT_ORDER, (2, 3))
            rho = q.old.power(z, JOINT_ORDER//(4*gpu.R), p)
            if gpu.phase_power(rho, gpu.R, p) != (0, 1):
                rho = rho[0], -rho[1]%p
            text.append(gpu.field(len(text), p, rho, roots, t, v, a))
            for x in roots:
                y = sign*x*pow(2, -a, p)%p
                twist = pow(y, pow(m.WIDE, -1, (p-1)//2), p)
                assert pow(twist, m.WIDE, p) == y
    assert len(text) == 4
    return "\n".join(text)


def panel():
    lengths = {**even.reference.widths(), **even.physical_rows()}
    assert len(lengths) == 317 and sum(lengths.values()) == 218_911_112
    widths = {v: min(n, LENGTH) for v, n in lengths.items()}
    assert sum(widths.values()) == 63_303_611
    assert (q.START//gpu.N, (q.START+LENGTH-1)//gpu.N) == (52, 52)
    fields = catalog(JOINT_ORDER, tuple(widths))
    checks = 0
    peak = (D(0),)
    wide = D(0)
    for v, length in widths.items():
        bounds = bounds_for(v, q.IDENTITY)
        for t in (-1, 1):
            _, last = endpoints(v, t, length)
            for sign in (-1, 1):
                cap = prod(p for p, _ in fields[v, -sign*t])
                load = m.range_test(cap, last, bounds, 6)
                replay = max(row[0] for row in bounds)*m.cycle(m.WIDE, 2*last)
                assert load < 1 and replay < cap
                peak = max(peak, (load, v, t, sign, last))
                wide = max(wide, D(replay)/cap)
                checks += 1
    print("capped positions, field pair checks, peak short, peak wide",
          sum(widths.values()), checks, peak, wide)
    return widths, fields


def host(widths, fields):
    gmp = Path("/opt/homebrew/opt/gmp")
    driver = Path(gpu.__file__).with_suffix(".cu")
    primes = q.primes_to(1 << 18)
    assert len(primes) == 23_000
    with TemporaryDirectory(prefix="quartic-panel-") as tmp:
        folder = Path(tmp)
        for v, a in FIXTURES:
            t = q.high_sign(v, a%2)
            assert q.START <= a < q.START+widths[v]
            for p in primes:
                x = pow(2, a, p)
                assert (x**4+t*x**3+v*x*x+1)%p
            (folder/(driver.stem+"params.hpp")).write_text(parameters(fields, v, a))
            exe = folder/"host"
            run(["clang++", "-std=c++17", "-x", "c++", "-O3", "-Wall", "-Wextra", "-Werror",
                 "-DQUARTIC_HOST_TEST", "-DQUARTIC_OUTER", "-DQUARTIC_PANEL",
                 f"-DQUARTIC_A={a}", f"-DQUARTIC_T={t}", f"-DQUARTIC_V={v}",
                 "-I", folder, "-I", gmp/"include", driver, "-L", gmp/"lib", "-lgmp", "-o", exe],
                check=True)
            lines = run([exe], check=True, text=True, stdout=-1).stdout.splitlines()
            assert len(lines) == 4
            for i, line in enumerate(lines):
                tag, arm, exponent, cubic, quadratic, trit = line.split()
                assert tag == "PASS" and list(map(int, (arm, exponent, cubic, quadratic))) == [i, a, t, v]
                assert abs(int(trit)) <= 1
            print("TF18, native carry, warp replay and GMP passed", v, t, a, "paths", len(lines))


def prices():
    # Quotas affect probability, not service time. Keep the fixed slot counts
    # and verified odds of the existing nine-release study.
    plan = [(depth, end, slots, None) for depth, end, slots in zip(DEPTHS, ENDS, SLOTS, strict=True)]
    counts = next(c for name, k, _, c in loads(cost.CACHE.read_text()) if (name, k) == cost.KEY)
    odd = cost.frozen_plan(counts, revised=True)
    for mode, attempt in TIMINGS:
        samples, fixed, handoff = cost.read(attempt, confirm=mode=="confirm", stress=mode=="stress")
        primary = mean(samples[4])
        baseline = cost.forward(odd, D(".8"), (primary, fixed, handoff))
        report = loads((cost.ARCHIVE/attempt/"report.json").read_text(), parse_float=D)
        extra_raw = 108_940_267
        fixed += D(extra_raw)/1000+D(8*extra_raw)/m.RATE+2*len(even.EVEN)*report["build_seconds"]
        charges = primary, fixed, handoff
        years, cpu, gpu_years, other, squares = cost.calendar(plan, D("1.6"), charges)
        assert squares == 733_270_740_295_798
        assert abs(years-cost.forward(plan, D("1.6"), charges)) < D("1e-24")
        print(mode, "ms, nine-release years, CPU, GPU, other, odd-only years, saving %",
              *(round(v, 6) for v in (1000*primary, years, cpu, gpu_years, other, baseline,
                                        100*(1-years/baseline))))
        # With compile-time a, charge a fresh full build even on every slot.
        builds = (sum(SLOTS)-634)*report["build_seconds"]/q.YEAR
        print("extra years if compiled per slot", round(builds, 6))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--host", action="store_true", help="also compile and replay the two physical squares")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as ctx:
        ctx.prec = 44
        prices()
        widths, fields = panel()
        if args.host:
            host(widths, fields)
