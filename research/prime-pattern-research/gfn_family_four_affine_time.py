"""Mirrored serial control for complete joins with the three screening rules."""

from array import array
from itertools import permutations
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_family_four_affine_host import filtered, model, wave
from gfn_five_sources import _replace

TIMER = r"""
#define FOUR_WAVE_SERIAL
#include "gfn_family_four_wave.cuh"
#include "affine.cuh"
#include "linear.cuh"
#include <chrono>
#include <cstdio>
#include <ctime>

using Clock = std::chrono::steady_clock;
using progression::W;

template<class Plan, class Output, class Hit, class Function>
void measure(const Plan& plan, W* positions, Function screen) {
    Output out{};
    Hit hits[1]{};
    const auto begin = Clock::now();
    const auto cpu = std::clock();
    for (blockIdx.x=0; blockIdx.x<16; ++blockIdx.x)
        screen(positions,&plan,20,&out,hits,1,0,nullptr);
    const auto work = std::clock()-cpu;
    const auto wall = Clock::now()-begin;
    if (out.errors || out.hits) throw std::runtime_error("unexpected synthetic result");
    std::printf("%llu %.9f %.9f\n",static_cast<unsigned long long>(out.checks),
                double(work)/CLOCKS_PER_SEC,std::chrono::duration<double>(wall).count());
}

int main() {
    four_wave::Plan control;
    affine::Plan a;
    linear::Plan b;
    if (std::fread(&control,sizeof(control),1,stdin)!=1 ||
        std::fread(&a,sizeof(a),1,stdin)!=1 ||
        std::fread(&b,sizeof(b),1,stdin)!=1) return 2;
    W positions[16];
    unsigned char order[6];
    while (std::fread(positions,sizeof(positions),1,stdin)==1) {
        if (std::fread(order,sizeof(order),1,stdin)!=1) return 3;
        for (auto arm:order) {
            if (arm==0)
                measure<four_wave::Plan,four_wave::Output,four_wave::Hit>(
                    control,positions,four_wave::screen<320>);
            else if (arm==1)
                measure<affine::Plan,affine::Output,affine::Hit>(
                    a,positions,affine::screen<320>);
            else if (arm==2)
                measure<linear::Plan,linear::Output,linear::Hit>(
                    b,positions,linear::screen<320>);
            else return 4;
        }
    }
    return std::feof(stdin) && !std::fflush(stdout) ? 0 : 5;
}
"""


def compare(folder, plan, sources):
    header = wave.HEADER_WAVE.name
    original = sources[header]
    control = _replace(model.filtered(original), "(r&4095u)<12u ? 0u : signature(r)",
                       "(r&65535u)<12u ? 0u : signature(r)&((r&4095u)<12u ? 65535u : ~0u)")
    (folder/header).write_text(control)
    for name, rule in (("affine", "affine"), ("linear", "progression")):
        variant = _replace(filtered(original, rule), "namespace four_wave {",
                           "namespace "+name+""" {
using four_wave::inverse128;
using four_wave::tag;
using four_wave::confirm;""")
        (folder/(name+".cuh")).write_text(variant)
    executable = model.roots.compile_host(folder, "timed", TIMER, sanitize=False)
    starts = list(dict.fromkeys(start for panel, start, _ in model.roots.schedule() if panel >= 8))
    orders = list(permutations(range(3)))
    schedule = []
    request = bytearray(plan*3)
    active = set()
    for i, start in enumerate([3 << 57]+starts):
        passing = wave.passing(start, 24)[1]
        positions = passing[3:19]
        assert len(positions) == 16 and positions[-1] < passing[-3]
        assert active.isdisjoint(positions)
        active.update(positions)
        order = orders[(i-1) % len(orders)]
        schedule.append(order+order[::-1])
        request.extend(array("Q", positions).tobytes())
        request.extend(bytes(schedule[-1]))
    result = run([executable], input=request, stdout=PIPE, check=True, timeout=30)
    lines = result.stdout.decode().splitlines()
    assert len(lines) == 6*len(schedule) == 390
    times = np.zeros((65, 3, 2))
    checks = 0
    for i, order in enumerate(schedule):
        expected = set()
        for j, arm in enumerate(order):
            count, cpu, wall = lines[6*i+j].split()
            expected.add(int(count))
            times[i, arm] += [float(cpu), float(wall)]
        assert len(expected) == 1
        if i:
            checks += expected.pop()
    print("Windows, positions, exact checks", len(starts), 16*len(starts), checks)
    assert np.all(times > 0)
    for label, part in (("8-9", times[1:33]), ("10-11", times[33:]), ("all", times[1:])):
        total = part.sum(axis=0)
        print(label, "A-prime CPU, wall", *total[0])
        for arm, name in enumerate(("affine", "progression"), 1):
            print(label, name, "CPU, wall, saved fractions, wins", *total[arm],
                  *(1-total[arm]/total[0]), *(part[:, arm] < part[:, 0]).sum(axis=0))


def main():
    if not __debug__:
        raise RuntimeError("enable timing and replay checks")
    data = wave.configuration(0).payload()
    assert wave.manifest(data) == wave.PRIMARY
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        plan, x, y = wave.graph.build(folder)
        sources = wave.headers(data, fast=True)
        for name, body in sources.items():
            (folder/name).write_text(body)
        compare(folder, plan, sources)
        header = wave.HEADER_WAVE.name
        (folder/header).write_text(filtered(sources[header], "progression"))
        binary = model.roots.compile_host(folder, "verify", wave.HOST.read_text())
        wave.replay(binary, plan, x, y)


if __name__ == "__main__":
    main()
