"""Gate the single-precision quarter prediction by its forward frequencies."""

import ctypes as ct
from fractions import Fraction as F
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_lift_quarters import REFERENCE, T, panel
from gfn_discovery_real_lift import GUARD, LOW, N, real_square, second, table


# Inspect exactly the same float butterflies and root table as the predictor.
SOURCE = """
#include "gfn_discovery_real_lift.cpp"
extern "C" float largest(int m, const double* input, const double* roots) {
    std::vector<Pair<float>> x(m);
    for (int j = 0; j < m; ++j)
        x[j] = {float(input[j]), float(input[m+j])};
    for (int count = 1; count < m; count *= 2)
        stage<float, false>(x, count, roots);
    float peak = 0;
    for (const auto& z : x) {
        peak = std::fmax(peak, std::fabs(z.real));
        peak = std::fmax(peak, std::fabs(z.imag));
    }
    return peak;
}
"""


def native(folder):
    module = Path(folder)/"frequencies.so"
    run(["clang++", "-std=c++20", "-O3", "-Wall", "-Wextra", "-Werror",
         "-shared", "-fPIC", "-ffp-contract=off", "-fsanitize=undefined",
         "-fsanitize-trap=undefined", "-I", str(Path(__file__).parent),
         "-x", "c++", "-", "-o", str(module)], input=SOURCE, text=True, check=True)
    lib = ct.CDLL(str(module))
    vector = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    lib.estimate.argtypes = [ct.c_int, vector, vector, vector, ct.c_bool]
    lib.estimate.restype = None
    lib.largest.argtypes = [ct.c_int, vector, vector]
    lib.largest.restype = ct.c_float
    return lib


def tails():
    u = F(1, 1 << 24)
    input_error = (1+u)*(1+F(4, 10**9))-1
    beta = (1+u)**3*(1+u+F(1, 1 << 51))
    forward = N*((1+input_error)*beta**20-1)+F(1, 10**20)
    assert forward < 16
    drift = N*F(3, 2*8192)
    assert drift == 384
    for limit in (6000, 8192, 16384):
        threshold = limit-16-drift-1
        assert N < LOW
        exponent = F(4*threshold**2, N)
        # Round the exponent down then lower-bound e by 2.718.
        risk = 2*N*(N//2+683)*F(1000, 2718)**int(exponent)
        assert risk < F(1, 10**12)
        print("Cap, forward error, exponent, span risk",
              limit, float(forward), float(exponent), float(risk))


def wave(lib, angle, ratio, period, amplitude, seed):
    if period:
        phases = np.frombuffer(Random(seed).randbytes(period), dtype=np.uint8) & 7
        theta = angle+np.tile(phases*(np.pi/4), N//period)
    else:
        theta = angle
    x = np.rint(amplitude*np.cos(theta)*2**25)*2**-25
    assert np.max(np.abs(x)) <= .625+1e-7 and np.mean(x*x) < .26
    peak = lib.largest(N//2, x, table(N//2))
    raw = np.max(np.abs(real_square(lib, x)))
    print("Mode period, largest component, raw peak", period, peak, round(float(raw), 6))
    if raw+REFERENCE >= float(GUARD)*ratio:
        print("Outside guard", period)
        return
    panel(lib, f"modes {period}", x, ratio)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    tails()
    plan = second()
    with TemporaryDirectory() as folder:
        lib = native(folder)
        angle = np.arange(N, dtype=float)*(np.pi/N)
        ratio = T/(plan.d*plan.radix)
        wave(lib, angle, ratio, 0, .073, 0)
        for i, amplitude in enumerate((.45, .375, .3125, .25)):
            wave(lib, angle, ratio, 65536 >> i, amplitude, 20261223022+i)
        for i, units in enumerate((100, 84, 62, 45)):
            wave(lib, angle, ratio, 65536 >> i, units/256, 20261223022+i)
        for i, amplitude in enumerate((.5, .625)):
            wave(lib, angle, ratio, 131072 << i, amplitude, 20261223026+i)
