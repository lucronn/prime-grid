"""Shifted quartic transforms on real prime-search prefixes and connected carries."""

from collections import Counter
import ctypes as ct
from functools import cache
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_lift_blocks import SPAN, head
from gfn_discovery_lift_blocks_price import (
    FOLDED, JOBS, SECOND, YEAR, Layout, quote, recovery, saving,
)
from gfn_discovery_lift_lazy import update, weighted
from gfn_discovery_lift_quarters import (
    FIXED_ERROR, H, REFERENCE, TARGETS, bucket_max, coefficients, power_prefix, prefix, rows,
)
from gfn_discovery_lift_recode import Predictor, update as recoded
from gfn_discovery_parity_check import GUARD
from gfn_discovery_quarter_mask import N, first, second
from gfn_discovery_real_lift import T, real_square, table
from gfn_dither import shift, square, value

SEED = 20261223051
SCALE = 1 << 17
# Mode 0 uses the full transform. Mode 1 squares directly. Mode 2 also multiplies by X.
ARMS = {
    "ordinary": (0, False, False),
    "shear": (0, True, False),
    "direct": (1, True, False),
    "shifted": (2, True, False),
    "scaled": (2, True, True),
}


def native(folder):
    source = Path(__file__).with_suffix(".cpp")
    module = Path(folder)/"radix.so"
    run(["clang++", "-std=c++20", "-O3", "-Wall", "-Wextra", "-Werror", "-shared", "-fPIC",
         "-ffp-contract=off", "-fsanitize=undefined", "-fsanitize-trap=undefined",
         str(source), "-o", str(module)], check=True)
    lib = ct.CDLL(str(module))
    double, single, word = [
        np.ctypeslib.ndpointer(dtype=dtype, ndim=1, flags="C_CONTIGUOUS")
        for dtype in (np.float64, np.float32, np.int32)
    ]
    lib.estimate.argtypes = [ct.c_int, double, double, double, ct.c_bool]
    lib.estimate.restype = None
    lib.shifted.argtypes = [ct.c_int, word, single, single, single, word,
                            ct.c_int, ct.c_bool, ct.c_bool]
    lib.shifted.restype = ct.c_bool
    return lib


@cache
def roots4(m):
    """Store each node in traversal order. Its parent has centered root index r."""
    certified = table(m).reshape(-1, 2)
    ordinary = np.empty(((m-1)//3, 4), dtype=np.float64)
    index = np.zeros(1, dtype=np.int64)
    while len(index) < m:
        count = len(index)
        pos = index % count
        w = certified[2*count-1+pos]
        w2 = certified[count-1+pos]
        negative = index < 0
        w[negative] = w[negative, ::-1]*[1, -1]
        w2[negative] *= -1
        offset = (count-1)//3
        ordinary[offset:offset+count, :2] = w
        ordinary[offset:offset+count, 2:] = w2
        if count == m//4:
            x, y = w2.T
            last = np.column_stack((x*x-y*y, 2*x*y))
            break
        children = index[:, None]+count*np.arange(4)
        index = ((children.ravel()+2*count) % (4*count))-2*count
    shear = ordinary.copy()
    shear[:, ::2] = ordinary[:, 1::2]/(1+ordinary[:, ::2])
    assert np.max(np.abs(shear)) <= 1
    return tuple(a.ravel().astype(np.float32) for a in (ordinary, shear, last))


def predict(lib, normalized, arm):
    # Keep the published five-arm comparison fixed.
    mode, shear, fuse = (3, True, True) if arm == "partial" else ARMS[arm]
    x = np.ascontiguousarray(normalized, dtype=np.float64)
    m = len(x)//2
    assert len(x) == 2*m and 4 <= m <= N//2 and m == 4**((m.bit_length()-1)//2)
    if mode == 3 and m < 16:
        raise ValueError("pruning needs one outer stage before the terminal")
    assert np.max(np.abs(x)) <= 1
    words = np.minimum(np.rint(x*H), H-1).astype(np.int32)
    answer = np.empty_like(words)
    ordinary, shears, last = roots4(m)
    factor = 2.0**-45/(m//4 if mode else m)
    scaled = ordinary[:4]*np.float32(factor)
    if not lib.shifted(m, words, shears if shear else ordinary, last, scaled,
                       answer, mode, shear, fuse):
        raise OverflowError("outside the signed prediction guard")
    if mode < 2:
        answer = np.roll(answer, 1)
        answer[0] *= -1
    return answer.astype(np.float64)/SCALE


def short(lib):
    rng = Random(SEED)
    worst = Counter()
    words = 0
    for n in (8, 32, 128, 512, 2048):
        vectors = [[rng.randint(-32, 32) for _ in range(n)],
                   [32, -32]*(n//2)]
        for k in (0, 1, n//2-1, n//2, n-1):
            vector = [0]*n
            vector[k] = -32
            vectors.append(vector)
        for x in vectors:
            data = np.asarray(x)/32
            target = np.asarray(shift(square(x)))/1024
            for arm in ARMS:
                result = predict(lib, data, arm)
                error = float(np.max(np.abs(result-target)))
                worst[arm] = max(worst[arm], error)
                assert error < .01
                if max(map(abs, x)) == 32 and all(w % 32 == 0 for w in x):
                    assert np.array_equal(np.rint(result), target)
                words += n
    # Multiplication by X must wrap a degree n-1 output with a minus sign.
    control = np.zeros(32)
    control[0], control[-1] = 1, -.5
    shifted = predict(lib, control, "shifted")
    assert shifted[0] == 1 and shifted[1] == 1 and shifted[-1] == -.25
    assert np.max(np.abs(shifted-np.roll(shifted, -1))) >= 1
    try:
        predict(lib, np.ones(32768), "scaled")
    except OverflowError:
        print("Guard rejected out-of-range constant")
    else:
        raise AssertionError("missing prediction guard")
    print("Small words, maximum errors", words, dict(worst))


def connected(lib):
    rng = Random(SEED+1)
    stats = Counter()
    checked = Counter()
    for make in first, second:
        for q, _ in TARGETS:
            params = weighted(make, q)
            plan = params[0]
            codecs = {a: [Predictor(plan, params[1], a, share) for share in (False, True)]
                      for a in (1, 3)}
            c = plan.radix
            limit = int(GUARD*plan.s*T)
            for n in (32, 128):
                for alternate in (False, True):
                    for a in (1, 3):
                        raw = [limit, -limit, 1-limit, limit-1, 0, 1, -1]
                        raw += [rng.randint(-limit, limit) for _ in range(n-7)]
                        predicted = [x/c**2 for x in raw]
                        image = None
                        for factor in (a, 1, 3, 3, 1, 3, 1):
                            if image is not None:
                                before = plan.d*value(digits, c)
                                raw = square(digits)
                                shifted = predict(lib, normalized, "scaled")
                                # update already applies the signed predecessor.
                                predicted = np.roll(shifted, -1)
                                predicted[-1] *= -1
                            draws = [4, 65532]+[8*rng.randrange(8192)+4 for _ in range(n-2)]
                            state = update(params, raw, image, predicted, factor, alternate, draws, stats)
                            test = recoded(params, codecs[factor], raw, image, predicted,
                                           factor, alternate, draws, checked)
                            # The lazy q image agrees on its retained branch only.
                            assert state[:2] == test[:2] and state[3] == test[3]
                            for i, plane in enumerate(test[2]):
                                if i != 5+params[1]:
                                    assert state[2][i] == plane
                            if image is not None:
                                after = plan.d*value(state[0], c)
                                assert (after-factor*before**2) % (c**n+1) == 0
                                stats["steps"] += 1
                            digits, _, image, normalized, _ = state
    assert stats["steps"] == 192 and stats["words"] == 17920
    assert checked["representatives matched"] == 2*stats["words"]
    print("Connected", dict(stats), dict(checked))


def inspect(error, ratio, q, width, recode=False):
    _, _, g = coefficients(q)
    size = np.abs(rows(g, error)/ratio)
    units = sum(map(abs, g))
    margin = 1/7 if recode else units*FIXED_ERROR/H
    bound = units*REFERENCE/ratio+margin+1e-9
    low = np.maximum(0, np.floor((size+1-bound)*.5))
    high = np.floor((size+1+bound)*.5)
    residual = np.abs(size-2*np.rint(size*.5))
    quiet = np.all(residual.reshape(4, -1)+bound < .75, axis=0)
    wrong = np.any(low.reshape(4, -1) > 0, axis=0)
    return (round(float(size.max()), 6), int(np.count_nonzero(low)), int(np.count_nonzero(high)),
            bucket_max(low, width), bucket_max(high, width), int(np.count_nonzero(wrong & quiet)))


def panel(lib, name, x, ratio):
    energy = float(np.mean(x*x))
    reference = np.roll(real_square(lib, x), 1)
    reference[0] *= -1
    peak = float(np.max(np.abs(reference)))
    assert energy < .259 and ratio >= 5450 and peak+REFERENCE < float(GUARD)*ratio
    print("Panel, energy, raw peak", name, round(energy, 7), round(peak, 6))
    for arm in ARMS:
        error = predict(lib, x, arm)-reference
        maximum = float(np.max(np.abs(error)))
        bounds = [inspect(error, ratio, q, width) for q, width in TARGETS]
        print("Result", name, arm, round(maximum, 10), *bounds)
        if arm == "scaled" and ratio != 5450:
            extra = [inspect(error, ratio, q, width, True) for q, width in TARGETS]
            print("Recoded", name, *extra)


def physical(lib):
    signs = np.frombuffer(Random(SEED).randbytes(N), dtype=np.uint8)
    panel(lib, "signs", (signs & 1).astype(float)-.5, 5450)
    raw = np.frombuffer(Random(SEED+1).randbytes(4*N), dtype="<u2")
    panel(lib, "triangle", (raw[:N].astype(float)-raw[N:])/65536, 5450)
    wave = .073*np.cos(np.arange(N, dtype=float)*(np.pi/N))
    plan = second()
    panel(lib, "wave", np.rint(wave*2**25)*2**-25, T/(plan.d*plan.radix))
    for name, plan in (("484", first()), ("538", second()), ("padded", first())):
        if name == "padded":
            exponent = int(head(SPAN) >> (SPAN-211))
            assert exponent.bit_length() == 28
            pair = power_prefix(plan, exponent, False)
        else:
            pair = prefix(plan)
        for tag, digits in zip(("redraw", "balanced"), pair, strict=True):
            panel(lib, name+"-"+tag, digits, T/(plan.d*plan.radix))
        del pair, digits


def price():
    bill = quote(Layout(298, 96624, 6), "colors")
    # Nine layers each way. The last inverse uses three ordinary rotations
    # with scales built in, plus two scalar scales for the untwisted pair.
    arithmetic = (17*25+30+52)/8
    movement = 4+1+3+52/64+9/64
    assert arithmetic == 63.375 and movement == 8.953125
    for correction in (36, 31, 30):
        for address in (0, 1, 4, 10):
            core = arithmetic+2+movement+correction+address
            delta = int((core-109)*65536)
            _, groups, room = saving(bill, FOLDED+delta)
            years = float(room*JOBS/(SECOND*YEAR))
            slots, _ = recovery(groups, room)
            print("Tariff", correction, address, core, round(years, 6), slots)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the arithmetic assertions")
    price()
    with TemporaryDirectory() as folder:
        library = native(folder)
        short(library)
        connected(library)
        physical(library)
