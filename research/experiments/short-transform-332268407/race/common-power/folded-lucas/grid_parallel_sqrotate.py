"""First position and all gaps from an affine congruence on the balanced grid."""
from array import array
from dataclasses import dataclass
from math import gcd
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz, fmpz_mod_ctx

from grid_companion_powers import LAST as PIXEL_END
from grid_parallel_sqprimitive import HEIGHT, LAST, LOWER
from grid_parallel_sqprune import TOP
from grid_parallel_sqselect import select, survivor_flags
from grid_parallel_sqwalk import SCALE, admissible, walk
from proth_diffusion_auxtrace import floor_sum

LAYERS = 32


@dataclass(frozen=True)
class Progression:
    first: int
    stride: int
    intercept: int
    slope: int
    period: int

    @property
    def step(self):
        return LOWER*self.stride - SCALE*self.slope

    @property
    def initial(self):
        return LOWER*self.first - SCALE*self.intercept

    @property
    def size(self):
        return max(0, 1+(LAST-self.first)//self.stride)


def progression(p):
    """Convert a viewer trial prime to the congruence on floor(beta*r)."""
    assert 3 < p <= PIXEL_END and p % 12 == 1 and fmpz(p).is_prime()
    m = p-1
    factors = [int(q) for q, _ in fmpz(m).factor()]
    root = 2
    while any(pow(root, m//q, p) == 1 for q in factors):
        root += 1
    field = fmpz_mod_ctx(p)
    g = field(root)
    alpha = int(g.discrete_log(field(4)))
    gamma = int(g.discrete_log(field(9)))
    assert pow(root, alpha, p) == 4 and pow(root, gamma, p) == 9
    c, e = 2*(gamma-alpha), -4*alpha
    target = m//2-(2*HEIGHT+1)*alpha-gamma
    common = gcd(c, e, m)
    if target % common:
        return None
    c, e, target, m = (x//common for x in (c, e, target, m))
    d = gcd(e, m)
    h = m//d
    first = 1 + (target*pow(c, -1, d)-1) % d
    inverse = pow(e//d, -1, h)
    intercept = (target-c*first)//d*inverse % h
    return Progression(first, d, intercept, -c*inverse % h, h)


def returns(step, modulus, initial, width):
    """Enter [0,width) and find its two opposite return moves by Euclidean division."""
    gain = step % modulus
    loss = modulus-gain
    assert 0 < gain and gcd(gain, modulus) < width <= modulus
    phase = initial % modulus
    x = 0
    up = down = 1
    # With current strip [0,gain+loss), remove whole end intervals
    # of the same length in one division. Track the first surviving phase.
    while max(gain, loss) >= width:
        if gain >= loss:
            q = (gain-max(width, loss))//loss+1
            gain -= q*loss
            up += q*down
            if phase >= gain+loss:
                jumps = (phase-gain)//loss
                phase -= jumps*loss
                x += jumps*down
        else:
            q = (loss-max(width, gain))//gain+1
            if phase >= loss-(q-1)*gain:
                passed = (loss+gain-1-phase)//gain
                phase -= loss-passed*gain
                x += down+passed*up
            loss -= q*gain
            down += q*up
        assert 0 <= phase < gain+loss
    if phase >= width:
        phase -= loss
        x += down
    assert 0 <= phase < width and (initial+step*x) % modulus == phase
    return x, (down, -loss), (up, gain)


def schedule(line, shift=0):
    """An increment of two in the height moves the phase by minus one cell."""
    x, down, up = returns(line.step, SCALE*line.period, line.initial-SCALE*shift, SCALE)
    pair = []
    for jump, offset in (down, up):
        dr = jump*line.stride
        dk, rem = divmod(LOWER*dr-offset, SCALE)
        assert rem == 0
        pair.append((dr, dk))
    assert admissible(*pair)
    (a, b), (c, d) = pair
    assert abs(a*d-b*c) == line.stride*line.period
    return line.first+x*line.stride, pair


def visits(line, initial, width):
    """Enumerate hits in one window, returning their indices and phases."""
    modulus = SCALE*line.period
    x, (down, negative), (up, gain) = returns(line.step, modulus, initial, width)
    z = (initial+line.step*x) % modulus
    size = line.size
    while x < size:
        yield x, z
        if z+gain < width:
            x += up
            z += gain
        elif z+negative >= 0:
            x += down
            z += negative
        else:
            x += up+down
            z += gain+negative


def count(line, layers):
    """Count (r, height) incidences over arbitrary consecutive odd heights."""
    m = SCALE*line.period
    return (floor_sum(line.size, m, line.step, line.initial)
            - floor_sum(line.size, m, line.step, line.initial-SCALE*layers))


def peak(line):
    """Maximum number of hits over continuously translated phase windows."""
    assert line.size and line.period > 1
    deltas = sorted((phase-SCALE+1, x) for x, phase in visits(line, SCALE-1, 2*SCALE-1))
    left = 0
    best = 0
    windows = []
    for right, (upper, dx) in enumerate(deltas):
        while upper-deltas[left][0] >= SCALE:
            left += 1
        size = right-left+1
        if size > best:
            best = size
            windows = []
        if size == best:
            windows.append((left, right))
    # Any tied maximum contains zero. Find a starting phase at an integer height.
    last = line.size-1
    step, initial = line.step, line.initial
    for left, right in windows:
        lo, hi = -deltas[left][0], SCALE-deltas[right][0]
        assert 0 <= lo < hi <= SCALE
        if hi-lo <= gcd(step, SCALE):
            continue
        start, _, _ = returns(step, SCALE, initial-lo, hi-lo)
        if start+max(dx for z, dx in deltas[left:right+1]) <= last:
            height = ((initial+step*start)//SCALE) % line.period
            return best, height
    return best, None


def reference(folder, primes):
    """Repeat the original lattice scan at each height and verify its output."""
    source = Path(__file__).with_name("grid_parallel_sqlines.cpp").read_text()
    source = source[:source.index("int main(")]
    # Change only the height and the recorder. The timer includes the
    # output triples. Check all divisors in a second pass after timing.
    source = source.replace("constexpr int height = 83048203, last",
                            "int height = 83048203;\nconstexpr int last")
    start = source.index("    auto &entry = mask")
    stop = source.index("struct Bucket", start)
    source = source[:start]+r"""
    const std::uint32_t triple[] = {std::uint32_t(p), std::uint32_t(r),
                                   std::uint32_t((height-83048203)/2)};
    totals.certificates->write(reinterpret_cast<const char *>(triple), sizeof triple);
}

"""+source[stop:]+r"""
int main(int argc, char **argv) {
    assert(argc == 5);
    std::vector<int> primes, characters;
    std::ifstream input(argv[1]);
    int p;
    while (input >> p) primes.push_back(p);
    for (int q = 2; q <= 193; ++q) {
        bool prime = true;
        for (int j = 2; j*j <= q; ++j) if (!(q%j)) prime = false;
        if (prime) characters.push_back(q);
    }
    Mask mask;
    Totals totals;
    std::ofstream out(argv[2], std::ios::binary);
    totals.certificates = &out;
    const int layers = std::stoi(argv[3]);
    auto clock_start = std::clock();
    for (int j = 0; j < layers; ++j) {
        height = 83048203+2*j;
        for (int prime : primes) trial(prime, mask, totals, characters);
        if (!j) std::printf("First direct scan CPU %.5f\n",
                            double(std::clock()-clock_start)/CLOCKS_PER_SEC);
    }
    out.close();
    assert(out);
    std::printf("Repeated scans %d incidences %lld CPU %.5f\n", layers,
                totals.incidences, double(std::clock()-clock_start)/CLOCKS_PER_SEC);
    std::ifstream check(argv[4], std::ios::binary);
    std::uint32_t t[3];
    I verified = 0;
    while (check.read(reinterpret_cast<char *>(t), sizeof t)) {
        const U prime = t[0];
        I r = t[1], j = t[2];
        assert(r >= 1 && r <= last && j >= 0 && j < layers);
        __uint128_t xy = __uint128_t(r)*lower;
        assert((xy >> 64) == ((xy+r) >> 64));
        I v = 83048203+2*j-r-2*I(xy >> 64);
        U u = power(2, v, prime)*power(3, r, prime)%prime;
        U square = u*u%prime;
        assert(36*square%prime*square%prime == prime-1);
        ++verified;
    }
    assert(check.eof() && check.gcount() == 0 && verified == totals.incidences);
}
"""
    (folder/"reference.cpp").write_text(source)
    (folder/"primes").write_text("".join(f"{p}\n" for p in primes))
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-Wno-unused-parameter", "-Wno-unused-const-variable", "-fsanitize=signed-integer-overflow",
         "-fno-sanitize-recover=all", folder/"reference.cpp", "-o", folder/"reference"],
        check=True)
    run(["rtk", "proxy", folder/"reference", folder/"primes", folder/"direct",
         str(LAYERS), folder/"predicted"], check=True)


def batch(folder, lines):
    start = process_time()
    triples = array("I")
    assert triples.itemsize == 4
    for p, line in lines.items():
        assert LAYERS <= line.period
        for x, phase in visits(line, line.initial, SCALE*LAYERS):
            triples.extend((p, line.first+x*line.stride, phase >> 64))
    with (folder/"predicted").open("wb") as stream:
        triples.tofile(stream)
    print("Shared scan CPU after setup", round(process_time()-start, 5))
    records = np.frombuffer(triples, dtype=np.uint32).reshape(-1, 3)
    print("Actual positions by height", np.bincount(records[:, 2]).tolist())
    assert len(records) == sum(count(line, LAYERS) for line in lines.values())
    reference(folder, lines)
    direct = np.fromfile(folder/"direct", dtype=np.uint32).reshape(-1, 3)
    by_height = np.lexsort((records[:, 1], records[:, 0], records[:, 2]))
    # The native solver emits each (height, p) group together in lattice order.
    native = np.lexsort((direct[:, 1], direct[:, 0], direct[:, 2]))
    assert np.array_equal(records[by_height], direct[native])
    return {(int(r), int(p)) for p, r, j in records[records[:, 2] == 0]}


def controls():
    tested = 0
    for m in range(2, 25):
        for step in range(1, m):
            for width in range(gcd(step, m)+1, m+1):
                for phase in range(m):
                    x, (down, negative), (up, gain) = returns(step, m, phase, width)
                    first = next(i for i in range(m) if (phase+step*i) % m < width)
                    assert x == first
                    z = (phase+step*x) % m
                    jump = up+down
                    if z+gain < width:
                        jump = up
                    elif z+negative >= 0:
                        jump = down
                    assert jump == next(i for i in range(1, m+1) if (z+step*i) % m < width)
                    tested += 1
    print("Small first and next hit checks", tested)


def verify_peaks(lines):
    start = process_time()
    maxima = {p: peak(line) for p, line in lines.items()}
    print("Sum of peaks, largest, CPU", sum(size for size, j in maxima.values()),
          max((size, p, j) for p, (size, j) in maxima.items()), round(process_time()-start, 5))
    for p, (size, j) in maxima.items():
        assert j is not None
        line = lines[p]
        assert count(line, j+1)-count(line, j) == size
        positions = list(walk(*schedule(line, j)))
        assert len(positions) == size
        for r in positions:
            v = HEIGHT+2*j-r-2*((LOWER*r)//SCALE)
            assert (1+pow(2, 4*v+2, p)*pow(3, 4*r+2, p)) % p == 0


def replay():
    flags = survivor_flags()
    selected = select(flags, TOP, PIXEL_END)
    start = process_time()
    lines = {p: progression(p) for p in selected}
    setup = process_time()-start
    assert all(line is not None and line.stride*line.period == selected[p][0]
               for p, line in lines.items())
    start = process_time()
    schedules = {p: schedule(line) for p, line in lines.items()}
    scheduling = process_time()-start
    start = process_time()
    predicted = {(r, p) for p, plan in schedules.items() for r in walk(*plan)}
    walking = process_time()-start
    print("Trial primes, empty, visits, open", len(lines),
          sum(first > LAST for first, pair in schedules.values()),
          len(predicted), sum(int(flags[r-1]) for r, p in predicted))
    print("Table conversion, first and gaps, walk CPU",
          round(setup, 5), round(scheduling, 5), round(walking, 5))
    print("Example", lines[355_101_793], schedules[355_101_793])
    with TemporaryDirectory() as tmp:
        assert predicted == batch(Path(tmp), lines)
    verify_peaks(lines)
    heights = 1 << 20
    start = process_time()
    incidences = sum(count(line, heights) for line in lines.values())
    print("Count only, positions, matches, CPU", heights*LAST, incidences,
          round(process_time()-start, 5))
    assert all(count(line, line.period) == line.size for line in lines.values())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 144
    ctx.threads = 1
    controls()
    replay()
