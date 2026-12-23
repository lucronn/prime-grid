"""Measure matched full-width PRPLL Metal updates starting from GMP controls."""

import fcntl
import json
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
import tempfile

from mersenne_guarded_replay import (
    ARCHIVE, EXPONENT, SHORT, SOURCE, build_metal, check_host, digest, metal_source, run_worker,
)

X = SHORT / "prp-verified-4151.bin"
D = SOURCE / "gmp-product-15479.bin"
FOUR = SHORT / "gmp-after-4.bin"
ORDER = ("sq", "prod", "reset", "reuse")


def reference(folder):
    """Compute one independent, unequal product. Release GMP storage before GPU setup."""
    from mersenne_checkpoint_replay import g

    control = SOURCE / "gmp-control.json"
    assert digest(control) == "8ef1c18ae42cdca9e6ffe339f03c0535bb7eaaf45c59a60212ffaead64bd3582"
    assert digest(D) == json.loads(control.read_bytes())["checks"]["15479"]["hashes"]["d"]
    assert digest(X) == "da486e370859f7b378e8b8a410904e6e6ec9bd7344afbb6851843501c5f2a541"
    assert digest(FOUR) == "13a6f43ce733c7e49b6d7fe14a748caa913d048ea42893629371cde956508cfc"
    modulus = (g.mpz(1) << EXPONENT)-1
    product = g.mpz.from_bytes(X.read_bytes(), "big")*g.mpz.from_bytes(D.read_bytes(), "big")
    reduced = (product & modulus) + (product >> EXPONENT)
    if reduced >= modulus:
        reduced -= modulus
    result = folder / "expected.bin"
    with result.open("xb") as output:
        output.write(reduced.to_bytes((EXPONENT+7)//8, "big"))
    print("expected product", digest(result), flush=True)


PROBE = r"""
#include <unistd.h>
#include <fcntl.h>

void persist(const char *name, Words& words) {
    saveValue(name, words);
    int fd = open(name, O_RDONLY);
    if (fd < 0 || fsync(fd) != 0 || close(fd) != 0) throw std::runtime_error("sync");
}

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

struct CheckedBlock {
    static int run(int argc, char** argv);
};

int CheckedBlock::run(int argc, char** argv) {
    if (argc != 4) throw std::runtime_error("three saved inputs required");
    Args args;
    args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
    args.setDefaults();
    Context context(getDevice(args.device));
    Background background;
    TrigBufCache cache(&context);
    GpuCommon shared{&context, &args, &cache, &background};
    const FFTConfig plan{"1:512:9:1K:101"};
    auto gpu = Gpu::make(exponent, shared, plan);
    const auto x = loadValue(argv[1]), d = loadValue(argv[2]);
    const auto fourth = loadValue(argv[3]), product = loadValue("expected.bin");
    enum Mode {sq, prod, reset, reuse};
    const char *names[] = {"sq", "prod", "reset", "reuse"};
    auto trial = [&](int row, Mode mode) {
        gpu->writeIn(gpu->bufData, x);
        gpu->writeIn(gpu->bufCheck, d);
        gpu->queue.finish();
        const auto start = Clock::now();
        if (mode != sq) gpu->modMul(gpu->bufCheck, gpu->bufData);
        if (mode != prod) {
            auto lead = mode == reuse ? Gpu::LEAD_MIDDLE : Gpu::LEAD_NONE;
            for (int i = 0; i < 4; ++i) {
                auto out = gpu->useLongCarry || i == 3 ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
                gpu->square(gpu->bufData, gpu->bufData, lead, out);
                lead = out;
            }
        }
        gpu->queue.finish();
        double arithmetic = elapsed(start);
        auto reading = Clock::now();
        auto a = gpu->readData(), b = gpu->readCheck();
        double transfer = elapsed(reading);
        if (a != (mode == prod ? x : fourth) || b != (mode == sq ? d : product))
            throw std::runtime_error("full-register mismatch");
        std::printf("ROW %d %s %.6f %.6f\n", row, names[mode], arithmetic, transfer);
        if (row == 1 && (mode == reset || mode == reuse)) {
            auto writing = Clock::now();
            persist(mode == reset ? "reset.x" : "reuse.x", a);
            persist(mode == reset ? "reset.d" : "reuse.d", b);
            std::printf("FILES %s %.6f\n", names[mode], elapsed(writing));
        }
        std::this_thread::sleep_for(std::chrono::duration<double, std::milli>(arithmetic*3));
    };
    for (Mode m : {sq, prod, reset, reuse}) trial(0, m);
    // Each treatment occurs in each position once and follows every other once.
    int row = 0;
    for (auto order : {std::array{sq, prod, reuse, reset}, std::array{prod, reset, sq, reuse},
                       std::array{reset, reuse, prod, sq}, std::array{reuse, sq, reset, prod}}) {
        ++row;
        for (Mode m : order) trial(row, m);
    }
    std::puts("PASS all registers");
    return 0;
}

int run(int argc, char** argv) {
    return CheckedBlock::run(argc, argv);
}
"""


def analyze(log, folder):
    assert "FFT: 9M 1:512:9:1K:101" in log and "PASS all registers" in log
    times = [{} for _ in range(5)]
    transfers = []
    for line in log.splitlines():
        if line.startswith("ROW "):
            _, row, mode, ms, read = line.split()
            assert mode in ORDER and mode not in times[int(row)]
            times[int(row)][mode] = float(ms)
            if int(row):
                transfers.append(float(read))
    assert all(t.keys() == set(ORDER) for t in times)
    saves = re.findall(r"^FILES (\w+) ([.0-9]+)$", log, re.M)
    assert sorted(name for name, _ in saves) == ["reset", "reuse"]
    for name, _ in saves:
        assert digest(folder / (name+".x")) == digest(FOUR)
        assert digest(folder / (name+".d")) == digest(folder / "expected.bin")
    print("ms", *ORDER)
    for i, row in enumerate(times):
        print(i, *(row[k] for k in ORDER))
    rows = times[1:]
    medians = {k: median(t[k] for t in rows) for k in ORDER}
    print("median ms", medians, "paired reads", median(transfers), "synced saves", saves)
    four = sum(t["sq"] for t in rows)
    for key in ("prod", "reset", "reuse"):
        cost = sum(t[key] for t in rows)
        print(key, "pooled square equivalents", 4*(cost/four - (key != "prod")))
    print("reuse over reset, paired ms", [round(t["reset"]-t["reuse"], 6) for t in rows],
          "pooled fraction saved", 1-sum(t["reuse"] for t in rows)/sum(t["reset"] for t in rows))


def run():
    with (ARCHIVE / f"prp-{EXPONENT}/worker.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        check_host()
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp).resolve()
            driver, bundle = metal_source(9)
            header, _, rest = driver.partition("struct CheckedBlock")
            main = rest[rest.index("int main("):]
            binary = build_metal(folder, "#include <array>\n" + header + PROBE + main, bundle)
            check_host()
            subprocess.run([sys.executable, "-B", __file__, "--reference", tmp],
                           check=True, timeout=35)
            check_host()
            log = run_worker([binary, X, D, FOUR], folder, limit=55)
            try:
                analyze(log, folder)
            except Exception:
                print(log, flush=True)
                raise


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("controls require assertions")
    if len(sys.argv) == 3 and sys.argv[1] == "--reference":
        reference(Path(sys.argv[2]))
    elif len(sys.argv) == 1:
        run()
    else:
        raise ValueError("run without arguments")
