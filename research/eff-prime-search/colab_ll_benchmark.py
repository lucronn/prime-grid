"""Interactive, bounded CUDA benchmark for M344700023. Requires Linux, nvcc, and an NVIDIA GPU."""

import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import tarfile
import tempfile
import time
import urllib.request


P = 344700023
WIDTH = (P + 7) // 8
COMMIT = "427360959db03bc7a9c2435366c3b441e84da466"
ARCHIVE_SHA256 = "953bddc75aa8496eb4e1dba68b70b0c3dd93183f4144cf5e70794d023dfac747"
M4_MS = 56.211
# Canonical big-endian residues, padded to WIDTH, from GMP and unshifted Mlucas.
REFERENCES = {
    52: "b7e044271fb46299c5c61252f77a129ec2b4c89b978a2bb65020f9d76ba8d963",
    121: "0310a7a5e91878d40adfdef642e219ecf7d8791415a920026996af5697934c3c",
    549: "d0a5d173ca89c192a0b8450e9e6246feb34df809e189173a759759772a9e2b60",
}


DRIVER = r"""
#include <chrono>
#include <vector>
int main() {
    using Clock = std::chrono::steady_clock;
    constexpr int q = 344700023, n = 20 * 1024 * 1024;
    setvbuf(stdout, nullptr, _IONBF, 0);
    cutilSafeCall(cudaSetDevice(0));
    cutilSafeCall(cudaGetDeviceProperties(&g_dev, 0));
    printf("GPU=%s CUDALucas=2.06 exponent=%d real_FFT_words=%d cuFFT_complex_length=%d\n",
           g_dev.name, q, n, n / 2);
    g_ei = 25;
    g_bc = 1;
    int offset = 0;
    std::vector<int> digits(n, 0);
    std::vector<unsigned> packed((q + 31) / 32);
    digits[0] = 4;
    alloc_gpu_mem(n);
    write_gpu_data(q, n);
    init_x(digits.data(), nullptr, q, n, &offset);
    cutilSafeCall(cudaDeviceSynchronize());
    int first = 0;
    float max_error = 0.0f;
    for (int stop : {52, 121, 549}) {
        auto start = Clock::now();
        for (int i = first + 1; i <= stop; ++i) {
            float error = lucas_square(q, n, i, stop, &offset, &max_error, i == stop);
            if (error < 0.0f || !(error < 0.4f)) {
                fprintf(stderr, "Roundoff at iteration %d: %.8f\n", i, error);
                return 2;
            }
        }
        cutilSafeCall(cudaDeviceSynchronize());
        double seconds = std::chrono::duration<double>(Clock::now() - start).count();
        cutilSafeCall(cudaMemcpy(digits.data(), g_xint, n * sizeof(int), cudaMemcpyDeviceToHost));
        if (offset != 0 || standardize_digits(digits.data(), q, n)) return 3;
        pack_bits(digits.data(), packed.data(), q, n);
        char path[64];
        snprintf(path, sizeof(path), "residue-%d.le", stop);
        FILE *output = fopen(path, "wb");
        if (!output || fwrite(packed.data(), 1, (q+7)/8, output) != (q+7)/8 || fclose(output)) return 4;
        printf("GROUP %d %d %.9f %.6f\n", first, stop, seconds, max_error);
        first = stop;
    }
    return 0;
}
"""


def source(work, *, driver=DRIVER, with_resume=False):
    url = f"https://codeload.github.com/primesearch/CUDALucas/tar.gz/{COMMIT}"
    with urllib.request.urlopen(url, timeout=12) as response:
        archive = response.read(1_000_000)
    if hashlib.sha256(archive).hexdigest() != ARCHIVE_SHA256:
        raise ValueError("CUDALucas download digest differs from the pinned archive")
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:gz") as bundle:
        def member(name):
            return bundle.extractfile(f"CUDALucas-{COMMIT}/{name}").read()
        for header in ("parse.h", "cuda_safecalls.h"):
            (work / header).write_bytes(member(header))
        src = member("CUDALucas.cu").decode("latin-1").replace("\r\n", "\n")
    # Compile the upstream kernels, initialization, digit conversion, and LL step
    # without the legacy full-search CLI and its old CUDA device-report fields.
    sections = [
        src[:src.index("void init_device (")],
        src[src.index("void alloc_gpu_mem("):src.index("int *init_lucas(" if with_resume else "void unpack_bits(")],
        src[src.index("int standardize_digits("):src.index("unsigned long long find_residue(")],
        src[src.index("void pack_bits("):src.index("void set_checkpoint_data(")],
        src[src.index("float lucas_square ("):src.index("int isReasonable(")],
    ]
    # The legacy header guards its cuFFT error wrapper using an old cuFFT include guard.
    sections[0] = sections[0].replace('#include "cuda_safecalls.h"',
        '#ifndef _CUFFT_H_\n#define _CUFFT_H_\n#endif\n#include "cuda_safecalls.h"')
    (work / "benchmark.cu").write_text("\n".join([*sections, driver]), encoding="utf-8")


def run_process(cmd, work, deadline):
    with subprocess.Popen(cmd, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, start_new_session=True) as proc:
        try:
            output, _ = proc.communicate(timeout=max(0.1, deadline - time.monotonic()))
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            output, _ = proc.communicate()
            return 124, output
    return proc.returncode, output


def main():
    started = time.monotonic()
    deadline = started + 175
    nvcc = shutil.which("nvcc") or "/usr/local/cuda/bin/nvcc"
    if not shutil.which("nvidia-smi") or not Path(nvcc).is_file():
        raise RuntimeError("Select a Linux NVIDIA GPU runtime with the CUDA toolkit (nvcc).")
    with tempfile.TemporaryDirectory(prefix="colab-ll-") as directory:
        work = Path(directory)
        rc, gpu = run_process(["nvidia-smi", "--id=0", "--query-gpu=name,compute_cap,driver_version",
                               "--format=csv,noheader"], work, deadline)
        if rc:
            raise RuntimeError(gpu)
        name, capability, driver = [v.strip() for v in gpu.strip().split(",")]
        print(f"{name}, compute capability {capability}, driver {driver}", flush=True)
        source(work)
        rc, log = run_process([nvcc, "-std=c++17", "-O2", "-arch=sm_" + capability.replace(".", ""),
                               "benchmark.cu", "-lcufft", "-o", "benchmark"], work, deadline)
        if rc:
            raise RuntimeError(f"CUDA build exit {rc}\n{log[-5000:]}")
        setup = time.monotonic() - started
        print(f"Built pinned CUDALucas kernel harness in {setup:.2f} s", flush=True)
        rc, log = run_process([str(work / "benchmark")], work, deadline)
        print(log[-4000:], flush=True)
        verified = []
        for line in log.splitlines():
            if not line.startswith("GROUP "):
                continue
            _, first, stop, seconds, error = line.split()
            first, stop, seconds = int(first), int(stop), float(seconds)
            residue = (work / f"residue-{stop}.le").read_bytes()
            digest = hashlib.sha256(residue[::-1]).hexdigest()
            if len(residue) != WIDTH or digest != REFERENCES[stop]:
                raise ArithmeticError(f"Full GPU residue mismatch at {stop}: {digest}")
            rate = 1000 * seconds / (stop - first)
            item = dict(start=first, stop=stop, ms_per_step=round(rate, 4),
                        max_roundoff=float(error), canonical_sha256=digest)
            verified.append(item)
            print(f"Verified {first + 1}..{stop}: {rate:.3f} ms/step", flush=True)
        if rc not in (0, 124) or len(verified) < 2:
            raise RuntimeError(f"Insufficient verified dense work; process exit={rc}")
        dense = verified[1:]
        count = sum(g["stop"] - g["start"] for g in dense)
        rate = sum(g["ms_per_step"] * (g["stop"] - g["start"]) for g in dense) / count
        result = dict(exponent=P, gpu=name, driver=driver, source_commit=COMMIT,
                      verified_groups=verified, dense_steps=count, dense_ms=round(rate, 4),
                      m4_ms=M4_MS, speed_vs_m4=round(M4_MS / rate, 3),
                      continuous_candidate_days=round((P - 2) * rate / 86_400_000, 2),
                      partial_due_to_timeout=rc == 124, wall_s=round(time.monotonic() - started, 2))
        print("VERIFIED " + json.dumps(result), flush=True)
        return result


if __name__ == "__main__":
    main()
