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
    for (int stop : {52, 549, 10048, 12096, 16000, 24000}) {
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


def source(work):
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
        src[src.index("void alloc_gpu_mem("):src.index("void unpack_bits(")],
        src[src.index("int standardize_digits("):src.index("unsigned long long find_residue(")],
        src[src.index("void pack_bits("):src.index("void set_checkpoint_data(")],
        src[src.index("float lucas_square ("):src.index("int isReasonable(")],
    ]
    # The legacy header guards its cuFFT error wrapper using an old cuFFT include guard.
    sections[0] = sections[0].replace('#include "cuda_safecalls.h"',
        '#ifndef _CUFFT_H_\n#define _CUFFT_H_\n#endif\n#include "cuda_safecalls.h"')
    (work / "benchmark.cu").write_text("\n".join([*sections, DRIVER]), encoding="utf-8")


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
    deadline = started + 82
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
        out = Path("/content/eff-ll-save")
        out.mkdir(mode=0o700, parents=True, exist_ok=True)
        (out / "native.log.part").write_text(log)
        os.replace(out / "native.log.part", out / "native.log")
        endpoint = None
        for line in log.splitlines():
            if not line.startswith("GROUP "):
                continue
            _, first, stop, seconds, error = line.split()
            first, stop, seconds = int(first), int(stop), float(seconds)
            residue = (work / f"residue-{stop}.le").read_bytes()
            digest = hashlib.sha256(residue[::-1]).hexdigest()
            if stop == 24000:
                if len(residue) != WIDTH or residue[-1] & 0x80:
                    raise ArithmeticError("Invalid 24,000 residue encoding")
                if [g["stop"] for g in verified] != [52, 549, 10048, 12096, LOCAL_STEP]:
                    raise ArithmeticError("Missing independent checkpoint")
                endpoint = {"step": stop, "start": first, "seconds": seconds,
                            "ms_per_step": seconds*1000/(stop-first), "bytes": WIDTH,
                            "little_sha256": hashlib.sha256(residue).hexdigest(),
                            "canonical_sha256": digest, "low64": residue[:8][::-1].hex().upper(),
                            "max_roundoff": float(error)}
                (out / ".M344700023-24000.le.part").write_bytes(residue)
                os.replace(out / ".M344700023-24000.le.part", out / "M344700023-24000.le")
                continue
            if len(residue) != WIDTH or digest != REFERENCES[stop]:
                raise ArithmeticError(f"Full GPU residue mismatch at {stop}: {digest}")
            rate = 1000 * seconds / (stop - first)
            item = dict(start=first, stop=stop, ms_per_step=round(rate, 4),
                        max_roundoff=float(error), canonical_sha256=digest)
            verified.append(item)
            print(f"Verified {first + 1}..{stop}: {rate:.3f} ms/step", flush=True)
        if rc != 0 or endpoint is None:
            raise RuntimeError(f"Insufficient verified dense work; process exit={rc}")
        dense = verified[1:]
        count = sum(g["stop"] - g["start"] for g in dense)
        rate = sum(g["ms_per_step"] * (g["stop"] - g["start"]) for g in dense) / count
        result = dict(exponent=P, gpu=name, driver=driver, source_commit=COMMIT,
                      verified_groups=verified, dense_steps=count, dense_ms=round(rate, 4),
                      m4_ms=M4_MS, speed_vs_m4=round(M4_MS / rate, 3),
                      continuous_candidate_days=round((P - 2) * rate / 86_400_000, 2),
                      partial_due_to_timeout=rc == 124, wall_s=round(time.monotonic() - started, 2))
        result.update(endpoint=endpoint, local_cpu_archive_sha256=LOCAL_ARCHIVE,
                      native_log_sha256=hashlib.sha256(log.encode()).hexdigest())
        (out / "receipt.json.part").write_text(json.dumps(result, indent=2)+"\n")
        os.replace(out / "receipt.json.part", out / "receipt.json")
        print("SAVED " + json.dumps(result), flush=True)
        print("FILE_READY /content/eff-ll-save/M344700023-24000.le", flush=True)
        ack_deadline = time.monotonic() + 22
        while not (out / "local-ack").exists() and time.monotonic() < ack_deadline:
            time.sleep(.25)
        print("Local acknowledgement:", (out / "local-ack").exists(), flush=True)
        return result


LOCAL_STEP = 16000
LOCAL_ARCHIVE = "b0a0b9bcfb1b6c2441e4123914ddfa1fe43e4d00045d00f8c7b2698f749f5715"
REFERENCES.update({10048: "3410d980cf0885af28d44ea9e887caa59ea8ad77eaf96f25d7010bae2eb355b6",
                   12096: "967ea35bfa5e3447b3325f8dff276422f786f2d5265bd9b70e7734d2ab4ae864",
                   LOCAL_STEP: "96d9277ae1958841008e3cce70a30895c5fd215b0c0791f8c11632dc7ff89b44"})

if __name__ == "__main__":
    main()
