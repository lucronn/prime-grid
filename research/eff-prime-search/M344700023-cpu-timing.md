# Apple M4 thread scaling for M344700023

Four Mlucas threads using FFT radix set 0 averaged **101.11 ms per Lucas–Lehmer iteration**, compared with **169.13 ms** on two threads. The same 98-step calculation used 40.2% less arithmetic time. End-to-end times, which include launching Mlucas, averaged 115.31 and 182.59 ms per step respectively. The earlier two-thread production continuation measured 168.80 ms per iteration on the Mlucas timer. [Production record](M344700023-resume-121.log)

The subsequent four-thread production run advanced the saved test from iteration 549 to 1,477. Its 928 iterations averaged 107.59 ms on the arithmetic timer and 108.80 ms including startup and saving. [Four-thread production record](M344700023-resume-549.log)

## Measurements

Six sequential offline trials on December 9, 2026 took 90.16 seconds of wall time in total. Every trial used the same 20,971,520-double FFT on the Apple M4 (four performance cores and six efficiency cores). macOS scheduled the threads. The trial order was two threads with radix set 0, four with set 0, four with set 3, then the same configurations in reverse order.

* **Two threads, set 0** (radices 320, 32, 32, 32). Mlucas reported 15.039 and 18.111 seconds for 98 iterations. Wall times were 16.222 and 19.566 seconds.
* **Four threads, set 0.** Mlucas reported 10.019 and 9.798 seconds. Wall times were 11.383 and 11.218 seconds.
* **Four threads, set 3** (radices 20, 16, 32, 32, 32). Mlucas reported 14.243 and 14.329 seconds. Wall times were 15.744 and 16.030 seconds.

Each trial started at 4, completed step 98 with shift zero and matched all three known fingerprints. The low 64 bits were `39C3BBB9179B4691`. The residues modulo 2³⁵−1 and 2³⁶−1 were 13,681,906,543 and 40,520,913,847. The production checkpoint stayed at step 549 throughout the benchmark.

## Reproduction

The executable was the native ARM64 build of Mlucas 21.0.2 from commit `a75ab56d967e4c448c34e1f9ac5f815cf15d0cdc`, with executable SHA-256 `8d2999fb1546a00e88ab4e110c98d23fc1511e62bd22b1f4e32f2d88c8849e6b`. The saved production configuration already selects radix set 0. A four-thread production invocation with that configuration uses `-nthread 4`. [Mlucas source](https://github.com/primesearch/Mlucas/tree/a75ab56d967e4c448c34e1f9ac5f815cf15d0cdc)

The following commands replay the bounded timing trials in a temporary directory.

~~~zsh
work=$(mktemp -d)
cp "$HOME/Library/Application Support/eff-prime-search/mlucas/Mlucas" "$work/Mlucas"
cd "$work" || exit 1
for pair in 2,0 4,0 4,3 4,3 4,0 2,0; do
  threads=${pair%,*}
  radix=${pair#*,}
  ./Mlucas -m 344700023 -fft 20M -radset "$radix" -iters 98 -shift 0 -nthread "$threads"
done
~~~

## Apple GPU support

This M4 reports OpenCL C 1.2, zero double-precision capabilities and no `cl_khr_fp64` extension. A trivial integer kernel compiled with both `-cl-std=CL1.2` and `-cl-std=CL2.0`. This probe compiled the kernel without dispatching it.

PRPLL’s default FFT uses double precision. Its alternative GF31/GF61 integer transform can accommodate this exponent. The upstream `1:1K:16:512` transform has 16,777,216 words and a published capacity of 38.97 bits per word. This candidate requires 20.55. [Transform selection](https://github.com/preda/gpuowl/blob/4d0e75902d12e57dcea36f23b56bcfe364ad9df2/src/FFTConfig.cpp#L239) · [Transform capacity](https://github.com/preda/gpuowl/blob/4d0e75902d12e57dcea36f23b56bcfe364ad9df2/src/fftbpw.h#L109)

The stock PRPLL source at commit `4d0e75902d12e57dcea36f23b56bcfe364ad9df2` built natively with GCC 15. On `-ll 344700023 -fft 1:1K:16:512:202`, Apple's driver aborted inside `clCompileProgram`. A single-pass kernel build and the OpenCL 1.2 work-group-size function let PRPLL load the correct initial residue of 4. When PRPLL then requested the `fftP` kernel for the first squaring, the Metal driver returned `CL_INVALID_KERNEL (-48)`. The same error occurred at exponent 6,972,593 with a 256K-word transform and at the target exponent with the native OpenCL C 1.2 flag. Five probes took 4.896 seconds of wall time in total. None completed an LL iteration. [Build and runtime diagnostics](M344700023-prpll-m4.log) · [Upstream kernel](https://github.com/preda/gpuowl/blob/4d0e75902d12e57dcea36f23b56bcfe364ad9df2/src/cl/fftp.cl#L394)

PrMers supports Apple Silicon through its Marin integer transform. The documented 20,971,520-word range covers exponents 318,767,107 through 398,458,859. Earlier M4 runs on the nearby exponent 332,192,831 initialized that transform and displayed iteration zero. Neither bounded run reported a later iteration from which to calculate GPU speed. [PrMers architecture and size table](https://github.com/cherubrock-seb/PrMers/blob/e501da30bab163bf4a8575dbf8efb8660b9e5868/README.md#L970)
