# A five-pass integer square for the dense Proth proof

At the [dense row's proof budget](grid_parallel_pelldiskmiddenseproof.md),
a direct 51-pass radix-two transform would spend **411.24 days** on
field-array traffic alone at 320 GB/s. Grouping the stages reduces the
same transform to **five logical read/write passes**. With a separate
64-bit load for each external twiddle this requires 62.52 GB/s over
a full year or 126.78 GB/s over 180 days. Both targets leave out
carry propagation, modular reduction, checks and candidate selection.

The [offline replay](grid_parallel_pelldiskmiddensetime.py) checks
the exact arithmetic on reduced inputs and individual tiles at both
production transform lengths. The GPU figures below are traffic and
operation budgets. A sustained dense-row GPU measurement remains open.
An [alternative using three passes and local carries](grid_parallel_pelldiskmiddensetiles.md)
completed two full-size steps on the CPU. Its reduced traffic comes
with a 64 KiB middle tile and slower measured CPU times than GMP.

## What the local T4 logs measure

The replay checks the device string, transform plan, segment endpoints
and cumulative Gerbicz checks from the [trial logs](../../broad-screen/cuda/report.json)
and reconstructs the [archived rates](../../broad-screen/cuda/summary.json).
Each row used two timed blocks of 2,048 steps on a Tesla T4 with
Mersenne plan `1:512:9:1K:101`.

| Mersenne exponent | Block 1 seconds | Block 2 seconds | Checked ms per step |
|---:|---:|---:|---:|
| 337,223,773 | 13.548829 | 13.853093 | 6.689922 |
| 332,268,407 | 14.757691 | 14.987031 | 7.261895 |

Both timings fall below even the five-pass array traffic time of
8.389 ms at 320 GB/s for the specific integer-square layout below.
The Mersenne transform uses a different wraparound rule and plan.

## Exact coefficient recovery

Let \(N=1+k2^q,\ q=332192812,\ k=1+30j,\ 0\le j<2^{27}\).
Both signed reductions square a state with \(|v|<N\).
Use the [existing Goldilocks arithmetic](grid_gold_transform.hpp) with
\(p=2^{64}-2^{32}+1,\ B=2^{20}\). Expand \(|v|\) in **unsigned**
base B, pad with zeros to \(n=2^{25}=32^5\), transform, square
pointwise and invert. The small k allows a separate scalar reduction
after recovering the exact square. The [six-transform design](grid_parallel_pelldiskproof.md)
also had to handle a multiplier of over two million bits.

| k | Maximum digits m | Maximum coefficients | Bound \(m(B-1)^2\) |
|---|---:|---:|---:|
| 301 | 16,609,642 | 33,219,283 | 18,262,459,679,269,286,250 |
| Up to 32 bits | 16,609,643 | 33,219,285 | 18,262,460,778,778,816,875 |

Since \(2m-1<n\), convolution has no wraparound. Each coefficient is
nonnegative and at most \(m(B-1)^2<p\). An incoming carry of at most
\(m(B-1)\) gives the same bound on the outgoing carry by division by B.
Even the sum before division is at most \(mB(B-1)<p\).
This uses the full unsigned range. A centered lift would interpret
some positive coefficients as negative. Tripling at set prefix bits
comes after the scalar reduction.

## Grouping the passes

Write \(\omega_M=7^{(p-1)/M}\bmod p\). In a length \(M=1024d\)
transform, fix \(0\le x<d\) and read the 1,024 values at
\(x+ad,\ 0\le a<1024\). For each \(0\le k<1024\) the tile returns
\[
 \omega_M^{xk}\sum_{a=0}^{1023}v_{x+ad}\omega_{1024}^{ak}.
\]
The remaining transforms have length d in x, since the output
frequencies are \(k+1024l\). The code splits \(a=32u+v\) and
\(k=k_1+32k_2\). Transform in u, multiply by
\(\omega_M^{(x+vd)k_1}\), transform in v and multiply by
\(\omega_M^{32xk_2}\). The inverse reverses these operations
using inverse roots. Normalize once at the end by
\(n^{-1}=2^{167}\bmod p\), since \(2^{96}=-1\bmod p\).

Two such splits take the length from \(32^5\) to \(32^3\) to 32.
At length 32, keep the forward transform, pointwise square and
inverse together locally. Then undo the two outer splits. This gives
two forward passes, one middle pass and two inverse passes.
Each outer tile has 8 KiB of field data. The inner 32-point root
is \(2^{78}\bmod p\), so all local twiddles are powers of two.
The logical count assumes tile-local scratch and charges no extra
global transposes. The Python replay checks the strided indexing.
Strided transactions, scratch spills and synchronization can add cost
on hardware.

## Throughput requirements

Use the maximum combined count \(D=415259278\) for generation and
independent recheck. A 365-day schedule allows **75.942915 ms**
per square before other work. A field-array pass reads and writes
all n 64-bit entries once, costing \(16n\) bytes. The external
twiddle count, skipping zero indices on either side, is
\[
 T=2\sum_{i=2}^{5}(n/32^i)(32^{i-1}-1)31=257949698 .
\]
The two directions together cost \(25n=838860800\) radix-two
butterflies, plus T external twiddle products and n pointwise squares.
This gives **11.046 billion butterflies/s** and **3.838 billion
external products and squares/s** over 365 days. Those rates must
be achieved together with the memory traffic.

| Model | GB per step | ms at 320 GB/s | Days at 320 GB/s | GB/s for 365 days | GB/s for 180 days |
|---|---:|---:|---:|---:|---:|
| Radix two, each stage and square separate | 27.380 | 85.564 | 411.24 | 360.54 | 731.09 |
| Radix 32 with fused middle, nine passes | 4.832 | 15.099 | 72.57 | 63.62 | 129.02 |
| Two-stage tiles, five passes | 2.684 | 8.389 | 40.32 | 35.35 | 71.68 |
| Five passes plus T table reads | 4.748 | 14.837 | 71.31 | 62.52 | 126.78 |
| Same plus two extra field-array passes | 5.822 | 18.193 | 87.44 | 76.66 | 155.45 |

The first three rows count array traffic alone. The last row gives
sensitivity to extra sweeps. Actual carry and reduction traffic depends
on the implementation. The 320 GB/s assumption is the [prior T4
bandwidth model](grid_parallel_pelldiskproof.md#experiments-and-budget).
Arithmetic can overlap data transfers, and measured effective bandwidth
can be much lower than peak.

## Controls

At the two production lengths the replay compared 6,144 output entries
at offsets \(0,1,d-1\) with a separate radix-two 1,024-point transform
and checked the inverse. At \(q=321772\), matching the target modulo
960, it squared two dense signed states for \(j=10,2^{27}-1\) with
32,768-point transforms. The 321,781- and 321,804-bit cases agreed
with the exact GMP square and the two residue conventions used by the
producer and verifier. A third square used 16,384 maximal digits to
stress carry propagation. The largest transform was tested tile by tile
at sampled offsets only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensetime.py
~~~
