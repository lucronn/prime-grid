# Split transforms for the sparse real quartic

## Protocol · 2026-12-18

Test one exact square in the [real quartic](quadratic_real_companion.md)
for both signs of the sparse [line parameter](quadratic_line_start.md).
Use \(j=256,\ L=2^j,\ K=2^k,\ X=K/L,\ R=1024K\),
\(k=1032,1280,1664\). Take the odd multipliers \(L/8+1\),
\(3L/16+1\) and \(L/4-1\), and \(b=\sigma-mX,\ \sigma=\pm1\).
Use the sparse generator, its shift, a near-limit signed vector,
a repeated half-digit pattern and a seeded dense vector. Require
every coefficient of the square to match exact integer polynomial
reduction. At each transform frequency check a square from the four
signed roots against reduction by \(\theta^4-4\theta^2+2\). Verify
the centered CRT lift and the integral Montgomery identity separately.
Dropping two moduli should corrupt at least one coefficient.

Use balanced 40-bit digits and four primes supporting the target
power-of-two length. Price a materialized transform, then give it
free arithmetic and free spectral traffic and retain just a dense
state write. Charge both proof paths against the same
one-year and 320 GB/s assumptions. Reject literal independent
search if the write budget alone exceeds a year at the favorable
line-law test count. The density transfer to the sparse progression
is a sensitivity calculation. No target powers, GPU or prime labels.

## An exact four-lane square

Let \(t=\sqrt2,\ \theta^2=2+t,\ \theta'=(t-1)\theta\).
Use the basis \(1,\theta,t,\theta'\). In these coordinates the
normalized generator and its short multiplier are
\[
 \Gamma=1+XW,\qquad W=\sigma L\theta-
 ((1+\sigma)L+\sigma m)(t-\sigma\theta').
\]
Indeed the real generator on the line, divided by the unit
\(1+\theta'\), is \(1+(b-K)\theta+K\theta^2\).
Dividing by \(1+\sigma\theta\) gives this \(\Gamma\).
The identities
\[
 \theta'^2=2-t,\quad \theta\theta'=t,\quad t^2=2,\quad
 t\theta=\theta+\theta',\quad t\theta'=\theta-\theta'
\]
give \(\|PQ\|_\infty\le7\|P\|_\infty\|Q\|_\infty\) by taking the
absolute row sums of the multiplication table. In particular
\(\|W\|_\infty\le9L/4\), so multiplication by \(W\) has
operator norm at most \(16L\).

Use \(\|P\|_\infty\le32K\). The independent reduction check forms
the full centered vector \(q=[P^2(1-XW)]_R\). Since \(2j+10\le k\),
\(R\mid X^2\) and \(1-XW\) is the inverse of \(\Gamma\bmod R\).
Thus
\[
 U=(P^2-q\Gamma)/R,\qquad
 \|U\|_\infty\le7(32K)^2/R+(1+16K)/2<16K.
\]
One additional doubling stays inside the input bound. The replay
uses the full inverse expression as a reference for divisibility
and growth. A short-multiplier reduction can use the same
coefficient square.

Expand each coordinate in balanced base \(2^{40}\), digits in
\([-2^{39},2^{39})\). Let \(D=\lceil(k+7)/40\rceil\) and let
\(n\) be the least power of two at least \(2D-1\).
Padding to that length avoids cyclic wrap. Each coefficient of
the raw square in each basis coordinate has magnitude at most
\(B_0=7D\,2^{78}\) before carry propagation. Use these
prime and generator pairs.

| Prime | Generator used |
| ---: | ---: |
| 2,013,265,921 | 31 |
| 1,811,939,329 | 13 |
| 998,244,353 | 3 |
| 469,762,049 | 3 |

For each \(p,g\) the replay checks primality by trial division and
the order of \(\omega=g^{(p-1)/n}\) by its half-power. Write
\(\zeta=g^{(p-1)/16}\). The four distinct roots of
\(f(T)=T^4-4T^2+2\) are \(\zeta^i+\zeta^{-i}\),
\(i=1,7,3,5\). At each frequency apply the four rows
\[
              E_r=(1,r,r^2-2,r^3-3r)
\]
to the transformed coefficient vector. Square each entry and
return by \(\operatorname{diag}(4,8,8,8)^{-1}E^{\mathsf T}\).
Indeed \(E^{\mathsf T}E=\operatorname{diag}(4,8,8,8)\) by the
power sums of \(f\). This inverse is checked in every field.
The control instead squares the ordinary degree-three polynomial
with coefficients \((a-2c,b-3d,c,d)\) for an input \((a,b,c,d)\),
reduces top down by \(T^4=4T^2-2\), then converts back.

After four inverse transforms per prime, centered CRT recovers
the integer convolution because \(\prod p>2B_0\).
The replay evaluates at \(2^{40}\) directly and compares all
four full integers with a second ordinary polynomial square.
For a device implementation the prime products fit in unsigned
64 bits even when summing four products before reduction,
since each prime is below \(2^{31}\). The CRT product fits in
128 bits and needs multiword operations on a 32-bit lane.
The 40-bit digits also need packing and signed carry propagation.

## Controls

Run the [standard-library replay](quadratic_line_ntt.py) with
one low-priority thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_ntt.py
~~~

The three digit counts were 26, 33 and 42, padded to lengths
64, 128 and 128. The five inputs in each case used \(\Gamma\),
\(\Gamma+\theta\), both signs at the \(32K\) bound, a repeating
half-digit with alternating coordinate signs and a dense sample
from seed 20261218. All 38,400 frequency comparisons, 90 exact
integer squares and 90 reduction checks passed. Using only the
first two primes changed 9,510 of 38,400 padded integer coefficients.
The Apple M4 run used 0.55 CPU seconds, 0.56 wall seconds and
16,957,440 bytes peak. This checks arithmetic at small sizes.

## Materialized traffic and search cost

At \(k=83,048,208\), \(D=2,076,206\) and \(n=2^{22}\).
The replay checks that every prime supports the target length,
using only the small root orders. One full spectrum across all
four fields occupies \(4\cdot4\cdot n\cdot4=268,435,456\)
bytes. The 32 transforms in a square require 1,476,395,008
radix-two butterflies, plus 67,108,864 pointwise squares and
the basis conversions. Even granting 16 GiB, two spectra per
candidate allow only 32 concurrent candidates before states,
CRT, twiddles or scratch. Serializing the fields reduces the peak
allocation and keeps the same aggregate spectral size.

For a dense packed state use \(S=\lceil4(k+7)/8\rceil\) bytes.
For a fully materialized spectrum write \(P=256\) MiB.
The binary base-two chain starting at its leading bit uses
\(4k-1=332,192,831\) squarings, since
\(2K^4<N<4K^4\). Use the favorable
[independent-model endpoint](quadratic_line_start.md) of
4,725,323 trials plus one independent proof replay. Keep the
75-day reserve and 1 ms per raw index at \(2^{24}\) indices.
At the project's [320 GB/s assumption](quadratic_neighbors.md),
each row prices only the stated traffic. The last row charges
22 forward stages, the pointwise step and 22 backward stages
each reading and writing the full spectral width.

| Charged per square | Bytes | ms per square | Days per path | T4-years for 50% |
| --- | ---: | ---: | ---: | ---: |
| Dense write \(S\) | 41,524,108 | 0.12976 | 0.49892 | 6,459.21 |
| Dense read and write \(2S\) | 83,048,216 | 0.25953 | 0.99783 | 12,918.21 |
| One spectral spill \(2S+2P\) | 619,919,128 | 1.93725 | 7.44838 | 96,427.57 |
| Separate stages \(2S+90P\) | 24,242,239,256 | 75.75700 | 291.27236 | 3,770,839.25 |

The single-year budget permits 5,104.45 streamed bytes per square
at this test count. Even the first row gives all transforms,
coefficient products, reductions, input reads and extra digit
steps zero incremental cost. Actual acquisition, rejected starts,
carry handling, proof recovery and retries would have to fit the
reserve or be charged separately. These are conditional traffic
floors for schedules that materialize the indicated data at device
memory bandwidth. A fused schedule can avoid particular spills.
The density on this sparse family and sustained device throughput
are unmeasured. The experiment rejects the independent dense-write
schedule at the modeled odds. A method sharing whole chains or
discarding most candidates much earlier would need a separate price.
