# Moving split-radix factors into the quartic digit weights

## Protocol · December 20, 2026

Use the [joint negative fields](prime_norm_window_wheel_quarticnegfields.md)
and the [packed quartic square](prime_norm_window_wheel_quarticnegpack.md).
At the 96-unit length, test the twisted power-of-two transform with
an input scale per conjugate pair of odd children and a transposed
inverse. Absorb each scale into the two existing real digit weights
at the leaves. Require the stored weight count to stay fixed. Compare
against the same twisted split-radix kernel with ordinary weights,
and the stronger positive-twist operation count. Charge scalar products,
additions, input and output weights, and separate out unchanged work.
Keep the independent deterministic proof.

Use an actual first-row field at exponent 83,048,202. Test powers
of two from 1 through 256 using all output positions. Then run
a full 1,572,864-position channel with seeded dense inputs. Require
identical complete results with unscaled split radix and check
endpoints and interior sites by independent weighted convolution.
Include a wrong scale control. Compare ordinary three-point Fourier
squaring to the seven-product cyclic expression. Count costs for both
transform directions. Use a bounded low-priority CPU run to check
arithmetic and report CPU timing only as a diagnostic. No GPU launch,
cloud work, search, new labels or change to the discovery calendar
based on arithmetic counts alone.

### Second field after the first timings

The 10-product center with pre-scaled weights won six of six
comparisons against plain weights. The 7-product replacement
won five of six against the scaled 10 but lost on total time.
Freeze the same loop and run all six orders in reverse permutation
order on new inputs at the last positive-sign exponent of the
largest multiplier 239. Use the last root of the second selected
joint field. Report every sample. Require the same direction for
pooled saving and paired median on both fields before retaining
a CPU gain for either change. This is a single-core component test.

## Result

Moving the odd-branch constants into the existing real weights
reduced elapsed time for the full-length CPU channel by **4.629%**
over 12 matched runs, from 5.114928 to 4.878179 seconds in total.
It won 11 runs. The [C++ implementation](prime_norm_window_wheel_quarticscale.cpp)
includes weighted reads, signed permutation, three forward transforms,
the cubic square, three inverse transforms and weighted writes. It
takes one root's projected vector as input. A complete two-field step
also needs seven other channels, projection, interpolation, CRT, recoding,
carry handling and any signed correction. The timing concerns one
component on the M4. The GPU price and the full step remain unmeasured.

### Scaled transform

Write \(n=6R,\ R=2^{18}\), and \(x\) for a root of the quartic.
Choose \(g^n=-x2^{-a}\) in the base field. At \(e_j=\lceil aj/n\rceil\)
use weights \(w_j=2^{e_j}g^j\). A convolution modulo \(X^n+1\)
supplies the wrap factor \(x2^{-a}\). Pack the weighted halves
as \(A_j-i A_{j+3R}\). This computes in \(X^{3R}=-i\) with the
other factor supplied by conjugation. Send \(X\) to \(YZ\), where
\(Y^R=i,\ Z^3=1\). Index \(j\) maps to \((j\bmod R,j\bmod3)\)
and contributes phase \(i^{\lfloor j/R\rfloor}\). The bijection
and the identity \(i^3=-i\) verify the product map.

At any binary subproblem of length \(N\), let \(\rho^N=i\)
with \(\bar\rho=\rho^{-1}\). The transform evaluates a polynomial
at \(z_k=\rho^{4k+1}\). Split the coefficients at indices
\(2j,4j+1,4j-1\), using \(i\) times the final input for index
\(-1\). If \(U,V,W\) denote the respective transforms with roots
\(\rho^2,\rho^4,\rho^4\), the result at \(k\) is
\(U_k+z_kV_k+\bar z_k W_k\), with indices reduced to the child
lengths. The other three outputs use \(i z_k,-z_k,-i z_k\).
The signed leaf offset records the total wrap. There is at most
one wrap because the accumulated displacement lies in \((-N,N)\)
relative to the original length.

For both odd children multiply all their input weights by
\(c=\Re\rho\) and divide their rotation constants by \(c\).
This nonzero component exists for all \(N\ge2\) because a purely
imaginary norm-one element has order at most four. The factor
commutes with each child transform. At \(k=0\) the two rotations
now have the form \(1\pm i b\). Each uses two real products and
two additions, versus three of each for the precomputed Gauss
rotation. At \(N=2\), \(\rho=c(1+i)\) and the entire rotation
takes additions alone. Descending the tree precomputes just one
real scale \(s_j\) per leaf, shared by both real components.
The two arrays of \(n\) real weights retain their original size.

If the transform is \(T=KDP\) with signed permutation \(P\),
real diagonal \(D\) of these scales, and scaled butterfly network
\(K\), its adjoint is \(P^*DK^*\). Thus the output uses the **same**
scale \(s_j\) folded into \(1/(3R x^2w_j)\), since both cubic
centers return three times the cyclic square. Using the ordinary
inverse weight failed on all eight nontrivial reduced sizes per
field. The normalization follows from \(T^*T=RI\) by the geometric
sum. A separate dense Python basis replay verified 5,461 matrix
entries in each direction at lengths one through 64 and caught
all 39 missing signed turns and 124 inverse phase faults.

### Tests and timings

The field rows were \((v,t,a)=(1,-1,83048202)\) and
\((239,1,83050942)\). Both use a prime and root from the
[joint field catalog](prime_norm_window_wheel_quarticnegfields.md).
The input vectors are seeded uniform words reduced modulo the
field. They stress an entire projected channel independently of
particular exponentiation paths. Each field passed 3,066 direct
small coefficients and eight full-width direct sums. The initial
comparison exposed a missing cosine in the ordinary length-two
control. The direct oracle agreed with the scaled output. Restoring
the cosine in the control resolved the difference. The corrected
optimized and undefined-behavior-instrumented checks passed.

The three timed variants are 0 for ordinary with a 10-product
center, 1 for scaled with that same center, and 2 for scaled with
the [seven-product center](prime_norm_window_wheel_quarticcenter.md).
Each field uses a warm-up input and one new input per order.
All 22,020,096 output positions across the 14 inputs agreed among
the three implementations. Times are elapsed milliseconds with
one low-priority M4 thread. Allocation and construction of the
reusable tables are outside the timer.

| Multiplier | Order | Ordinary 10 | Scaled 10 | Scaled 7 |
|---:|:---:|---:|---:|---:|
| 1 | 012 | 444.850 | 403.188 | 393.911 |
| 1 | 021 | 425.822 | 403.856 | 385.551 |
| 1 | 102 | 446.061 | 414.122 | 401.214 |
| 1 | 120 | 438.242 | 408.723 | 397.863 |
| 1 | 201 | 450.946 | 446.525 | 402.972 |
| 1 | 210 | 472.802 | 446.937 | 627.649 |
| 239 | 210 | 403.498 | 382.428 | 374.757 |
| 239 | 201 | 402.905 | 382.170 | 371.426 |
| 239 | 120 | 414.531 | 418.655 | 399.466 |
| 239 | 102 | 405.294 | 392.160 | 371.614 |
| 239 | 021 | 407.792 | 378.073 | 372.385 |
| 239 | 012 | 402.184 | 401.341 | 392.764 |

Scaling alone saved 5.800% and 3.340% in the two fields, with
paired median savings 6.103% and 4.193%. Pooled savings were
4.709% with the ordinary version first and 4.550% with it second.
Removing any single pair left 4.177% to 5.125% saved. The same
compiler, hardware and code underlie both fields. The 7-product
center individually won 11 of 12 comparisons to scaled 10, but
the 627.649 ms run makes it 3.401% slower on the first field
in aggregate and .2745% slower overall. It fails the incremental
retention test. Keep the observation in the totals.

### A stronger positive-twist comparison

For a cyclic product of \(6R\) real entries, pack
\(A_{2j}+iA_{(2j+3)\bmod6R}\). The shift by three allows a shared
correction at each binary frequency. In the variable \(X\) for
even powers, the product of two odd terms advances by \(X^3\).
Under \(X=YZ,\ Y^R=Z^3=1\) the advance is \(Y^3\), independent
of \(Z\). The sign-reversed field allocation permits this cyclic
construction on the original panel. Even granting only the
uniform product floor \(.999999925654\cdot2^{128}\), the worst
six-bit load at the final exponent of either parity is .999999216
rounded up.

Take \(U=E+iO,\ V=\bar U_{-k}=E-iO\) at frequency \(k\), with
coefficients in the cubic cyclic algebra. For the binary root
\(\omega\) the output pair is
\[
 U^2-\Delta,\quad\overline{V^2-\Delta},\qquad
 \Delta=(1+\omega^{3k})(U-V)^2/4 .
\]
Expanding yields \(E^2+\omega^{3k}O^2+2iEO\) and its partner.
Use the seven-product cubic square three times, then three
fixed rotations, for 30 products per nonfixed pair. At \(R/4\)
the rotations cost six products in total. At zero \(V=\bar U\)
and only two cubic squares plus six halvings are needed. At
\(R/2\) the correction vanishes. The [control](prime_norm_window_wheel_quarticscale.py)
verified 20 real cyclic squares and all 2,976 coefficients against
schoolbook multiplication. Substituting \(\omega^k\) caught all
20 wrong phases.

### Arithmetic and price sensitivity

At \(N=2^d\), ordinary twisted split radix has \(dN\) real
products and \(3dN\) additions per direction. Scaled product
counts satisfy \(M(1)=M(2)=0\) and
\[
 M(N)=M(N/2)+2M(N/4)+3N/2-2
     = dN-(4N-(-1)^d)/3+1 .
\]
The addition saving is \((2N+(-1)^d)/3-1\). Ordinary cyclic
split radix uses \((d-3)N+4\) products and \((3d-3)N+4\)
adds for \(d\ge2\). Count all channels, both directions, both
real weights, the square and its center. Swaps and signs are
free in this count. A modular half has a separate column.

| Fields and method | Products | Adds | Halves |
|---|---:|---:|---:|
| Two ordinary negative 10 | 272,629,760 | 748,683,264 | 8,388,608 |
| Two scaled negative 10 | 255,852,608 | 740,294,688 | 8,388,608 |
| Two scaled negative 8 | 251,658,304 | 754,974,752 | 0 |
| Two scaled negative 7 | 249,561,152 | 759,169,056 | 0 |
| Two cyclic 10 | 250,609,808 | 748,683,352 | 8,388,608 |
| Two shifted cyclic 7 | 245,366,880 | 802,160,640 | 48 |
| Three ordinary negative | 276,824,064 | 736,100,352 | 0 |
| Three scaled negative | 260,046,864 | 727,711,776 | 0 |
| Three cyclic | 254,803,992 | 736,100,292 | 0 |

The [three-field geometry](prime_norm_window_wheel_quartictriple.md)
has twelve channels of \(2^{20}\) sites each. Both twist signs
are available using the \(2^{32}\) progression, with a different
digit correction from the earlier \(2^{33}\) fields. All three
listed implementations exceed the product count of two scaled
negative 8. Their lowest addition count divided by that control's
is .9638888904. Thus any common nonnegative linear pricing of the
three operation types with positive total cost for the control
gives at most **3.61112%** savings from switching to three fields
among these schedules. This is an operation-model bound. Different
instruction throughput, memory layouts, overlap, or a new circuit
can change the comparison.

To translate the uncertainty, give this component the entire
5.42950224 ms non-table budget of the original two-field model.
Price a half as one addition. At each product price take the
cheapest listed transform for each geometry. Scale by the cost
ratio, remove the threshold read and keep the setup, 12 releases,
.8 ns CPU price, independent proof and conditional probabilities
from the three-field study. This optimistic sensitivity omits
any extra digit or [conversion cost](prime_norm_window_wheel_quarticweighted.md).

| Product price in adds | Three-field ms | Modeled years for .50 |
|---:|---:|---:|
| 1 | 5.33882 | 127,860 |
| 2 | 5.37521 | 128,731 |
| 3 | 5.40307 | 129,398 |
| 4 | 5.42302 | 129,876 |
| 5 | 5.43801 | 130,234 |
| 8 | 5.46669 | 130,921 |
| 12 | 5.49788 | 131,668 |

Above 4.4000512 additions per product, even the two-field scaled
7 beats each listed three-field transform in that arithmetic
model. The .9638888904 floor gives 125,338 years, so the previous
123,842-year projection depends on its coarser direct-addition
pricing. Actual end-to-end prices remain open. The next comparison
needs the same full-length cyclic and scaled negative channels
with matched field reduction and equal input/output work.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 clang++ -O3 -Wall -Wextra -Werror -std=c++17 prime_norm_window_wheel_quarticscale.cpp -o /tmp/prime_norm_window_wheel_quarticscale
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_norm_window_wheel_quarticscale --pairs
rtk proxy /usr/bin/time -l nice -n 19 clang++ -O3 -DQUARTIC_HOLDOUT -Wall -Wextra -Werror -std=c++17 prime_norm_window_wheel_quarticscale.cpp -o /tmp/prime_norm_window_wheel_quarticscale_holdout
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_norm_window_wheel_quarticscale_holdout --pairs
rtk proxy /usr/bin/time -l nice -n 19 clang++ -O2 -fsanitize=undefined -fno-sanitize-recover=undefined -Wall -Wextra -Werror -std=c++17 prime_norm_window_wheel_quarticscale.cpp -o /tmp/prime_norm_window_wheel_quarticscale_san
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_norm_window_wheel_quarticscale_san
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_quarticscale.py
~~~

The two optimized paired runs took 9.25 and 8.77 CPU seconds,
9.53 and 8.82 wall seconds. The final instrumented run used
1.74 CPU and 1.78 wall seconds. The cost replay took .74 CPU
and .84 wall seconds. Peak RSS including these builds was
139,771,904 bytes. Preliminary probes, development runs and the
separate field and center checks are additional. No GPU, cloud
or target primality search.
