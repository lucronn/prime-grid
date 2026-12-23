# How narrow can the compact square be?

## Protocol · December 20, 2026

On the [compact panel](prime_norm_window_wheel_nativefold.md)
\(N=L^2+uL+1,\ L=2^{166096404},\ u=3+6i,\ 0\le i<2^{27}\)
seek a shorter exact transform. Price the same candidates
at the same attainable odds, charging any field restriction,
sieving, layout and correction steps. The 10M reference uses
two 61-bit fields. Test \(2n=k2^{18}\) at \(k=32,33,34,35,36\).
Prefer the smallest length passing the whole coefficient
bound for four fields below \(2^{32}\) and a two-field
comparison below \(2^{64}\). Keep the physical word size
distinct from the ideal packed bit count. No GPU or target
powers. Use one low-priority thread with a first-pass aim
of five CPU seconds.

1. Derive the exact complete cyclic coefficient envelope
   with repeated phases. Exploit the triangular ends of
   the raw square, top trit correction, and known parity
   to try the cap
   \[
   (u+2)\left[(n+(2r\bmod n)-\gcd(n,r))2^{\lfloor2r/n\rfloor-1}
   +4u2^{\lfloor r/n\rfloor}+2u^2\right].
   \]
   This extends the suggested 9M argument of the
   prime-researcher agent. Check all small \(r,n\)
   over a grid including constant radix, ties, odd periods
   and the rollover at \(2r\bmod n=0\). Seek witnesses
   against dropping parity or treating the two large raw
   ends as full linear convolutions. Check magnitude and
   carry safety for a modular product near \(2^{128}\)
   without assuming signed 129-bit native arithmetic.
2. Enumerate prime fields \(p<2^{32}\) with \(n/2\mid p+1\).
   Compare requiring \(2n\mid p+1\), relaxing to \(n\mid p+1\)
   and then allowing the half period when both split roots
   are squares. Use the four largest qualifying primes per
   candidate, checking the actual product. Compare two primes
   from a common pool of 16 near \(2^{64}\), with certified
   orders for all five geometries and the old 10M.
   Require explicit inverse transforms, Frobenius accounting
   and CRT recovery in toy controls testing each period
   class, trit and representative bound. Include failures
   from a wrong frequency pairing. Compare against the
   existing schoolbook square and direct integer arithmetic.
3. Count the whole compact panel after the exact wheel
   through \(2^{14}\) by segmented marking. Sample 4,096
   ranks uniformly with replacement from these survivors,
   independent of the earlier two endpoint samples in the
   sense of drawing anew from the whole frame. Use a new
   recorded seed. Validate membership independently by
   direct modular tests on a subsample. Compare all three
   32-bit ladders at five widths and the five wide-field
   comparisons with the **same** two 64-bit fields for
   the matched 10M reference. Include the first and last
   full-frame ranks and a duplicate in rank-selection
   controls outside the estimates. Report joint one-sided
   99% lower bounds under the random-sampling model
   with Bonferroni over 20 proportions. The field check
   is a computation cost screen and supplies no prime
   information.
4. Use the existing prime model after the actual wheel
   as one sensitivity. Require the supply lower bound to
   exceed the test count before publishing a .50 price
   there. Compare the previous deeper model only with a
   separately stated supply hypothesis. Include proof,
   independent replay, handoffs, preparation, transport,
   75 reserve days and .002002 execution loss. Determine
   break-even price changes for the narrower geometry.
   Reject an overall time gain if the direct overlapping
   reference still wins. Keep actual T4 timings open.

### Analytic correction before running the grid

At \(2r\bmod n=0\) the putative upper branch starts at
\(t=n\), outside the phase domain. Use the lower peak
\((2n-g)2^{\lfloor2r/n\rfloor-2}\) with \(g=\gcd(n,r)\)
and count failures of the proposed formula. For example
\(n=2,r=3\) gives six versus four. Keep the original
physical formula on the other branch. The rank sample
seed is 5185437398319610217. The wide-field sample
uses the same first two splitting primes per label across
all geometries. The small-field comparisons use the same
chosen labels on a padded or two-wide-field reference,
with any field mismatch charged explicitly.

### Toy field failure

The first run reached 41,052 coefficient sites and confirmed
150 failures of the uncorrected branch. I interrupted the
toy field generator after 23.72 CPU seconds. It demanded
all four period classes at \(u=3\). Half periods there
require \(2-u=-1\) to be a square at \(p=3\bmod4\),
which is impossible. Keep both multipliers and cap each
toy search at 2,048 consecutive indices. Require the
two even classes on \(u=3\) and collect additional
full-period fields in their place. Check that some
other toy cases use half periods. Keep the actual panel
test and include the interrupted run in cumulative cost.

The bounded attempt reached a further exception. With
\(n=8,r=307\) a half-period prime is 3 modulo 8 and
the scale \(2^{-r}\) is a nonsquare. Test whether the
**scaled** root is a square, retaining the original
toy exponents and \(u=3\) case. Require its half-period
absence only for even \(r\) or \(p=7\bmod8\). At
physical height \(r\) is even. Verify the relation
using both roots and a separate Legendre calculation.

## Result

The 8.25M square fits the full range of compact multipliers
at two suitable near-64-bit primes. It also fit four
32-bit fields on all 4,096 sampled wheel survivors after
relaxing the root requirement. Compared with the same
labels and same pair of wide primes on the 10M geometry,
this reduces spectral storage by **17.5%**. The 8M
version needs more information for certain multipliers.
The measured quantities here are coefficient limits,
sample coverage, exact wheel sizes and local CPU costs.

### An envelope with repeated phases

Write \(g=\gcd(r,n),\ a=\lfloor2r/n\rfloor,\ v=2r-an\).
Use the [centered square](prime_norm_window_wheel_nativefold.md)
with \(e_j=\lceil jr/n\rceil,\ w_j=e_{j+1}-e_j\).
Before top adjustment put every digit at its negative
endpoint. This simultaneously maximizes each absolute
raw coefficient by the triangle inequality. For output
site \(i\) let \(t=(-r(i+2))\bmod n\). The maximum
ordered term with \(j+k=i\bmod n\) equals
\[
 2^{\lfloor(2r+t)/n\rfloor-2}
 2^{[(-r(j+1)\bmod n)>t]} .
\]
Indeed its exponent is \(e_{j+1}+e_{k+1}-e_{j+k}-2\).
Over \(n\) first indices each phase multiple of \(g\)
occurs \(g\) times. The full sum is the first power of
two times \(2n-t-g\). It decreases between jumps. Its
maximum is at \(t=n-v\) if \(v>0\), at zero otherwise.
Both occur at \(i=0\). Thus
\[
 H=\begin{cases}
 (n+v-g)2^{a-1}&v>0,\\
 (2n-g)2^{a-2}&v=0.
 \end{cases}
\]
The second case covers both integral and half-integral
radix logarithms. The incorrect first branch at zero
failed 150 times in 1,782 geometries. The corrected
formula matched all 41,052 sites including repeats.

At \(b=\lfloor r/n\rfloor\), increase the digit limit
at residue zero by \(u\) to cover both adjusted inputs.
There are at most two affected ordered terms in a complete
cycle and the weight is at most two, so use
\(H'=H+4u2^b+2u^2\). The two end blocks \(C_0,C_3\)
use complementary portions \(P,T\) of a single cycle
of bounds. The middle blocks \(C_1,C_2\) use the full
cycle plus \(P,T\), respectively. In particular
\[
 |C_1-uC_0-C_3|,\quad |C_2-C_0-uC_3|
 \le (u+2)H' .
\]
This uses the actual triangular ends. For a square, an
odd raw coefficient at index \(j\) is possible only for
even \(j\) with \(2e_{j/2}=e_j\). Its parity then equals
that of the adjusted input digit at \(j/2\). Apply the
same two linear forms modulo two. With odd field product
\(Q\), lift the residue \(z\in[0,Q)\) as \(z\) if its
parity agrees and \(z-Q\) otherwise. This is unique if
\((u+2)H'<Q\). Without parity the symmetric threshold
would be \(Q/2\).

| Width | Bound divided by \(2^{128}\) at \(u=805306365\) | Attained magnitude divided by \(2^{128}\) |
|---|---:|---:|
| 8M | 3.6028089521 | 3.6028082237 |
| 8.25M | .6964441550 | .6964439724 |
| 8.5M | .1536034056 | .1536033595 |
| 8.75M | .0362035860 | .0362035743 |
| 9M | .0092339574 | .0092339543 |

For the witness use the negative endpoints only at
\(n+1,\ldots,2n-1\), with zero top. The second output
at zero has magnitude \(u(H-2^{2b})\). In particular
8.25M needs parity for this interval lift.

### A local collision at 8M

The prime-researcher agent supplied a stronger obstruction.
For **any odd** \(2^{96}<Q<2^{128}\) at the largest
multiplier, a legal square has folded pair \((0,-2Q)\)
at site zero. It matches zero in both residues and both
parities. Set the origin and midpoint in each half to
zero. In each pair \(j,n-j\) of the upper half choose
the corresponding lower digits to be the upper digits
times a common sign \(\sigma\) for that pair.
Then \(C_0=0,\ C_1=C_3\) and \(C_2\) is twice the signed
sum of the contributions to \(C_3\). The two outputs
are \(0,-(u-2)C_3^+-(u+2)C_3^-\).

Here \(g=4\). The only remaining unordered pair with
zero phase is \(n/4,3n/4\). Give it unit digits and
positive sign to contribute two. Each other pair has
weight two and at least one digit of width 40, because
the two nonzero fractional phases sum to one and
\(\{r/n\}>1/2\). Split these pairs equally, \(2^{20}-1\)
per sign. By filling products with one fixed digit and
using a final remainder pair, realize \(C_3^+=4x+2\)
and \(C_3^-=4y\) for arbitrary
\(0\le x,y\le(2^{20}-2)(2^{38}-1)(2^{39}-1)\).
Put \(A=u-2,\ B=u+2,\ T=(Q-A)/2\). Choose
\(x\) in the \(B\) integers starting at
\(\lfloor T/(2A)\rfloor\) satisfying \(Ax=T\bmod B\).
The solution exists since \(\gcd(A,B)=1\). Then
\(y=(T-Ax)/B\) is an integer. The endpoint inequalities
in the [collision replay](prime_norm_window_wheel_foldcount.py)
give both capacities and nonnegativity. This rules out
a decoder using only that site's four observations.
An input-dependent bound or additional data remains possible.

### Field availability and carries

For the wide comparison use \(P=505990097141760\), the
least common multiple of 32, 33, 34, 35, 36 and 40 times
\(2^{28}\). Among values \(jP-1<2^{64}\) take the first
16 descending with the norm-one order certificate from
the earlier work. Order divisible by \(2^{33}\) modulo
every prime divisor proves primality. The smallest pair
product exceeds \(.99169\cdot2^{128}\). For each
multiplier use its first two splitting fields on both
sides of the comparison. The product always suffices at
8.25M or wider **if** such a pair exists.

At 32 bits the [replay](prime_norm_window_wheel_narrowfold.py)
uses exact trial division after a cheap power prefilter.
For each split root \(t\), set \(y=t2^{-r}\). If
\(p=jn-1\), let \(\zeta\) be a norm-one primitive
\(n\)-th root. Its square root \(\eta\) in the quadratic
field is \((1+\zeta)/\sqrt{2+\zeta+\zeta^{-1}}\).
The square root of the real denominator can be imaginary.
For nonsquare \(y\) the earlier twist uses \(\eta\)
times a real scalar. Now \(\eta^p=(-1)^j\eta^{-1}\),
so the paired frequency is \(-k+jn/2-1\bmod n\),
and for square \(y\) it is just \(-k\).

If \(p=jn/2-1\) with \(j\) odd, take the square root
of a primitive norm-one root of order \(n/2\) to get
\(\zeta\) of order \(n\). Require square \(y\). Its
\(n\)-th root may be chosen real since \(n\) is coprime
to \((p-1)/2\). Pair frequency \(k\) with \(pk\bmod n\).
The test for both scaled roots is the Legendre symbol of
\((2-u)2^{-r}\) by \((1+t)^2/t=2-u\).
At physical size \(r\) is even. Fixed frequencies in
all cases are real. The four largest qualifying fields
maximize the available product.

Avoid materializing a scaled coefficient in signed
128-bit arithmetic. Store sign and unsigned magnitude
from the lift. Split \(|z|=b_i H+\ell\) at the actual
radix and put \(s\) equal to the signed multiplier of
magnitude 1, 3 or 6. The new centered carry is
\[
 sH+\lfloor(s\ell+c+b_i/2)/b_i\rfloor .
\]
The remainder of the small numerator gives the digit.
The physical first and second carry bounds are \(2^{96}\)
and \(2^{93}\). The largest second-pass injection plus
incoming carry is below \(2^{127}\). Three-digit groups
have at least 105 bits. Incremental CRT may use one
new residue at a time, keeping the partial lift below
the running product. The Python control instead uses
the direct full sum for independent reconstruction.

At the three toy sizes the controls checked 288 root
channels including ten selected half-period fields.
A plain opposite-frequency pairing gave 2,496 wrong
comparisons. All 1,152 coefficients and 108 scaled
squares agreed with direct arithmetic. Dropping a field
broke 18 squares. At injected CRT endpoints a centered
lift failed 24 values and direct signed multiplication
overflowed its nominal range 210 times. The agent
independently reviewed the phase count, carry scheme,
sample, pairing and candidate selection.

### Candidate supply

Two segmented sieves with different tile lengths and
strike updates gave **23,275,315** survivors from
134,217,728 positions at primes through \(2^{14}\).
The 8M sufficient bound can pass at most the first
37,253,634 raw slots, containing only 6,459,743 wheel
survivors even granting the largest possible product.
The first and last survivor indices were 2 and
134,217,726. The 4,096 resampled multipliers sum to
276,483,440,568. All reported counts additionally
require the wide pair for the common reference. No
wide pair was missing in this sample.

| Width | Catalog size | Require \(2n\) | Allow \(n\) | Allow \(n/2\) | Two wide | Same four counts without parity |
|---|---:|---:|---:|---:|---:|---|
| 8M | 208 | 840 | 967 | 1,009 | 1,109 | 442 / 496 / 513 / 568 |
| 8.25M | 316 | 4,038 | 4,096 | 4,096 | 4,096 | 2,232 / 2,537 / 2,617 / 2,944 |
| 8.5M | 183 | 4,092 | 4,096 | 4,096 | 4,096 | 4,086 / 4,095 / 4,096 / 4,096 |
| 8.75M | 260 | 4,096 | 4,096 | 4,096 | 4,096 | 4,096 / 4,096 / 4,096 / 4,096 |
| 9M | 258 | 4,096 | 4,096 | 4,096 | 4,096 | 4,096 / 4,096 / 4,096 / 4,096 |

Columns use divisibility of \(p+1\). For each of the 20
parity proportions subtract \(\sqrt{\log(2000)/(2\cdot4096)}
=.030460541\) and multiply by the frame size, rounding
down. Hoeffding and a union bound give joint 99% lower
limits under uniform sampling with replacement. The
8.25M limits in order are 22,236,754 and 22,566,336
for each remaining option. These are supply bounds at
this sieve depth. No prime labels or deeper supply
inferences enter the sample.

### Matched price

Assume independent prime probability
\(14e^\gamma/332192809\) on the chosen TF14 survivors.
The model after .002002 execution loss crosses from
.499999965284 to .500000002665 at 9,287,794 tests.
Supply confidence and modeled prime probability are
separate. Each position has 100 million digits and
the original deterministic base-three proof and
base-six independent replay. Charge 1,000 s setup,
.001 s per raw slot for generation, wheel and field
screen, eight bytes per input and reply at 320 GB/s,
a second handoff per power, .060 / .090 s for the
sparse products, 75 reserve days and one replay.
Require each of 332,192,807 squares per path to include
all residue operations, checks, transfers and two scans.

The M4 and T4 sensitivity prices each square at
6.6899224 ms times spectral bits divided by the 9M
Mersenne reference. Four 32-bit or two 64-bit slots
per position are both charged 128 bits.

| Width | Modeled .50 years | Saved vs 10M at 128 bits | Ratio |
|---|---:|---:|---:|
| 8.25M | 834,168.55 | 17.50% | 1.2121× |
| 8.5M | 859,446.37 | 15.00% | 1.1765× |
| 8.75M | 884,724.19 | 12.50% | 1.1429× |
| 9M | 910,002.01 | 10.00% | 1.1111× |
| 10M | 1,011,113.28 | — | 1.0000× |

The 10M break-even square is 10.341909 ms in this
model. At a hypothetical 122 packed bits it is 9.857132
ms and 963,717.37 years, reducing the 8.25M advantage
to 13.44%. Availability of two older 61-bit fields on
the same positions has not been established. At the
[previous final cutoff](prime_norm_window_wheel_nativefold.md),
assuming sufficient supply and the earlier conditional
prime law, the serial 8.25M price is about 319,709
years versus 356,409 for the 128-bit 10M reference.
Neither price beats the prior overlapping projection
near 138,000 years. No full-width throughput has been
measured. The next experiment varies the exponent to
supply more small multipliers under a narrower cap.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_narrowfold.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_foldcount.py
~~~

The completed main run took 2.49 CPU seconds and the
independent census .25. Including both earlier failures,
26.76 CPU and 26.89 wall seconds on one low-priority
M4 thread, peak 27,656,192 bytes. No GPU, cloud or
production powers.
