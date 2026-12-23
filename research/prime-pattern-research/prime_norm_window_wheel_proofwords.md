# One-word multipliers in the dense Euler proof

## Protocol · December 20, 2026

For the [original single-band law](prime_norm_window_wheel_sameband.md)
at 20 × 491,714 positions keep the two Euler witnesses,
guard and independent verification. The previous
[binary price](prime_norm_window_wheel_binaryline.md)
allows 110,880,946 products at .002 s for the primary
and .003 s for the replay, using two or three modular
additions. Test whether fewer products at larger
scalar widths buy a net proof saving. Keep acquisition
and probability losses in the calendar. The
[direct reciprocal route](prime_norm_window_queueprice.md)
already has a different sparse exponent.

1. Compare ordinary binary, fixed four-bit blocks, a
   sliding four-bit window, and a greedy variable-width
   window with maximum digits 39 at base three and 23
   at base six. Prove or refute optimal product counts
   for unsigned positive digits at these limits. Check
   shorter final words, all leading carries, the
   isolated low bit and the actual signed-norm proof
   guard. Require a tail no larger than the earlier
   \(2^{-293}\) raw debit for both paths together.
   Try the independent prime-researcher proposal of
   40,000 extra windows and a Laplace parameter .0025.
   Test the renewal identity by exhaustive short inputs,
   loss from ignoring dependence inside a longer prefix,
   and exact power reconstruction against a separate
   implementation. Apply the marginal wheel charge
   before union over ranks.
2. For a scalar \(a<2^{62}\) and \(0\le x<N\) propose
   the quotient from the leading 64 normalized bits.
   Seek a single carry scan with an optional correction.
   In a second implementation use an upper quotient
   and GMP multiplication and subtraction by a limb.
   Check both against unrestricted arithmetic including
   near-zero and near-modulus values, all-ones high
   words, the actual top width 41, a nonzero top carry
   and forced corrections. Require observed failures
   of skipping each correction. Include the cost of
   the quotient, carry and final comparison. Check
   the exact proof powers on the pilot integers.
3. Time the primary and replay scalar components
   separately against the old addition chains and
   the same kernel on one-bit digits. Use supplied
   residues and the same bitstream in each comparison.
   Charge window generation and table preparation.
   Test 64, 512, 4096 and 16384 limbs. Use a fixed
   generated stream and reverse order. Report all
   pooled CPU times, regressions, checksums and
   worst-case corrections. Keep square costs separate
   and grant no measured full-size or T4 speed.
   Reject a measured component saving if the old total
   addition time wins in either pooled order. No
   production candidates, GPU or cloud. Aim under
   three CPU seconds on one offline M4 thread.
4. Report proof and replay calendars at a range of
   scalar prices, including the break-even multiplier
   by path and jointly. Preserve the earlier scaled
   price for a matched proof comparison and show any
   independent improvement from the actual exponent
   length separately. Require a matched .50 crossing
   including carry tails, prior setup, scan, seeds,
   transfer, reserve, false marks, proof and replay.
   An unfunded reader remains an open cost.

## Result

Two variable-width windows cut the projected dense proof
and independent replay from 57.86 to **53.66 days** at
the original per-product prices. The saving is 7.25%
or 1.0782× for this stage. The old addition chains lost to
the windows on each local control. A production price
for either kernel is open.

### Proof and count

Write \(R=166096404,\ A=110730965,\ D=2^A,\ W=221461835\).
In the original uniform draw
\[
 N=2^{2R}+1+D(3+18v),\quad 0\le v<2^W .
\]
The [single band](prime_norm_window_wheel_sameband.md)
has \(2^{2R}<N<2^{2R+1}\) and \(N=17\bmod72\).
At a prime both 3 and 6 are quadratic nonresidues.
For either base a power \(-1\) at exponent \((N-1)/2\)
forces order divisible by \(D\) modulo every prime
divisor. A composite then splits as \((1+Dx)(1+Dy)\).
Since \(x+y\le xy+1\le2^{2R+1-2A}<D\), it would
have been skipped by testing whether
\(((N-1)/D)\bmod D\le2^{2R+1-2A}\).
The odd residue is uniform before conditioning. Its
skip probability \(2^{-86}\) fits the old \(2^{-67}\)
allowance. The old wider guard also works. Guarded-out
primes are possible.

The exponent is \(2^{2R-1}+D(9v+1)+D/2\).
Start at the base, square seven times and multiply
once if needed to encode the prefix
\(128+\lfloor(9v+1)/2^W\rfloor\) from 128 through 136.
Process the next \(W\) bits, then one isolated bit
with its product and \(A-1\) zeros. This gives exactly
332,192,807 squares and at most two products outside
the random window. The low \(W\) bits of \(9v+1\)
are uniform because nine is odd. No independence
between the prefix and that window is used.

For each base \(b\), precompute positive powers \(b^d<2^{62}\).
The largest digits are 39 and 23. Skip zeros by squaring
alone. At a one take the longest admissible digit. Cutting
any initial segment from any digit leaves a value at most
the original digit. Hence extending the first greedy digit
over part or all of later digits in any competing partition
leaves a valid suffix at no extra cost. Induction proves
optimality in this unsigned contiguous-digit model, even
at a short final fragment. It says nothing about general
addition chains or signed products.

For base three read five bits starting at the first one.
Append a sixth for initial digits 16 through 19. For six
read four, appending a fifth at 8 through 11. Either
appended bit is legal. The algorithm consumes no information
about the following digit. Extend the input with independent
fair bits to analyze a truncated last word. Each complete
cycle then has independent length \(k+Z+B\), with
\(\Pr(Z=j)=2^{-j-1}\) for preceding zeros and independent
\(B\) Bernoulli of mean \(p=1/4,1/2\) respectively.
A limit of 24 instead would reveal a one on refusing
extension after 1100. All 16 short refusals had this bias.

If more than \(m\) products are used, the sum of the
first \(m\) lengths is at most \(W-1\). For
\(\lambda=.0025,\ z=e^{-\lambda},
m=\lceil W/(1+k+p)\rceil+40000\) the probability is at most
\[
 e^{\lambda(W-1)}
 \left(z^k(1-p+pz)/(2-z)\right)^m .
\]

| Base | Mean bits | Products with ends | Log₂ bound |
|---|---:|---:|---:|
| 3 | 6.25 | 35,473,896 | −552.657333 |
| 6 | 5.50 | 40,305,791 | −385.548357 |

The sum is below \(2^{-385}\), inside the old raw
\(2^{-293}\) budget. Even charging both schedules and
the old binary cap together fits that budget by the
[original Hoeffding exponent](prime_norm_window_wheel_binaryline.py)
of \(-2(150000)^2/W\) in natural logs. The marginal
wheel and truncation multiplier is under 11, so the
new tail over all 9,834,280 positions is below \(2^{-358}\)
by a union bound. No label is excluded as composite on
the basis of its work estimate.

### A scalar product with one possible correction

Let \(0\le x<N,\ 1\le a<2^{62}\), and \(X,M\) be
the top 64 bits of \(x,N\) after the same normalization,
retaining leading zeros of \(x\). Thus \(M\ge2^{63}\).
The quotients
\[
 q_0=\lfloor aX/(M+1)\rfloor,\qquad
 q_1=\lfloor a(X+1)/M\rfloor
\]
bracket \(\lfloor ax/N\rfloor\). The unfloored
interval has width at most \(2a/M<1\), since \(X\le M\).
Widen before adding one. For the lower estimate subtract
\(N\) once if necessary. With \(\beta=2^{64}\) and
little-endian limbs, use initial \(d=q_0\) and compute
\[
 z_i=a x_i+q_0(\beta-1-N_i)+d,\quad
 y_i=z_i\bmod\beta,\quad d=\lfloor z_i/\beta\rfloor.
\]
This is the ordinary signed carry plus \(q_0\) by
substitution. Induction gives \(0\le d\le a+q_0-1\)
and \(0\le z_i<2^{127}\). At the end \(d-q_0\)
is zero or one. Include it in the comparison and
borrow. For the replay multiply by \(a\) and subtract
\(q_1 N\) using separate GMP limb calls. A negative
result requires adding \(N\). The prime-researcher
agent independently derived the caps, tail prices,
guard and biased carry. A parallel version could scan
one carry bit per limb by separating the two products
from the input carry. Its hardware cost is unmeasured.

### Checks and timings

The [Python replay](prime_norm_window_wheel_proofwords.py)
matched the optimum and reconstructed all 16,380 short
words, including empty-product suffixes. All 180 tail
counts matched an independent enumeration by complete
cycle boundaries. With \(A=W=11\) direct trial division
gave 295 primes in 2,048 cases. The guard skipped 512,
including 72 primes. All nine prefixes occurred and
4,096 powers agreed with independent modular powers.

The [C replay](prime_norm_window_wheel_proofwords.c)
tested 10,752 pairs of scalar paths against full GMP
arithmetic with every top width from 1 to 64. Omitting
the correction would fail 4,028 lower and 3,584 upper
cases, including 19 with a nonzero high limb on the
lower path. Another 360 complete powers matched GMP.
For timing use the same fixed 512-bit stream, 16 supplied
canonical residues per geometry, 41 used top bits, 64,
512, 4,096 and 16,384 limbs with 64, 8, 1 and 1 passes.
Check every supplied product against GMP before timing.
Include parsing, table, quotient, carry, correction and
checksum in each timing. The forced cases use
\(\lceil N/3\rceil\) and \(\lfloor N/6\rfloor\).
Every window product then needed its correction.

Pooled CPU milliseconds per order follow. The first
run used XOR across widths, which canceled the forced
base-three checksums. The second used a rolling checksum.
Individual products and per-width digests were checked
in both runs. Each pair gives forward and reverse
method order. Parentheses give products per stream.

| Run | Base and input | Adds (249) | Single (249) | Fixed (124) | Sliding (106) | Greedy (83 or 96) |
|---|---|---:|---:|---:|---:|---:|
| 1 | 3 ordinary | 5.804 / 5.774 | 5.700 / 5.888 | 2.759 / 2.888 | 2.481 / 2.488 | 1.957 / 1.938 |
| 1 | 3 forced | 7.449 / 7.469 | 9.230 / 9.275 | 4.531 / 4.648 | 4.140 / 3.986 | 3.207 / 3.128 |
| 1 | 6 ordinary | 8.341 / 8.360 | 4.833 / 4.871 | 2.330 / 2.329 | 2.077 / 2.084 | 1.885 / 1.892 |
| 1 | 6 forced | 8.027 / 7.725 | 7.039 / 6.916 | 3.267 / 3.234 | 2.899 / 2.841 | 2.686 / 2.574 |
| 2 | 3 ordinary | 6.010 / 5.928 | 6.020 / 6.373 | 3.179 / 2.904 | 2.900 / 2.873 | 2.623 / 2.357 |
| 2 | 3 forced | 8.242 / 7.817 | 9.815 / 9.362 | 4.727 / 4.737 | 4.156 / 4.082 | 3.337 / 3.518 |
| 2 | 6 ordinary | 8.620 / 8.511 | 5.130 / 4.972 | 2.391 / 2.372 | 2.118 / 2.086 | 1.937 / 1.914 |
| 2 | 6 forced | 7.550 / 7.666 | 6.689 / 6.659 | 3.228 / 3.219 | 2.849 / 2.973 | 2.579 / 2.602 |

The one-bit lower kernel regressed against additions
in seven of eight comparisons. On the first run at
64 limbs the forced base-six fixed blocks beat greedy
in both orders. Across both bases greedy saved
68.83–72.90% (3.21–3.69×) on ordinary products and
60.47–62.54% (2.53–2.67×) under forced correction.
In ordinary data each greedy path needed two corrections
at 16,384 limbs and zero at the three shorter widths.
The four final greedy digests in table order are
`047bc8798935ad9c`, `06f31eebb060b1d2`, `bae25ffdd36718ef`
and `87206cf431461400`. These are small, cache-sensitive
measurements. They exclude the squares and use supplied
inputs instead of live square outputs.

### Calendar and limits

Keep [the common slope](prime_norm_window_wheel_slopebatch.md),
[work debit](prime_norm_window_wheel_moments8.md) \(1/16\),
.002002 execution loss, seed, collision, prefix, false-mark,
guard and work-tail charges. At 20 panels, 491,713 to
491,714 ranks the same lower model crosses .499999847310
to .500000198216. The wheel through \(2^{25}\) has no
later strikes. The common supply per rank exceeds
\(2^{221461835-27}\) prime lifts under Dirichlet GRH.
All labels have 100 million digits.

On one T4 with one concurrent M4 thread include the
75-day reserve, 9,400 s for the wheel and per unit,
9,411 s per panel, .0010043 s per position and a
microsecond per scan, the 298,477,964-byte tape,
1,229,300-byte bitsets, generation at 1 GB/s and
transport at 320 GB/s including rank records. Keep one
CPU setup second and one handoff second per path.
Require table setup and exponent streaming inside these
charges and the listed scalar prices. Require modular
reduction inside the .0066899224 s square price, a
historical Mersenne extrapolation. With 2 and 3 ms per
scalar the primary and replay cost 2,293,292.892668 and
2,343,262.473668 seconds. The common scalar break-even
is 7.316007 ms or 6.251411 and 8.252979 ms separately.

| Scalar ms | Both paths at padded size, s | Actual size, s | Days | Reader room, s | Saving at padded size |
|---|---:|---:|---:|---:|---:|
| Binary | 4,999,095.757 | 4,999,094.931 | 57.86 | 19,682,997.367 | — |
| 1 / 1 | 4,520,470.660 | 4,520,469.888 | 52.32 | 20,161,622.410 | 9.57% |
| 2 / 3 | 4,636,556.151 | 4,636,555.366 | 53.66 | 20,045,536.932 | 7.25% |
| 4 / 6 | 4,828,421.338 | 4,828,420.531 | 55.88 | 19,853,671.767 | 3.41% |
| 7 / 7 | 4,975,148.834 | 4,975,148.010 | 57.58 | 19,706,944.288 | .48% |
| 8 / 8 | 5,050,928.529 | 5,050,927.697 | 58.46 | 19,631,164.601 | −1.04% |

At padded height \(h=2R+20\) price \(h-2\) squares per
power and scale arithmetic by \((h/(2R+1))^2\). Removing
that padding saves another .785 seconds on the 2 / 3 ms
plan. The matched improvement is 4.19606 days. This fits
another 1.15% of a year into the reader budget. Even one
nanosecond per [current reader word](prime_norm_window_wheel_harmonic.md)
would exceed \(2^{99657788}\) years. The
[direct search](prime_norm_window_queueprice.md) uses
at most 2,078 small products per power already and still
projects about 138,000 years at .50. Its repeated squares
are the next cost to investigate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_proofwords.py
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 -I/opt/homebrew/opt/gmp/include prime_norm_window_wheel_proofwords.c -L/opt/homebrew/opt/gmp/lib -lgmp -o /tmp/prime_norm_window_wheel_proofwords
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_norm_window_wheel_proofwords
~~~

Python, two builds and two C passes on one low-priority
M4 thread took 1.38 CPU and 1.48 summed wall seconds.
Peak RSS was 61,833,216 bytes including compilation,
22,888,448 bytes for Python and 6,012,928 bytes for C
execution. No full candidates, GPU, cloud or training.
