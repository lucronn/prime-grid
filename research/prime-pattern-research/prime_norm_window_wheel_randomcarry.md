# A fixed random carry table for every square

## Protocol · December 20, 2026

The [auxiliary packing](prime_norm_window_wheel_lowfold.md)
cost too much. Instead keep the digit value and randomize
its representation. Let \(B_i=2^{e_{i+1}-e_i}\) at balanced
digit \(d_i\) and \(e_i=\lceil ir/n\rceil\).
Emit \(c_i=\operatorname{sgn}(d_i)\) when a uniform
\(k\)-bit threshold is below the nearest integer to
\(2^k|d_i|/B_i\), otherwise zero. Use
\(d_i-B_i c_i+c_{i-1}\), with zero incoming carry at
the bottom, adding the final carry to the top trit.
Sample one table independently across positions,
then reuse it across steps and candidates. Require
the queue and exact input trajectories independent of
the initial table draw. Any probable discovery still
requires an independent full deterministic proof.

1. Prove a weighted disjoint-pair Bernstein bound for
   every fixed signed input. Check the matrix variance,
   bias from rounding, fixed inner pairs, incoming
   carries, top trit and signed normalization. Give
   a first-error argument under reuse, including the
   number of possible true balanced states, selection,
   the large number of tests and already budgeted losses.
   Explicitly prohibit using a failed randomized
   computation as a guaranteed exclusion. Recheck
   the prime-researcher agent's constants at \(h=125\).
2. Try 6M in place of the [6.3125M signed proof](prime_norm_window_wheel_signedfold.md)
   for the very same positive and negative TF17 labels,
   \(r=166096404,\ldots,170290707\), and existing
   split fields. Require a uniform bound for every
   previously eligible label and field pair. Use
   \(k=4\), observing parity. Compare \(k=1,2,3\)
   and the 8M compact panel at \(k=1,2\). Prove the
   ratio of height bounds by complete piecewise-linear
   optimization, test the carry sizes and keep the
   independent base-six replay at the older width.
3. Exhaust all threshold tables at \(n=2,3,\ k=2\)
   for both signed endpoint patterns at \(r=7n+1\).
   Compare one-digit rounding to exact moments and
   check nonzero overflow on a deliberately tiny
   lift interval. Use random seed 20261220346 on
   \(n=4,6,8,12,16\) with \(r=8n,8n+1,9n-1\),
   signs of \(u=3,9,15\), and top trits \(-1,0,1\).
   Compare schoolbook convolution, centered modular
   values, parity recovery and both carry passes.
   Execute complete signed toy powers using a single
   shared table per width on \(n=2,3,\ r=9,\ldots,13\)
   over both signs through 27 with bases 3 and 6.
   Use trial labels, direct powers and a deterministic
   replay. Deliberately omit the incoming carries
   and the final top correction in separate controls.
4. Rebuild the exact signed sieve counts through 17
   bits. Use the existing upper-endpoint bin policy,
   execution debit, costs, replay and launch count.
   Price a single packed threshold read per square
   at 320 GB/s, plus 0, 50, 100, 200 and 350 µs
   per step for recoding and all other extra overhead.
   Compute the exact break-even. Use one low-priority
   M4 thread, target under four CPU seconds, no GPU,
   cloud, production powers or training. Do not infer
   a measured time improvement from a storage ratio.

## Result

One fixed 3 MiB table gives a 6M primary square on
every previously eligible 6.3125M label under the
randomness assumptions below. The probability of
even one insufficient coefficient range in the
whole priced queue is below \(2\cdot10^{-31}\).
This statement is uniform in the true input values.
Keeping the old deterministic replay, the matched
calendar falls from 531,179 to 505,683 years if
threshold reads cost 9.8304 µs and the remaining
recoding overhead is zero. The maximum affordable
extra time beyond that read is 313.35 µs per square.
Actual GPU time remains unmeasured.

### Exact value, separate random bound

For \(L=2^r,\ N=L^2+uL+1\) and the place weights
\(W_i=2^{e_i}\) in the protocol, \(W_{i+1}=B_i W_i\).
Writing \(c_{-1}=0\) and the stored top trit as \(t\),
the new representation satisfies the integer identity
\[
 \sum_{i<2n}(d_i-B_i c_i+c_{i-1})W_i
       +(t+c_{2n-1})L^2 = \sum_{i<2n}d_i W_i+tL^2 .
\]
Only the size of the intermediate coefficients is
probabilistic. The recoding is a local comparison and
a neighbor carry. Even without any assumption on the
input distribution, the main normalized digits
\(z_i=d_i/B_i-c_i\) are independent for a **fixed**
balanced input under a product-uniform threshold table.
They satisfy
\[
 |z_i|\le1,\qquad |E z_i|\le\epsilon=2^{-k-1},
 \qquad \operatorname{Var}(z_i)\le1/4 .
\]
The last inequality follows from Bernoulli variance.
No statement of independence between different input
vectors or between steps is needed.

### From one pair to one whole output

Here are the details of the prime-researcher agent's
tail estimate. For output site \(\ell\), let the inner
partner of \(j<n\) be \(j'=\ell-j\bmod n\) and set
\[
 q_j=2^{e_j+e_{j'}-e_{j+j'}} B_j B_{j'}/4 .
\]
At each site these are two adjacent powers of two or
a single value by the [cycle calculation](prime_norm_window_wheel_narrowfold.md).
Let \(H_0=(n+v)2^{a-1}\) with \(2r=an+v\).
Then \(\sum q_j\le H_0,\ \max q_j\le\rho H_0\)
with \(\rho=2/n\), including \(v=0\). Put
\(U=|u|,\ T=(U+2)H_0\).
Combine the two halves into vectors
\(Z_j=(z_j,z_{j+n})\). A nonfixed unordered pair
contributes
\[
       Y=8q_j Z_j^\mathsf{T} M Z_{j'}
\]
to a given row. The four [fold matrices](prime_norm_window_wheel_lowfold.md)
have sum of absolute entries at most \(U+2\)
and squared Frobenius norm at most \(U^2+2\).
The pair variables in a single output are independent
because the partner map is an involution.

The sum of absolute pair means is at most
\(4\epsilon^2 T\). Each centered pair is bounded
by \(8\rho(1+\epsilon^2)T\) in magnitude.
Subtract each vector's mean in the bilinear form.
The centered bilinear term and the two linear terms
have zero pairwise covariance. Their variance sum
before multiplying by \(64q_j^2\) is at most
\[
 \left(1/16+\epsilon^2\right)\|M\|_F^2
\]
by the component variances and the mean vectors'
squared norms at most \(2\epsilon^2\). Consequently
the variance of the sum is at most
\(2\rho H_0^2(1+16\epsilon^2)(U^2+2)\).
At most two fixed inner indices each cost
\(4\rho T\) without centering. Restoring all incoming
unit carries changes a normalized product by at most
\(2\eta+\eta^2,\ \eta=1/\min_i B_i\), costing
\(4(2\eta+\eta^2)T\) for the whole row. This
deterministic correction also handles dependence
between neighboring recoded digits.

Two-sided Bernstein with \(b=8h\rho(1+\epsilon^2)/3\)
now bounds the magnitude divided by \(T\) by
\[
 4\epsilon^2+8\rho+4(2\eta+\eta^2)+b+
 \sqrt{b^2+4h\rho(1+16\epsilon^2)}
\]
except with probability at most \(2e^{-h}\).
Here the ratio \((U^2+2)/(U+2)^2\) in the variance
has been relaxed to one.

### Table reuse and proof status

Fix the queue, its order, all candidate choices and
arithmetic schedules before drawing the table, or
condition on those choices when they are independent
of the table. Consider the hypothetical all-miss path.
For each prescribed base and exponent prefix the true
residue is uniquely determined. The [two carry passes](prime_norm_window_wheel_nativefold.md)
and [signed corrections](prime_norm_window_wheel_signedfold.md)
keep the signed representative below \(.51L^2\) in
absolute value at physical width. This interval has
length below \(2N\), so at most two representatives
are possible per true residue. Balanced expansion
including the outgoing trit is unique for a fixed
integer by successive reduction in each radix.

Before the first range error every reached input
belongs to this predetermined list. Take a union
bound over that list, regardless of which true
representative earlier thresholds produced. At most
\(2^{24}\) primary powers, \(2^{29}\) squares each,
two possible codes and fewer than \(2^{23}\)
coefficients per 6M step, including the two-sided
factor, give
\[
 2^{78} e^{-125} = 1.56146\cdot10^{-31}.
\]
The same count covers exactly \(2^{23}\) coefficients
at 8M. Stopping on an early hit only shortens the path.
A search across several different candidate lists or
extra independent draws must allocate their risks too.

The probability is over the initial table draw, with
independent uniform entries across physical positions.
The small replay's seeded generator supplies reproducible
examples only. A short correlated seed would require its
own probability argument. The arithmetic risk is charged
as a possible lost discovery even when it would be
detected. A randomized miss carries no guaranteed
exclusion. A hit is checked independently by the full
base-six deterministic test on the original width before
any discovery claim. The separate .002002 debit remains
in force.

### Width, top correction and carry

Use \(n_0=101\cdot2^{15}\) before and
\(n_1=3\cdot2^{20}\) after. The old eligible slots
satisfy \((U+2)H_0(n_0,r)<Q\) even after dropping
the old extra trit allowance. The ratio
\(H_0(n_1,r)/H_0(n_0,r)\) is fractional linear between
successive multiples of either \(n\) in the argument
\(2r\). Both envelopes are continuous there. The
exact maximum on the whole range is 40.421740713
at \(2r=340581414\). The same split fields work
since their certified order \(143151259975680\)
is divisible by \(2n_1\) and \(n_1\) is coprime to
\((p-1)/2\) for each field. The [weighted twist](prime_norm_window_wheel_nativefold.md)
then applies directly. Use the parity of the **recoded**
input and lift the two field residues into \((-Q,Q)\).

| Threshold bits | Bound divided by new \(T\) | Bound divided by old cap before trit |
|---:|---:|---:|
| 1 | .2754461 | 11.13401 |
| 2 | .0826555 | 3.34108 |
| 3 | .0342224 | 1.38333 |
| 4 | .0220930 | .89304 |

On the separate compact 8M panel, one bit gives
.98822 of the conservative field product and two
bits give .29039. The latter permits a centered lift
without parity. These bounds include the largest
multiplier and do not transfer the compact panel's
survival model to the variable-exponent queue.

Let \(x_i\) be the actual recoded digits and
\(t'=t+c_{2n-1}\). After CRT add
\(2t'(-x_{j+n},x_j-u x_{j+n})\) to the two rows at
each \(j\), and \(t'^2(u,u^2-1)\) at zero.
These are the cross and top terms of the square
divided by \(L\). At the physical 6M width the
correction fits below \(2^{66}\), even using
\(|t'|\le2,\ |x_i|\le2^{55}+1,\ U\le111\).
For the first carry use \(2^{80}\), for the second
\(2^{38}\). The exact inequalities checked in code
are
\[
 6(2^{128}+2^{66})+2^{80}+2^{54}<2^{132},\qquad
 111\cdot2^{80}+2^{38}+2^{55}<2^{90}.
\]
Two digits supply at least 104 bits for propagation.
Split off the radix quotient before scaling as in
the old schedule, applying the top corrections with
separate high and low words. The second outgoing
carry is a trit by the old magnitude bound since
\(2^{80}(1+111L)\ll .009L^2\).

### Controls and matched price

The [replay](prime_norm_window_wheel_randomcarry.py)
verified 5,080 one-digit laws including 298 ties.
All 8,704 exhaustive small cases matched, with 8,384
incoming-carry and 4,352 top-omission errors on the
negative controls. All 270 signed-grid squares matched.
The complete powers used 4,200 further squares in
200 powers, agreeing with direct powers, the ordinary
signed ladder and trial labels. There were 22 prime
rows counting the two widths separately. The deliberately
short lift of radius 257 was exceeded in 8,704, 270
and 3,448 squares respectively. The toy powers re-center
between steps to test arithmetic even with small radices.
They do not measure a production tail probability.

The exact sieve replay recovered 11,152,124 TF17
survivors with every prior algebraic and order strike
retained. Charging through bin 483 gives 7,690,190
primaries, including 3,905,883 negative positions,
2,567,686,879,025,350 primary squares and maximum
priced \(r=168078867\). The independent final-list
model at \(17e^\gamma/(2r+1)\) moves from .499672057
to .500108327 after both debits. The earlier half-rate
sensitivity still fails to reach .50.

Keep all [previous charges](prime_norm_window_wheel_signedfold.md)
for setup, generation, screening, transfers, handoffs,
signed modifications, 75 days and one deterministic
replay. Only primary square prices change. Add one
second for table generation, two initial table copies
and a 3 MiB read at 320 GB/s for each primary square.
The modeled per-step gap before the read is 323.185 µs.
After the read and setup the remaining allowance is
313.354 µs. The next column of overhead includes
neighbor exchange, arithmetic, layout, carry changes
and any deviation from the per-spectral-bit price.

| Extra µs beyond table | Years at .50 | Saved | Speed ratio |
|---:|---:|---:|---:|
| Original | 531,178.68 | 0% | 1.00000 |
| 0 | 505,682.58 | 4.800% | 1.05042 |
| 50 | 509,750.84 | 4.034% | 1.04204 |
| 100 | 513,819.09 | 3.268% | 1.03379 |
| 200 | 521,955.60 | 1.736% | 1.01767 |
| 350 | 534,160.36 | −.561% | .99442 |

Even the most favorable entry is slower than the
[direct .50 model](prime_norm_window_queueprice.md)
near 138,000 years. These are conditional savings on
a common tested supply. No production transform has
been benchmarked.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_randomcarry.py
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_signedfold.c -o /tmp/prime_norm_window_wheel_signedfold
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_randomcarry.py --calendar
~~~

The local calendar run compiled the same source into
a temporary directory and used that binary. Two timed
M4 parent runs including compilation took 1.64 CPU
and 1.73 wall seconds, peak 54,067,200 bytes.
Independent high-precision endpoint, risk and field
checks reproduced the 6M and 8M results, using .05
CPU and .07 wall seconds, peak 17,121,280 bytes.
No GPU, cloud or production candidate powers.
