# Skipping rows with one signed measurement

On the [300 cubic rows](prime_norm_window_sampler_cubic.md), a
single signed sum over 32,767 positions decides whether to
spend more work on that row. At most **32 rows** receive
follow-up measurements. A final check on one position can
reject the entire row before it costs a proof. The conditional
one-year discovery floor is **.51007849** with at most **844
one-bit answers** if the sums can be obtained within the budget.

Use the [harmonic score](prime_norm_window_sampler_bulk.md).
Its proved second moment supplies the error rates that the
[fixed ranking rule](prime_norm_window_sampler_cascade.md)
left as requirements on new scores. At the main setting all
aggregate errors may be correlated and as large as **1/32**
in units of one prime. The open computational step is generating
the signed sums at this precision.

## The decisions

Write \(w=32767,\ n=w+1=2^{15}\). Put \(a_i\) equal to the
rounded harmonic score in prime units and pad the final slot
with zero. On each row independently draw two uniform 15-bit
words \(h,b\). Set \(s_i=+1\) when \((hi+b)\bmod n<n/2\)
and \(-1\) otherwise. Reuse that mask throughout the row.
Write \(Z(I)=\sum_{i\in I}s_i a_i\) and \(Z=Z([0,n))\).

For each request replace the indicated sum \(x\) by any
\(\tilde x\) within \(\delta\) of it. Return one bit using
the indicated floor modulo two, including for negative sums.

1. On every row ask for \(\lfloor\tilde Z+1/2\rfloor\bmod2\).
   Skip zero replies. If more than the cap answer one, charge
   a failed run.
2. On each admitted row read the orientation
   \(\lfloor\tilde Z/2\rfloor\bmod2\). At each of 15 splits
   put \(x=Z(\text{left})-Z(\text{right})\). Read
   \(\lfloor\tilde x/2\rfloor\bmod2\). If it equals the
   orientation, take the left child. Otherwise take the right.
3. At the resulting slot put \(x=a_i\), without its mask.
   Accept only if
   \(\lfloor(\tilde x+1+\delta)/2\rfloor\bmod2=1\).
   In independent random row order try the first three accepted
   positions, stopping at a successful proof and replay.

This uses the [signed contrast idea](prime_norm_window_sampler_word.md)
with separate decisions to spend measurement time and to spend
a proof. A prime gives \(a_i=1\) and always clears the final
check. Any accepted composite must have \(|a_i|\ge1-2\delta\).
An admitted row requires \(|Z|\ge1/2-\delta\).
These statements hold even if signed sums wrap many times.

At integer score scale \(R=2^r\), the raw sums can use the
low \(r+2\) bits. The first query adds \(R/2\) and reads bit
\(r\), counting from zero. The others read bit \(r+1\), after
adding \(R+\delta R\) on the final check. At \(\delta=1/32\),
rounding a **completed** normalized sum to the nearest multiple
of \(1/16\) suffices, leaving six bits modulo four before
forming the answer. Earlier rounding must respect the same
total error budget.

## Score and mean square

Use the [straight labels and Dirichlet GRH supply assumption](prime_norm_window_sampler_bulk.md)
with \(K=2^{219000000},\ W=2^{20},\ z=2^{109499900}\),
\(L=\log z,\ V=\varphi(m)/m\) and
\(.04049846092781<V<.04049846092782\). Let \(H_t\)
denote the harmonic sum through \(\lfloor t\rfloor\).
Use the existing 96-bit randomized rounding of
\[
 R\,(-1)^{\Omega(d)}H_{z/d}/H_z
\]
to adjacent integers \(u_d\) with \(u_1=R\). Here \(\Omega\)
counts prime occurrences with multiplicity. The score is
\(a_i=R^{-1}\sum_{d\mid n_i,\,d\le z}u_d\).
One coefficient table is shared by all slots of a row.

Write \(\rho\) for the prime lower bound at the upper endpoint
of \(V\). The following \(u\) bounds both
\(\mathbb E a_j^2\) and \(\mathbb E[a_j^2\mid n_i\text{ prime}]\)
for any \(j\ne i\). With
\(F=(1+1/(W-1))^2(1+1/W)(1+2^{-122})\) use
\[
 u=\frac{(\sqrt{F/L}+\sqrt{.041}\,2^{-50-r})^2
                +.041^2(L+251)/(4R^2)}{.04049846092781}.
\]
The [conditional norm and rounding argument](prime_norm_window_sampler_bulk.md)
applies with RMS rounding bias bounded by
\(2^{-90-r}\sqrt{2(1+L)^3}<2^{-50-r}\). For the
unconditional estimate fix the slope and range over all
\(K\) starts, using step \(m\) directly. Every label is
coprime to \(m\), the totient ratio loss is then one, and
the endpoint allowance decreases. With \(r=24\) this gives
\(u<3.281278\cdot10^{-7}\).

Supply the two 96-bit rounding seeds extended by
109,499,900 bits each from one extra independent cubic modulo
\(K-3\). Evaluate this cubic exactly and take the low
218,999,992 bits of its value on each row. As in the
[cubic coupling](prime_norm_window_sampler_cubic.md),
the four-row marginals are independent and uniform in the
ideal full box. The extra correction is at most
\(3(300+4)/K\) including out-of-range draws of the four
coefficients. The total cubic, box and permutation debit is
below \(10^{-9}\). The three cubics, 2,304 permutation bits
and 300 mask pairs take 328,501,413 bytes, requiring about
2.738 decimal MB/s to fit the 120-second input allowance.

## Protecting prime paths

The mask columns are orthogonal in expectation. Conditional
on \(hi+b\bmod n\), the word \(h\) is still uniform. For
\(j\ne i\) the difference \(h(j-i)\) is uniform on a subgroup
of stride dividing \(n/2\), which splits evenly between halves.
Consequently a masked sum, including a fixed contrast, has
second moment over the mask equal to the sum of squared scores
on its support.

For a prime at slot \(i\), remove its contribution in the
root and each contrast along its true path. Call the row a
guaranteed win there if the absolute residuals are strictly
below \(1/2-\delta\) at the root and \(1-\delta\) at each
contrast. The root then admits with the correct orientation,
the comparisons follow the true path, and the final check
accepts. The condition depends only on ideal row data. Two
different positions cannot both satisfy it since even the
zero-error decoder returns just one slot.

The root has at most \(w-1\) rivals. Summing over contrast
supports gives at most
\(\sum_{j=1}^{15}(2^j-1)=2n-2-15\).
By the second-moment bound, the disjoint prime events give
a row win probability at least
\[
 p=w\rho\left[1-u\left(
       \frac{w-1}{(1/2-\delta)^2}
       +\frac{2n-2-15}{(1-\delta)^2}\right)\right].
\]

Classify every remaining row with any composite of magnitude
at least \(1-2\delta\) as a loss, charging a failed proof
even if the row actually abstains. All other rows can be
treated as empty. This classification is pessimistic for
every fixed order. Since the prime score is exactly one,
the expected **composite** energy per slot is at most \(u-\rho\).
Thus the loss probability is at most
\[
 f=w(u-\rho)/(1-2\delta)^2.
\]
The indicator that a row can be admitted has probability at
most \(q=wu/(1/2-\delta)^2\). With the main parameters the
expected number of possible admissions is below 14.68.
Charging every possible admission as a failed proof would
lose the benefit of the last check.

## Order, workload and prices

The three pessimistic symbols depend only on the ideal row
data, so they retain four-wise independence. Thin wins to
empty and then add losses on empty rows to attain marginals
\(p,f\). Apply the [degree-four random-order minorant](prime_norm_window_sampler_order.md)
with moments \(\binom{300}i\binom{300-i}j p^i f^j\).
Its pointwise proof covers all marginals. The base case gives
\(p>.00326141,\ f<.00823515\) and gross success above .51589758.

For the time cap, independently enlarge the possible-admission
indicators to common probability \(q\). Their count has the
first four moments of \(X\sim\mathrm{Bin}(300,q)\).
Let \(P(t)=(t-a)(t-a-1)(t-b)(t-b-1)\). For integer \(t\)
this is nonnegative and increasing above \(b+1\). At cap
\(C>b\), charge \(\mathbb EP(X)/P(C+1)\) for overflow.
This avoids any independence assumption about the actual
perturbations or the sequence of calls. For the main case
the debit is below .00371710.

The [calendar](prime_norm_window_sampler_spacing.py) includes
three primary proofs, one independent replay, input, setup,
slot and transition charges, and 75 reserve days. Charge the
full 294,903 seconds for optional TF32, leaving 7,199,776.88
seconds. Scores can omit positions known composite from that
screen because this only decreases the energy bounds. All
calls, masks, sorting, rounding and handoff must fit the
remaining time. Deduct the cap overflow, \(10^{-9}\) and
\(.002102+2^{-60}\) for tape and execution allowances.

| \(r\) | Error | Cap | \(a,b\) | Maximum bits \(300+17C\) | Seconds per bit | Net floor |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 1/32 | 32 | 10, 17 | 844 | 8,530 | .51007849 |
| 24 | 1/32 | 27 | 10, 17 | 759 | 9,485 | .50038489 |
| 23 | 1/32 | 30 | 10, 18 | 810 | 8,888 | .50070322 |
| 22 | 1/128 | 40 | 11, 18 | 980 | 7,346 | .50002502 |

Prices and floors round down. Even the coarsest scale has
nonzero rounded coefficients for all \(d\le z/2^{28}\)
coprime to \(m\), since \(2^{22}(28\log 2)/(1+L)>1\).
The [wheel product bound](prime_norm_window_sampler_bulk.md)
puts the radical of \(m\) below \(2^{2^{21}+5}\).
Taking \(d\equiv1\) modulo this radical alone gives more
than \(2^{107000000}\) indices. Explicit coefficient tables
remain unaffordable. A useful producer would have to evaluate
the requested portions of the sums implicitly.

## Reproduction

The [offline replay](prime_norm_window_sampler_admission.py)
uses 180-bit intervals, checks the original order polynomial
on 45,451 count pairs and recomputes each quartic mean from
the binomial masses. It tests 20 miniature arithmetic rows
and 11 boundary controls on all 64 affine masks of length
eight. The tests enumerate every attainable decision at
each step, including 336 cases with multiple possible outputs.
All 260 guaranteed wins survived every perturbation. The
tests also checked 860 possible nominations against the
terminal threshold.

Two low-priority offline M4 replays used .96 CPU seconds
and 1.01 summed wall seconds with peak RSS 73,728,000 bytes.
Two scalar probes and an initial test used .50 CPU and
.59 wall seconds. That test included prime 31 at the toy
level 32. The corrected test enforces the required lower
bound on every label.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_admission.py
~~~
