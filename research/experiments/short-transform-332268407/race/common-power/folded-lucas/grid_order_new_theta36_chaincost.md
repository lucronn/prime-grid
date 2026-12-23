# Can reordering the powers make the affine search fit one T4-year?

For two specified fresh affine samplers, a search using the explicit
rational power operations below can reach **at most 3,587,387 labels**
in a year except on draws of probability below 0.000228. In a test
order fixed independently of the labels, the discovery probability
including these exceptional draws is **below 40.84%**. This ceiling
already gives away all arithmetic, seed generation, screening and the
final proof. It concerns programs that transfer operands at each
operation. Physical traffic for a different representation, kernel
fusion or persistent on-chip storage needs separate analysis.
[Interval and small-input replay](grid_order_new_theta36_chaincost.py)

For full Euler exponents on the independent draws, the [average
order calculation](grid_order_new_theta36_symbolic.md) lowers the
fixed-order ceiling to 4.894% in this model. It also gives a separate
bound for compressed representations.

The bound allows arbitrary addition and subtraction chains, reuse of
any earlier results, changing group membership at every operation and
signed binary shifts of up to 1,048,576 places. It applies as soon
as a label reaches a formal exponent of magnitude at least
\(2^{7000000}\). This is about 2.11% of the bits of the usual Euler
exponent. It does not price a shortcut that decides the answer by
a different observation before reaching such powers.

## Reduced experiment

Use \(q=11,13,17,19,23,29,31\), \(W=30\) and all admissible
\(0\le c<W\). Each of 56 rows has three labels
\(n_d=1+q(c+Wd),\ d=1,2,3\). Compute \(2^{qW/2}\) once per row
modulo the product. Share a second power with exponent \(qc/2\)
or \(q(W-c)/2\), taking the shorter. In the latter case use
division from the next step instead of multiplication from the
current step. Project to each label when combining. Both this
and the standalone binary chain reduce each result to a
[minimum-width fraction](grid_parallel_regroup.md#optimization-experiment).

| Method | Operations | Operand bits charged |
|---|---:|---:|
| Individual binary chains | 1,487 | 13,242 |
| Shared step and signed correction | 1,005 | 25,958 |

Every result agreed with direct modular powering. FLINT found 96 primes
and one composite among the 97 Euler passes. There were 72 subtractions.
The two determinant cases below occurred 101 and 67 times. The replay
checks the exact minor identities on the reduced data. The bit counts
are charges under the model, separate from wall time and hardware counters.

## What an operation can share

Start with 1 and 2. A label carries a rational representative X of
\(2^a\bmod n\), with numerator and denominator units at n. Track the
formal exponent a through each operation. A group can perform
\[
       Z=2^d X Y^{\pm1}\pmod n,\qquad |d|\le 2^{20}
\]
with common operands, shift and output at every label served. Unary
operations including changing representatives are allowed. The formal
exponent is the corresponding signed sum plus d. Dropping labels
from a group is free. The chain for each label follows actual
dependencies from the supplied bases.

Charge s bits for one read per distinct input and one write for
the output, using only the larger bit length of the reduced numerator
and denominator for each fraction. A square reads its input once.
The gate discrepancy \(g=Z/(2^dXY^{\pm1})\) is one modulo every
served label. Write \(A=2^{20}+1,\ C=2s+A\). The numerator and
denominator of g each have magnitude at most \(2^{C-1}\).
For \(g\ne1\) their nonzero difference is divisible by the lcm
of all served labels, so its base-two log is at most C.

### A large power forces expensive discrepancies

For a nonzero rational x let \(V(x)\) list its signed prime valuations.
Only finitely many coordinates occur in a finite program. Its 1-norm
is at most twice the charged width of x. In particular
\(\|V(g)\|_1\le2C\). This argument uses unique factorization
as an identity, with no valuation calculation required by the search.

At any terminal fraction z on one label with formal exponent E,
\[
 V(z)=E V(2)+\sum_i a_i V(g_i),\qquad a_i\in\mathbb Z
\]
by induction on the operations. The coefficients can be arbitrarily
large. Choose independent columns from the discrepancies spanning all
of them over the rationals.

* If \(V(2)\) belongs to this span, select a nonsingular square minor
  of the basis columns, with determinant D. Cramer's rule expresses
  \(D V(2)\) as an integer combination of those columns. Equality of
  valuations gives equality of the corresponding rationals up to
  sign, so \(2^D=\pm1\bmod n\). Consequently the order of 2 at the
  **whole label** divides \(2|D|\).
* Otherwise append \(V(2)\) to the basis and take a nonsingular
  square minor. Replacing this last column by \(V(z)\) multiplies
  its determinant by E. The original determinant has magnitude at
  least one.

Hadamard's inequality bounds either resulting determinant by the
product of column 1-norms. For any run shorter than two T4-years at
320 GB/s, even the entire transfer budget is below \(2^{68}\) bits.
Hence the terminal column costs less than 69 bits in the logarithm.
If \(|E|\ge2^J,\ \operatorname{ord}_n(2)>2^J,\ J=7000000\), then
for each label, counting each nonexact ancestor just once,
\[
                 \sum_i \log_2(2C_i)>J-70.
\]

### Adding charges across labels

With the probability bound below, every label has a private divisor
above \(2^B,\ B=332192810-20000\), coprime to the other labels.
Each nonexact operation serving m of the selected labels has \(C\ge mB\).
Since \(\log_2(2x)/x\) decreases in this range,
\[
 m\log_2(2C)\le {C\over B}\log_2(2K H)
 \le {2s\over B-A}\log_2(2K H),
 \quad K=4785000,\quad H=332192854 .
\]
Here H is an upper bound on label bit length. This permits arbitrary
regrouping and even work also used by other labels. Sum the per-label
inequalities, then charge each operation once. Per terminal this forces
at least
\[
 \frac{(B-A)(J-70)}{2\log_2(2KH)}>2.25044\cdot10^{13}
\]
bits. A year allows \(8\cdot320\cdot10^9\cdot365\cdot86400\)
bits. The entire independent sample would require over 1.3268 years,
and the shared sample over 1.3338. These are loose lower bounds on the
specified transfers, with no extrapolation from the toy timings.

## Why most draws satisfy both conditions

Use either the [independent screened positions](grid_order_new_theta36_screenyield.md)
or the [shared-offset rows](grid_reciprocal_flat.md) with their stated
randomness. Both have labels \(2^{332192810}<n=1+qh<2^H\)
with no prime divisor through \(Y=150000000\) after screening.
Before screening each h is uniform in an interval of length at least
\(2^L,\ L=221243946\). For each d, the probability of \(d\mid n\)
is at most \(1/d+2^{-L}\) by counting one residue when d is coprime
to q and none otherwise. Independent conditioning on the screen
costs a factor below 35. For either sampler we can thus charge
\(250000000\) raw positions in union bounds.

For any \(b,f>0\) with \(b+f\le L\), the probability of a divisor
in \([2^f,2^{f+b}]\) supported on primes in \((Y,2^b]\) is bounded by
\[
 2\cdot 2^{-\delta f}\prod_{Y<p\le2^b}(1-p^{-1+\delta})^{-1}.
\]
Indeed the rounding term costs at most another \(1/d\), and the
positive weighted sum extends to all products on that support.
Take \(R=b\log 2,\ a=\log Y,\ \delta=t/R\). For
\(c=1+0.05/a^2\), the [explicit theta bound](https://arxiv.org/pdf/1002.0442#page=11)
gives \(\theta(x)\le cx\) for \(x\ge Y\).
Partial summation against \(x^{-1+\delta}/\log x\) bounds the log
of the product by
\[
 c\left(\frac{e^{\delta a}}a+\log(R/a)
            +\sum_{j\ge1}\frac{t^j}{j\cdot j!}\right)
       +\frac{Y^{2\delta-1}}{1-2\delta}.
\]
The series bounds the integral by extending every positive-degree
term to zero. The final term bounds the log expansion from second
powers on, using \(-\log(1-u)-u\le u^2\) for \(0\le u\le1/2\).
The replay takes 60 terms plus twice the next term.

**Order.** Take \(b=2J+1024,\ f=L-b,\ t=4.1\).
If every prime divisor is at most \(2^b\), multiply them with
multiplicity until crossing \(2^f\). This gives a divisor in the
interval. Otherwise, for order at most \(2^J\), some larger prime
divides \(\prod_{j=1}^{2^J}(2^j-1)\). There are fewer than \(2^{2J}\)
such primes by bit length. The two cases together cost less than
0.000227765 across all positions.

**Private divisors.** With \(b=160,\ f=20000,\ t=3\), the same
argument costs less than \(2^{-490}\) for any label's entire part
supported through \(2^{160}\) to reach \(2^{20000}\). Remove this
part for the lcm bound alone. The order calculation still uses n.

For independent draws, condition on the first label in a pair. Each
of fewer than H possible shared primes above \(2^{160}\) costs at
most \(35(2^{-160}+2^{-L})\). For shared rows first pay
\(\binom{50000}2/2^{63}\) for any duplicate offset. Given distinct
offsets and the denominator v, the difference of two shifts
\(c_i=(z+t_i)v^{-1}\bmod W\) has at most two possible lifts from
its known class modulo W. Hence each pair of distinct positions
has at most two possible nonzero differences of labels, each with
fewer than H prime divisors. The common z is still uniform. Each
possible large prime costs at most \(2^{-160}+2^{-L}\) for the
first label. The same row has a fixed nonzero difference.
Both large-prime collision bounds are below \(2^{-73}\) separately.
Adding the exceptions gives the stated 0.000228 allowance per sampler.

## One year with early stopping

Take any order of the offered positions fixed independently of
candidate values. Stop on a pass or exhaustion, with a qualifying
formal power required for each completed screen. If the search uses
only pass or fail to choose its next position, take its all-failures
order. An additional predictor or a selection rule using partial
residues would require a separate probability calculation.

For the independent sampler, apply its per-position upper probability
to the first 3,587,387 positions with its seed error and the exception
allowance. The resulting upper bound is **40.714%**.

For the shared sampler, if \(m_i\) of the 5,000 positions in accepted
row i are selected, its independent-row hit probability is at most
\(0.00073\,m_i/5000\) by the single-position bound. Under independent
translations, concentrating the counts into full rows minimizes the
product of miss probabilities. Rounding the partial row up gives at
most \(1-(1-0.00073)^{718}\). The [shared sampling correction](grid_reciprocal_star_bounds.md#conditioning-on-acceptance)
applies also to distinct predetermined subsets in each row. Use the
indicator of any hit in that row's subset in each centered function.
The first derivatives of the success probability are bounded by one,
and so are the mixed second derivatives. Cauchy–Schwarz bounds each
pair of perturbations by the same uniform second moment. Charging all
957 rows gives a loss below 0.000002418. With the step and exception
allowances this gives **40.828%** as an upper bound.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_chaincost.py
~~~
