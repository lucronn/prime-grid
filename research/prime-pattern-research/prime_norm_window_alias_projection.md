# Averaging out all other levels with two coordinate projections

## Protocol · 2026-12-20

Test a different objective from a deterministic guard
at every outside level. Use a single live level per
rank with the [paired axis test](prime_norm_window_local_gates.md).
Take \(X=2^{332192808},\ T=2^{166096404},\quad
D=2^{110730965},\ A=D/4\), \(W\) the primes 5 through
\(2^{25}\) multiplied together, \(K=AW\),
\(N_i=X+1+D(3+18(u+iW))\) and
\(t_i=(N_i-17)/72\). Take \(u=y+Wv\), with \(y\)
uniform among the wheel classes with \(N_0\) a unit
and \(v\) uniform on \(L=221461824-\operatorname{bits}(W)\)
bits independently. Retain the [free-period calendar](prime_norm_window_free_period.md)
and no previous exclusions. Clip unaries at \(X/32\)
and reduce their exponents modulo \(R=X/2^b\).

For every wheel prime project the *one* conic
of interest onto each coordinate, retaining both
projections in their respective unary before
multiplication. All real points must survive. Test
the following prediction for a wrong level
\(F=t_i+hR\). Each integer pair fixes at most one
start and its local tests require each square
coordinate shifted by \(-72hR\) to stay in its
square class. At a prime not dividing \(h\), expect
at most \((p+1)/2\) choices **per coordinate**.
At divisors of \(h\) charge all choices. Count
points before conditioning on the wheel, with
the dyadic permutation in the horizontal axis.
Sum the bad divisor factor over all nonzero levels
by expanding \(4^{\omega_W(h)}\). Test one-sided
deletion and both sides, including singular
levels and multiples of small primes. Try saving
at least four million period bits for an absolute
debit below \(2^{-80}\) over all sampled slots.

Replay the exact local counts, two CRT totals,
the divisor average and whole finite products
against direct signed enumeration. Include wrong
sign and zero-square omissions, one-sided
competitors, unfiltered aliases and actual parity
changes. Check new bounds with the largest rank
and schedule and compare the number of surviving
terms with the cost of a full T4 year. Reject a
false identity or insufficient margin. Charge the
wheel, both filters, input/output and certification,
including an independent verification, before any
elapsed-time claim. Use one low-priority M4 thread,
no production draws, training, holdouts, GPU or cloud.

### Stronger transfer before replay

The [earlier trace construction](prime_norm_window_masktrace.md)
already used this two-mask divisor estimate for a different
norm. Its larger auxiliary prime cutoff worked with a
permutation on **both** dyadic axes and position-specific
masks. Seek the larger saving here with common operands
at all ranks of a start, a nonpermutation vertical axis and
the short 23-reply proof schedule. Replace the sampling
wheel and the rank step together by \(W_2\) through
105,250,000 and \(AW_2\). The enlarged step still fits.
Reprice proof tails, conditioning and input at that size.

Use the trace note's Fourier variance bound, but first
separate \(k=\nu_2(9v'-1)\), where \(v'\) is the signed
vertical index. Control preimage multiplicity on each
layer. In the upper bound only, discard \(\lceil k/10\rceil\)
large filter primes to offset the concentration at high
valuation, up to a terminal cutoff of 12,100,000.
Use a direct dyadic count beyond the cutoff. Test this
against the exact multiplicities, the geometric sums and
Fourier bound on small complete periods. At the physical
parameters require uniform estimates for every layer
and for arbitrary divisors of \(h\). Seek \(b\) at least
12,092,300, charging all sites including singular ones.
Check the ordinary product support after folding. Count
the cost of enumerating even a single residue class,
and any sharing across ranks, separately from the
time to obtain the requested bits.

## Result

Two one-coordinate filters suffice for **one common
pair of signed polynomials across all ranks of each start**.
At the large cutoff the period can be \(2^{320100468}\).
The probability that even one extraneous site survives
in any of \(2^{23}\) positions is below \(2^{-92}\).
This alias estimate uses the random start law, without
a hypothesis on prime distributions. It is not an
exclusion test for individual prime labels. The
[probability and cost calculation](prime_norm_window_free_period.md)
uses Dirichlet GRH as well as an assumption of timely
and reliable acquisition.

| Wheel cutoff | Axes filtered | \(b\) | \(\log_2 R\) | Alias probability |
|---|---:|---:|---:|---:|
| \(2^{25}\) | 1 | 2,063,523 | 330,129,285 | \(<2^{-92}\) |
| \(2^{25}\) | 2 | 4,127,210 | 328,065,598 | \(<2^{-92}\) |
| 105,250,000 | 2 | 12,092,340 | 320,100,468 | \(<2^{-92}\) |

The [earlier trace estimate](prime_norm_window_masktrace.md)
already achieves a comparable log size on its different
norm. Here the rank step keeps the entire larger wheel,
the same pair serves all ranks of an independent start,
and one of the two dyadic maps has highly singular fibres.
Neither the log size nor the alias saving is a measured
speedup.

### A different estimate for a different sampler

Use \(r=166096404,\ T=2^r,\ X=T^2,\ A=2^{110730963}\).
Hereafter \(W\) denotes the wheel in the current row,
\(m=\omega(W)\), \(B=W/\varphi(W)<12\). For the
two cutoffs the counts are \(2063687,6046252\),
with \(W<2^{49000000},2^{151846106}\), respectively,
by the [outward integer bins](prime_norm_window_masktrace.py)
and [wheel rate bounds](prime_norm_window_free_period.py).
The starts are uniform on the \(\varphi(W)2^L\)
passing integers in \([0,W2^L)\), conditional on
successful seed decoding. Even before conditioning,
\(2^{221461823}\le W2^L<2^{221461824}\).
There is no previously excluded prime or composite.
Within a start every rank has the same residue
\(N=N_0\bmod W\), and \(N_i=72t_i+17\) is strictly
between \(X\) and \(2X\). Hence \(0<t_i<X/32\).
The upper bound on the rank index is \(2^{18}-1\).

Write \(f(x)=2x^2+x,\ c(z)=9z^2-2z\). Retain integer
indices with exponents in \([0,X/32)\). Both signed
lists fit in \([-T/2,T/2)\). Use
\[
 F=f(x)+c(z),\quad 72F+17=U(x)+V(z),\quad
 U=9(4x+1)^2,\quad V=8(9z-1)^2.
\]
For each \(p\mid W\) let \(S_p\) include all squares
including zero. Before polynomial multiplication,
retain \(x\) when \(N-U(x)\in8S_p\) at every prime
and retain \(z\) when \(N-V(z)\in9S_p\) at every
prime. For one filter drop the other test. **Every**
site on the true level passes. An ordinary coefficient
at \(t_i\) gives the original signed mark. In the cyclic
product modulo \(q^R-1\), any other term at that address
has \(F=t_i+hR\) with \(0<|h|\le2^b\). We bound the
occurrence of any such term before binary cancellations.

Fix a rank and \(h\). At a match put \(\delta=72hR\).
The test on \(x\) now reads \(V(z)-\delta\in8S_p\)
and the test on \(z\) reads \(U(x)-\delta\in9S_p\).
Thus the shifted-square tests separate **after** fixing
the displacement. The reversed axes in this counting
argument are intentional. At a prime not dividing \(h\)
the number of indices with \(w^2-\lambda\) square is
\((p+\chi_p(\lambda))/2\), with \(\lambda=\delta/8\)
or \(\delta/9\). Indeed \((w-j)(w+j)=\lambda\) has
\(p-1\) solutions. Add the \(1+\chi_p(\lambda)\)
zero-root cases and halve. At \(p\mid h\) all pass.
All changes of index are invertible at these primes.

Each integer pair determines **at most one** starting
integer \(u\), since \(t_i\) is affine of slope \(A\).
It must satisfy \(F=t_i(0)+hR\bmod A\), with \(t_i(0)\)
the value at \(u=0\). Drop the interval restrictions
on that integer and its wheel-unit condition in the
numerator. Divide the resulting number of pairs by
\(\varphi(W)2^L\). In particular
\[
       \frac{T^2}{A\varphi(W)2^L}\le 2^{22}B .
\]
Using this inequality at a fixed low wheel word would
be incorrect.

### Direct count for the smaller wheel

For \(s=1,2\) tests put \(d_h=\omega(\gcd(h,W))\).
At the odd primes the fraction of pairs is at most
\(B^s2^{-s(m-d_h)}\). Modulo \(A\) the fraction
is exactly \(1/A\), since the difference of two
\(f\) values is their index difference times an
odd number. With \(AW<T\), at most \(2T/(AW)\)
integers in either interval have a given joint residue.
The resulting numerator bound is
\[
             4(T^2/A) B^s 2^{-s(m-d_h)} .
\]
For the larger wheel, \(AW\) exceeds \(T\). Using
this tile estimate there would lose the desired saving.

### Variance estimate for the larger wheel

Here \(s=2,\ Y=105250000\). Temporarily omit a set
of large primes, and also every prime dividing \(h\).
Let \(M\) be the product of the remaining \(l\) primes.
For either shifted-square indicator \(g\) modulo \(M\),
let \(\rho\) be its exact mean and
\(\rho_+=\prod_{p\mid M}((1+1/p)/2)\).
Each dyadic class has
\(J=T/A\) indices in the enlarged interval. Let \(C(t)\)
be the number passing in that class. Then
\[
   \sum_{t\bmod A}(C(t)-J\rho)^2
     \le (A+M)J(5/4)^l \exp(5\sqrt Y).                 \tag{1}
\]
Here is the [trace argument](prime_norm_window_masktrace.md)
in these variables. For any nonzero additive frequency
at \(p\), the normalized coefficient is at most
\((1+1/\sqrt p)/\sqrt p\). The unnormalized transform
of twice the square test minus the zero-root indicator
is the Kloosterman sum on \(w=(j+\lambda/j)/2\),
\(j\ne0\), of magnitude at most \(2\sqrt p\) by Weil.
The zero-root term costs at most two. The affine
index change preserves these bounds.

For frequencies of exact denominator \(a\mid M,\ a>1\),
the squared magnitudes of the length-\(J\) progression
sums total at most \(aJ\), by removing full periods
and applying Parseval to the remainder modulo \(a\).
The CRT coefficient bound on their squares is
\(a^{-1}\prod_{p\mid a}(1+1/\sqrt p)^2
\prod_{p\mid M/a}\rho_p^2\), where \(\rho_p\)
is the local mean. Multiply and sum over all such
denominators. Each residue at the beginning of a
progression occurs at most \(\lceil A/M\rceil\)
times in the consecutive starting interval.
Parseval modulo \(M\) bounds the left side by
\[
 (A+M)J\prod_{p\mid M}\big((1+1/\sqrt p)^2+\rho_p^2\big).
\]
Each factor is bounded by \((5/4)\exp(2.5/\sqrt p)\)
using \(\rho_p\le(1+1/p)/2\) and the elementary
exponential series. Summing \(p^{-1/2}\) even over
all integers gives at most \(2\sqrt Y\). This proves (1).

### Paying for the singular fibres

Partition the vertical classes by \(k=\nu_2(9z-1)\).
For \(k<12100000\) omit \(j=\lceil k/10\rceil\)
primes above \(2^{25}\) in the **bound only**, before
dropping prime divisors of \(h\). Enough such primes
exist. Even when the two removed sets overlap,
\[
 M<2^{151846106-25j},\quad
 l\ge m-j-d_h,\quad \rho_+\le B2^{-m+j+d_h}.
\]
The upper exponent on \(M\) stays above \(\log_2 A\).
Dividing (1) by \(AJ^2\rho_+^2\) gives at most
\[
 \frac{(A+M)5^m \exp(5\sqrt Y)}{T}
 <2^{-135899-25j}\le 2^{-10000-2k}.
\]
This uses \(\log_2 5<2.322\) and \(5\sqrt Y<75000\log2\).
Only the upper estimate for \(M\) is compared with \(A\).

There are \(A2^{-k-1}\) vertical classes in this
layer. Each determines one horizontal class by
inversion of \(f\) modulo \(A\). Each horizontal
class has at most **\(2^{k+2}\)** preimages in
the layer. Indeed \(9c(z)+1=(9z-1)^2\).
After dividing by \(2^{2k}\) there are four odd
square roots when soluble and \(2^k\) lifts per
root. Counting just two roots fails already at
\(k=0\).

Pull back the horizontal counts to the vertical
classes. Relative to \(J\rho_+\) times the square
root of the layer size, the horizontal error norm
is at most \(2^{-4998.5}\) by (1) and the multiplicity.
The vertical error is at most \(2^{-4999.5}\).
By the triangle inequality and Cauchy, the layer
contributes at most
\[
 4(T^2/A)\,2^{-k-1} B^2 4^{-m+j+d_h}
\]
pairs. The sum of \(2^{-k-1}4^{\lceil k/10\rceil}\)
over nonnegative \(k\) is \(1/2+2\cdot1023/1020<3\).
Beyond the cutoff forget **both** tests. The dyadic
graph alone gives \((T^2/A)2^{-12100000}\) pairs,
less than \((T^2/A)4^{-m}\). Thus 13 replaces the
constant 4 in the direct bound for this larger wheel.

### All levels and all ranks

For \(s=1,2\), integer \(H\ge1\), expand
\[
 \sum_{h=1}^H 2^{s d_h}
 =\sum_{a\mid W}(2^s-1)^{\omega(a)}\lfloor H/a\rfloor
 \le H\prod_{p\mid W}(1+(2^s-1)/p)\le H B^{2^s-1}.
\]
Using both signs, the full seed denominator and at
most \(2^{23}\) positions, the probability of any
extraneous site is below
\[
      13 B^6 2^{22+23+1+b-sm}<2^{72+b-sm}.
\]
Here \(13\cdot12^6<2^{26}\). In all three rows
\(sm-b=164\). All rank masks, including later
adaptive choices, agree with the unaliased signed
products outside this single exceptional event.
There is no assumption of independence among wrong
levels. The raw shift count can be much larger than
the period reduction in bits.

### Calendar cross-check after the first replay

Verify the two enlarged-wheel paths with 42 and 48 starts
outside the optimizer. Use exact parity recursions adding
one independent start at a time, including the unqueried
last block. Count the contributing centered coefficients
along the **worst** binary path if each contiguous interval
is cut by its binary length. Compare asking the left child
with choosing the child of lower cost. Then allow overshoot
followed by cancellation in a single start, testing the
minimum signed length by a shortest-path comparison on toy
circles. The comparison includes internal work in every
parity answer. No price is assigned to fetching a centered
coefficient. Check primary and replay from the listed
square, digit and handoff charges.

### Pricing lengths after the first path count

The 42-, 48- and 64-start paths took at most 343,
416 and 80 separate centered terms with signed lengths
and a cheaper-child rule. Try dyadic starts of just
\(2^{17}\) or \(2^{18}\) ranks in blocks of capacities
\(32,16,8,4,2,1,1\) in units of \(2^{17}\).
Allow underfilled blocks. Maximize the same gross odd
credit at fixed start count, retaining the unused-slot
savings only after the choice. Test the first passing
count using the full false union, and a less expensive
query plan inside each group. Require the earlier
capacity constraints, one centered coefficient per
whole start, and no hidden rank expansion on the chosen
path. Check the longest path by a direct recursion.

### Counting the actual centered terms

A block reply in the [independent calendar](prime_norm_window_free_period.md)
is the parity of a sum across starts. Each has different
operands. For a dyadic interval of \(n\) ranks beginning
at \(j\) in a start, one centered term means
\[
 [z^{R-1-A(n-1)}]\, q^{-1+Ut_0+Aj}L(q^{-U})V(q^{-U}),
 \qquad q=1+z,\quad U=W^{-1}\bmod R ,
\]
where \(L,V\) are its filtered unaries. Here \(U\)
is the inverse multiplier, distinct from the earlier
function \(U(x)\). Lucas tests the free bits of
\(A(n-1)\). This costs one term independently of the
position of the interval. Give no credit for reusing
part of a previous evaluation.

For arbitrary length \(n\), concatenate positive
dyadic blocks or allow a signed path of dyadic steps
from 0 to \(n\). In the latter case an interval
traversed twice cancels. This is safe even if an
intermediate step overshoots the sampled range,
since the same cyclic input occurs in both copies.
An optimal such representation of a single interval
has length equal to the minimum signed binary weight.
For the lower bound take the cyclic difference of
the indicators on the rank circle of length \(R/A\).
Each interval becomes an edge with its two endpoints.
The graph must contain a path joining the required
endpoints, its only odd vertices. Conversely, a path
gives the required indicator up to a possible full
turn. Use a nonwinding integer path for achievability.

For the distance, cancel opposite steps and merge
equal ones until each bit has at most one sign.
Even distances halve at no cost. Odd distances cost
one plus the smaller of the two neighboring half-distance
costs. The even half-distance is optimal because the
costs at consecutive integers differ by at most one
and an odd neighbor costs one plus the minimum at
the next scale. Thus choose the sign leaving a multiple
of four, stopping at one. These recurrences apply on
successively halved circles too, since the top power
disappears on wrapping. Distances through half a turn
have the ordinary integer cost. The replay compared
518 distances with breadth-first search.

Order longer starts first in each block. To count
the worst path, at a binary split add the cost of
the left child, or the cheaper child if allowed,
to the larger descendant cost. Once wholly inside
one start a length \(2^e\) cell costs \(e\) more
terms. Accumulate outer block queries only up to
the block entered, omitting the last fallback query.
On the larger wheel the exact parity recursion
\(p\gets p(1-q)+(1-p)q\) for each start reproduces
the following floors independently of the optimizer.
The first two paths divide each block evenly across
its starts, up to a difference of one.

| Starts | Net floor | Positive, left | Positive, cheaper | Signed, left | Signed, cheaper |
|---:|---:|---:|---:|---:|---:|
| 42 | .500934997585 | 576 | 437 | 414 | 343 |
| 48 | .519353601356 | 618 | 478 | 491 | 416 |
| 64 | .548158485524 | 80 | 80 | 80 | 80 |

### A 62-term schedule

Use lengths \(2^{18}\) and \(2^{17}\) only. In units
of \(2^{17}\) the capacities are \(32,16,8,4,2,1,1\).
At a given count \(c\le M\) in capacity \(M\),
use \(\min(c,M-c)\) long starts and the rest short.
Indeed the odd-probability bound \(q(n)\) increases
through \(2^{18}\). The even factor for the block is
\[
        (1+(1-2q(2^{18}))^{n_L}
                 (1-2q(2^{17}))^{n_S})/2 ,
\]
with the division outside the sum. Minimize the product
of these factors by extending each total count with
every feasible next count, including zero. Even charging
only .002002 for execution, the best lower-bound credit
through 45 starts is below .499497704964. This is a
limit of this calculation on the specified capacities.

With **46 starts** use the following allocation, filling
every position. It gives **.502792557794** after the
full false, execution, proof, seed, digit and alias debits.

| Block in traversal order | 1 | 2 | 3 | 4 | 5 | 6 | Fallback |
|---|---:|---:|---:|---:|---:|---:|---:|
| Long starts | 16 | 2 | 0 | 0 | 0 | 0 | 0 |
| Short starts | 0 | 12 | 8 | 4 | 2 | 1 | 1 |

Every larger start begins at an even unit boundary.
Halve the occupied block on its unit tree, asking the
child with fewer starts. No split cuts through a long
start until all other starts have been isolated from it.
The final descent within one start then needs only
17 or 18 more terms. The maximum is 62, attained by
45 prefix terms and 17 inside the fallback. At 48
starts use 16 long in the first block and all short
elsewhere for .509218583980 and 64 terms. With 54
starts, use 10 long and 12 short in the first block
and all short elsewhere for .525061176030 and 70 terms.
Each schedule still returns at most 23 bits.

### Completion cost and remaining problem

The 46-start schedule has 8,388,608 positions, up to
1,273,405,994 seed bytes and over \(2^{221461796}\)
prime starts per position under Dirichlet GRH.
A 365.25-day model deducts 75 days, .0010003 seconds
per position, 2,444,106.93 projected T4 seconds and
one CPU second for the deterministic base-3 proof,
then 2,554,987.85 T4 seconds for independent base-6
verification. This leaves **20,070,113.09 seconds**
for setup, acquisition and remaining work. At an
assumed 4,700 seconds per start the residual is
19,853,913.09, at most 320,224.40 seconds per centered
term if split equally, including transfer, records
and overruns. Neither the enlarged preparation nor
reading a centered term has a measured physical price.

In fact the horizontal polynomial **after folding**
has more than \(2^{160050141}\) distinct monomials.
At \(p\mid W\) a unit conic has \(p-\chi_p(-2)\)
points by the elementary two-square character sum.
Thus at least \((p-1)/2\) horizontal residues have
a partner. CRT gives density at least \(2^{-m}/B\).
The positive interval \(0\le x<T/64\) fits the clip
and more than half lies in whole periods of \(W\).
Even a single allowed CRT class gives at least
\(2^{r-7-151846106}\) terms. Using all the classes
gives over \(2^{r-7-m-4}\) terms. Across the entire
signed clip \(f\) is injective modulo \(R\) by its
odd difference factor and the length bound \(T<R\).
Consequently these terms cannot cancel elsewhere in
the same operand. Even a bit per surviving term
exceeds the roughly \(2^{67}\) bits of traffic of a
full T4 year at 320 GB/s.

### Reproduction and adversarial checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_alias_projection.py
~~~

The [replay](prime_norm_window_alias_projection.py)
checked 3,176 axis counts, 82,115 local pairs, 16 CRT
tiles with 64,184 passing points and 16 divisor sums.
Across 3,648 miniature rank cases there were 3,294
true sites. The raw, one- and two-axis products had
86,141, 18,871 and 3,712 extraneous sites. All
two-axis extras agreed with reconstruction by
displacement, including 648 singular cases. On the
deliberately short cycles, 1,000 parities actually
changed. Omitting zero squares brought 733 counts
below the true count. These controls test the counting
identity. Their dimensions do not enjoy the physical
error bound.

There were 64,000 nonsaturated dyadic points in
10,906 fibres, 2,144 local Fourier bounds, 84
geometric-energy tests and 108 variance checks.
An independent review reproduced the full-wheel
denominator and identified the factor of four
in the vertical multiplicity, used above. The physical
exponents and schedule comparisons use integer or
rational bounds. Three timed parent runs took .72
CPU and .77 summed wall seconds on a low-priority
M4 thread, peak RSS 22,085,632 bytes. The earlier
wheel census and the independent schedule replay
are separate. No GPU, cloud, production candidates
or predictive holdouts.

A next test is to sum over whole classes of the
filtered indices before emitting a term. Exploit the
same rank step in the vertical congruence and the
horizontal dyadic inverse. Count how many classes
are still required after imposing both coordinates
and the endpoint windows.

### Exposing the internal parities

The 62-term calculation charges individual start
coefficients even when a query returns only their
sum. Test using those answers directly, with a
longer binary transcript. At a budget of \(C\)
centered coefficient evaluations, probe one new
independent start at each step, then bisect an odd
one. Allow an unqueried fallback after any number
of negative replies. Give the \(j\)-th question
\(2^{\min(18,C-j)}\) ranks. At the fallback use
its entire remaining rank capacity capped the same
way. Compare full and truncated paths and one fewer
coefficient. Extend the union estimates to \(2^{24}\)
positions where needed. Optimize the minimum cost
in this model including a sensitivity of 4,700 s
per start. Test the paths on complete small masks,
including even groups with multiple odd starts.
Try a support lower bound for arbitrary single-start
questions on the all-zero path, assuming only the
one-bit reply cost and independent starts.

### A 50-term schedule using the individual answers

Exposing each start separately removes the even
cancellations between starts. It costs more returned
bits and fewer centered evaluations. For example, in
the miniature replay 1,928 of 4,136 successful descents
began with an even number of odd starts. The following
result uses **50 individual binary replies** rather
than the earlier 23 aggregate replies.

Use a cost cap \(C\). Ask one whole start at a time
on the all-zero path. At question \(j\), give it
\(n_j=2^{\min(18,C-j)}\) ranks. Bisection of an odd
answer now fits the remaining terms, each a centered
coefficient of this same start. After \(k\) such
questions another independent start of length
\(2^{\min(18,C-k)}\) serves as fallback without an
initial query. Credit the fallback only if odd.
With the same conditional lower bound \(q(n)\) for
a single start, the gross credit is
\(1-\prod_i(1-q(n_i))\) including the fallback.

For at most \(2^{24}\) slots use \(2^{-59}\) for
the proof guard and seed, \(2^{-259}\) for digits,
and keep the \(2^{-80}\) alias allowance since the
site union is still below \(2^{-91}\). Keep the
per-position false charge \(2^{-23}p_+\) and .002002
execution loss. The two larger tail allowances
follow by doubling the [original bounds](prime_norm_window_free_period.md)
with at most 1,024 starts.

* At \(C=50\), use 32 starts of length \(2^{18}\),
  one of \(2^{17}\), then two of \(2^{16}\), the
  last unqueried before descent. With 8,650,752
  slots and 968,895,865 seed bytes the net floor is
  **.500453645426**. Continuing to singleton starts
  gives .500791867744. At 49 coefficients the full
  path gives .490323399817, and no earlier fallback
  passes the same calculation. At 51 coefficients,
  34 starts of \(2^{18}\) give .505578430964.
* For 35 starts and 50 terms the same primary and
  replay leave 20,069,850.87 seconds before setup.
  At the earlier setup price the remaining
  19,905,350.87 seconds permit **398,107.02 seconds
  per centered term** if divided evenly. This
  includes every input, transfer and decoding cost
  beyond that setup allowance. The candidate
  supply, non-enumerability and proof conditions
  from the 46-start plan carry over.

There is also a lower bound in a limited disclosure
model. Assume the queries and final nomination use
only prior answers and independent coins. Each query
reads a single start with at most \(2^{18}\) slots,
all-zero marks giving zero. Allow arbitrary such
bits, repeated visits and one proof at a leaf.
First couple to the exact marks, paying the global
alias debit separately. Fix the coins. With 35
questions follow the all-zero path for 17 queries.
At most 17 independent starts occur along this
prefix. Grant success whenever **any** of those
starts contains any mark. Each has probability at
most \(2^{18}p'\) by the union bound, where
\(p'=(1+10^{-6}+2^{-23})p_+\). If all are empty
the prefix is fixed. The remaining tree can name
at most \(2^{18}\) candidates in other starts,
still independent of this event. Hence the overall
success is at most
\[
           1-(1-2^{18}p')^{18}+2^{-80}
              <.496995168370 .
\]
At 36 the same bound rises above .5158. It does
not cover joint-start queries or inspecting the
draw itself for rank information. The 50-term
construction and this 36-question necessary count
apply to single-start access only. A fourth replay
including this extension brings the parent usage
to 1.05 CPU and 1.13 summed wall seconds, with
22,298,624 bytes peak RSS.

An independent researcher recomputed the wheel-rate
bracket from the recorded reciprocal sum, verified
the 35-start path depths and obtained gross credit
.5024557927739145572, net .5004536454264095254
and 35-question ceiling .4969951683695181605.
This verifies the conditional arithmetic. A method
for acquiring the centered coefficients at the
modeled price remains open.
