# Can a short recurrence evaluate the finite quadratic row?

## Protocol · 2026-12-19

Use the [complete random row](quadratic_line_radius_strip_singular_budget.md)
with \(n=2^{18},Y=2^{19}, H=7\cdot3^{104795156}, B=3H^2\).
On the finite quotient take
\[
 F_j=f(A-B-8Bj),\qquad 0\le j\le T_{n-1},\qquad
 T_i=i(i+1)/2 .
\]
The desired bit is the sum modulo two on the triangular
indices. Test a shortcut that supplies a short prefix
or suffix of this small-quotient sequence, then advances
by a recurrence. In particular test homogeneous
recurrences in either direction, including coefficients
that depend on the center.

* Seek witnesses in the actual fixed center progression
  under Dirichlet GRH. Prescribe one triangular prime
  and up to \(2^{21}\) other zero positions, including
  off-triangle indices. Use a distinct wheel-external
  prime per zero, charging CRT bits, all repeated-factor
  exceptions and possible marks with the assigned prime.
  Give the precise scope for adaptive queries.
* For the distribution itself bound the probability
  that any prime in 50 rows is on a sequence admitting
  a forward **or** reverse recurrence with at most
  \(2^{18}\) consecutive initial values and transitions
  sending all-zero inputs to zero. Count composite marks
  off the triangles, which need not pass the wheel.
  Test a two-stage local upper bound using exact
  inclusion-exclusion for a small prefix of the sieve
  and degree two for the remaining primes. Require
  a finite obstruction below half, including edge
  positions. Seek the highest certified memory under
  this bound. Compare with ignoring the small-prime
  restrictions.
* Check a reduced construction by direct marks, primality,
  full quotient sequences and independent finite binary
  recurrence tests. Include all small dyadic widths
  through eight where the toy progression is affordable,
  and exhaust local upper-bound checks on reduced
  periods. Use only tiny labels and low-priority CPU.
  Do not infer production prime rates from the controls.

Before the replay, use \(k=1,\ldots,9\) disjoint blocks
on either side of each interior prime. Split adjoining
marks \(p s^2\) at \(s=4096,2^{48000}\), with separate
bounds on the whole small tuple, a mixed pair, and
all large square multiples respectively. Use sieve
prefix lengths two and three with tail limits 257 and
373. Search integer memories through \(2^{22}\) using
independent cap sizes 50 and 302. In the second case
count only the 57,170 admissible outputs of the
[divisor decoder](quadratic_line_radius_strip_singular_divisors.md).
Also test the leading and trailing blocks jointly by
averaging over longer stretches when this decreases
the bound. For the extreme construction use the
narrower auxiliary prime range \((2^{24},2^{26}]\).

## Model and conditional conclusions

Let \(Z_j=A-B(1+8j)\), \(L=T_{n-1}=34359607296\).
All these labels are \(13\bmod24,\ 2\bmod7\) between
\(2^{332192809}\) and \(2^{332192831}\).
Only triangular indices have the full wheel guarantee.
Here \(f(Z)=\tau(Z)/2\bmod2\). A one requires
\(Z=p s^2\) with \(p\) prime. Overcount all such pairs.
The class of \(Z\) implies \((s,42)=1\).

Give the algorithm the first \(d\) bits for free.
It must generate the **exact complete sequence** by
a transition using the preceding \(d\) bits which gives
zero whenever its input bits are all zero. Allow
time-dependent transitions, arbitrary center-specific
parameters and the better of either orientation for each
center. A constant-coefficient affine linear recurrence
of order \(d-1\) is included by adding successive
equations in the binary field.

Under Dirichlet GRH, with \(d=1048576\), the probability
that even one of the 50 independent complete rows has
such a representation and a target prime is below
**.137293**. For the 302-row plan with its restricted
set of 57,170 possible returns the ceiling is **.280684**.
These bounds give free access even to the best recurrence
and an ideal choice among successful centers. Direct
scalar identities, transitions restarting after zeros,
alternative center distributions and partial prediction
require separate analysis.

## Arbitrary prescribed gaps

Fix a target \(i\) and any set of at most \(2^{21}\)
other indices, on or off the triangles. There is a
center in the stated distribution where \(Z_{T_i}\)
is prime and every specified bit vanishes, under GRH.

Assign distinct primes \(q_j\in(2^{24},2^{26}]\)
to these indices with \(q_j\nmid j-T_i\).
There are 2,879,938 available by the
[quotient sieve](cf_sieve.py) and at most one forbidden
per index since \(L<2^{48}\). Prescribe \(Z_j=0\bmod q_j\)
by CRT. The target remains in a unit progression
and the combined modulus \(M\) is below
\(2^{111505902+26\cdot2^{21}}=2^{166031854}\).
The [cyclotomic estimate](quadratic_line_radius_strip_grh.md)
gives a main term for primes on the target progression
greater than \(2^{332192809-28}/M>2^{166160927}\).
Both endpoints together cost less than
\(2^{166096416+29}\) in absolute error.

For each \(j\), the one lift with \(q_j^2\mid Z_j\)
costs exactly \(1/q_j\) of that main term and one
more endpoint allowance. The sum of the fractions is
below \(1/8\). When \(q_j\) divides exactly once,
a mark is possible only at \(Z_j=q_j s^2\), costing
at most \(2^{166096416}\) centers per index.
After subtracting all these counts there are still
more than \(2^{166160926}\) choices. To force just
zeros on a prescribed set one can count directly on
the same CRT progression, without the target prime
condition. The count is at least \(2^{166160954}\)
before the same fractional and square losses, using
the interval length divided by \(M\) within one.

For example isolate \(i=n/2\) by forcing the preceding
and following 900,000 bits to zero, plus every other
triangle. This excludes either orientation through that
memory even if the recurrence is chosen after seeing
the whole sequence. A deterministic exact XOR algorithm
given only the fixed class, the common quotient support
through \(L\) and individual bit probes needs at least
\(n\) probes in the worst case. Follow its zero transcript
and apply the construction to any unqueried triangle,
including all probed positions and other triangles in
the forced zeros. This oracle statement grants no access
to the varying center beyond those replies.

## The probability of a sustained run

A prime at \(j=T_i\) requires a one there. If at least
\(kd\) positions precede it, all \(k\) disjoint preceding
blocks of length \(d\) must contain a mark in the
forward model. A whole zero block propagates forever.
The reverse requirement uses the following blocks.
At distance less than \(kd\) from either end charge the
[full prime marginal](quadratic_line_radius_strip_singular_budget.md)
\(p_*=1.023\cdot10^{-7}\). Count the edges exactly
by \(T_i\), using strict inequality. All calculations
below apply to one target and one direction.

### Small square cofactors

For \(h=k+1\le10\) fixed distinct positions, require
a prime at the target and marks \(p s^2\) with
\(s\le4096\) at the others. Fix those \(s\)'s and
impose their square divisibilities. If compatible, the
center index is in one class, of relative density
\(\lambda\). Use the [Selberg square majorant](quadratic_line_radius_strip_dense.md)
on that progression with \(z=2^{110200000}\).
All prime parts exceed \(z\). Each prime above \(Y\)
sees \(h\) distinct excluded roots except possibly
when it divides an index difference. Differences are
at most \(L<Y^2\), so discard at most \(\binom h2\)
primes. With \(1/V<23.54\), set
\[
 w_h=\frac{23.54}{110200000\cdot.693147}
                   (1-1/Y)^{-\binom h2}.
\]
The main upper bound is \(\lambda h!w_h^h\).
Indeed group the sum of \(1/(r_1\cdots r_h)\) for
\(r_1\cdots r_h\le z\) by its radical on the active
primes. Successive integration gives at least
\(\log^h(z)/h!\). Allowing unlimited exponents costs
at most \(h/(q-h)\) at each active prime by
\((1-1/q)^h\ge1-h/q\). The omitted primes cost
at most \((w_h\log z)^h\). Error accounting follows below.

For a new position in a block of length \(d\) with
\(s=1\), one residue per prime \(q\mid P,\ q\ne7\)
is forbidden by the original center class, since
\(8B\) is invertible at those primes. Use the primes
from five except seven through a specified limit.
For the first \(u\) primes take exact inclusion-exclusion
and on the rest take degree two, an upper bound
pointwise. With \(D_0=\prod_{\rm first}(1-1/q)\),
\(v\) remaining primes, \(\sigma=\sum_{\rm rest}1/q\)
and \(\sigma_2=\sum_{q<r\ {\rm rest}}1/(qr)\), at
most
\[
 P(d)=dD_0(1-\sigma+\sigma_2)
           +2^u(1+v+\tbinom v2)
\]
positions survive. Each intersection has one allowed
residue for its simultaneous divisibilities, giving
at most one unit of count error. Take the minimum
with \(d\) and over the selected cutoffs.

For \(1<s\le4096\), let \(m'\) include all previous
square constraints and \(g=(m',s^2)\). Then \(g\mid Z_j\)
at a compatible position and \(8B\) is a unit modulo
\(g\). There are at most \(d/g+1\) possible positions,
and the additional thinning is \(g/s^2\). This costs
at most \(d/s^2+1\) even with repeated prime factors.
There are 1,169 such \(s\) prime to 42, and
\(\sum_{(s,42)=1}1/s^2=(\pi^2/6)(3/4)(8/9)(48/49)<1.075\),
including 1. Thus the summed main bound is
\[
       (k+1)!\,w_{k+1}^{k+1}
                   (P(d)+.075d+1170)^k .
\]

### Larger square cofactors and errors

If any selected block has a mark with
\(4096<s\le2^{48000}\), keep just the target prime
and that mark. The quotient is still above \(z\).
Discard the at most \(\lfloor48000/19\rfloor\) new
large primes of \(s\) and one possible gap prime.
Replace the inflation in \(w_h\) by
\(1/(1-2530/Y)\) via Bernoulli, calling the result
\(w'\). On a span of length \(l\), with \(g=(m,s^2)\),
the total of the thinning fractions is at most
\[
 \sum_{s>4096}\left(\frac{l}{s^2}+\frac{g}{s^2}\right)
 \le l/4096+6.74 \qquad ((s,42)=1).
\]
Indeed \(g=(P/7,s)\), giving local factors
\(1+q/(q^2-1)<q/(q-1)\) at the remaining wheel primes
and a product at most \(1+2/Y\) above \(Y\). Omission
of \(2,3,7\) divides the wheel bound by 3.5.
Multiply by \(2(w')^2\). The original contiguous-block
comparison uses the looser constant 24.01 once for the
whole span \(kd\). For separated blocks use \(6.74k\).

For \(s>2^{48000}\) use only square divisibility.
Expanding \((P/7,s)\le\sum_{a\mid P/7,\ a\mid s}a\)
gives a total per position below
\(2^{43388-48000}+2^{166096416}/J_0\), with
\(J_0>2^{220686900}\) original centers. Each divisor
contributes at most \(2/2^{48000}\) by summing the
multiples on either side of the cutoff in \(a\).
The second term counts interval rounding.

For every fixed tuple, before summing over positions
or squares, count endpoints relative to **all**
\(J_0\) centers. The extra error including the main
term rounding is at most
\((1+z^2(1+\log z)^{2h-2})/J_0\).
Indeed \(h^{\omega(r)}\le\tau_h(r)\) for squarefree
\(r\), and summing the ordered divisor tuples costs
at most \(z(1+\log z)^{h-1}\). There are at most
\((4096d)^k\) small tuples and \(kd\,2^{48000}\)
medium choices per block selection. All endpoint and
large-tail terms combined are below \(2^{-100}\)
per target and direction, for the full tested range.

### Averaging the forced blocks

When the distance to the edge allows \(b\ge k\)
blocks, every subset of \(k\) among them must work.
Average the bounds over the subsets. The product
bound for small marks uses the exact prime-allowed
count in each block plus \(.075d+1170\). By the
elementary symmetric mean inequality the average
product is at most the \(k\)-th power of the mean.
That mean uses \(P(bd)/b\) for the prime part.
This step needs no independence within a center.
Use \(b=k,32,128,512,2048\) where available and
the best valid bound. The wider grid adds pairs
\((u,\text{limit})=(4,733),(5,1009),(6,1699),(7,3001)\).

Sum the two directional bounds, cap at \(p_*\), then
sum over the output positions. For the restricted
decoder assign its 57,170 possible outputs to the
most expensive bands first. For row cap \(p\), the
independent-draw ceiling is \(1-(1-p)^r\). The
[replay](quadratic_line_radius_strip_singular_memory.py)
rounds all probabilities outwards on a \(10^{-24}\)
grid and minimizes over \(k=1,\ldots,9\). For fixed
\(k\), increasing \(d\) raises the block bounds and
can only remove available longer stretches at a given
position. Thus the optimized ceiling is nondecreasing.

| Rows | Prime count bound | Ceiling at \(2^{18}\) | Ceiling at \(2^{20}\) | Largest \(d\) below half |
| ---: | --- | ---: | ---: | ---: |
| 50 | No local restriction | .022391 | .743128 | 492,422 |
| 50 | Local | .010359 | .297559 | 1,206,731 |
| 50 | Averaged | .009709 | .137293 | 1,423,275 |
| 302 | No local restriction | .075390 | .829911 | 461,297 |
| 302 | Local | .047831 | .408870 | 1,121,471 |
| 302 | Averaged | .046914 | .280684 | 1,253,624 |

The final column is the limit of this certificate.
An independent prime-researcher checked the local
counts, edges, square tail and tuple errors. For
\(d=2^{18},2^{20}\) the unrounded prime block bounds
were 105793.79021575 and 395808.97513591 respectively.
Its initial 302-row comparison at \(2^{20}\) used a
union bound of .59774 at \(k=5\). Charging independent
draws gives the sharper entry above.

## Controls and price

At heights and widths \((5,2),(6,4),(7,4),(8,8),(9,8)\)
take the original small complete-row construction with
wheel through \(\max(7,2n)\). All 842 centers gave
12,365 dense positions, 1,690 FLINT primes, 151 extra
divisor marks and 834 triangular primes. In 128 rows
a triangular prime was the only dense mark. On 303
rows the shorter linear recurrence still exceeded
the triangular width. Direct elimination and
Berlekamp–Massey agreed in both directions on every
row and all 510 binary strings of lengths one to eight.
The translated sieve bound passed 72,930 cyclic windows
for the reduced period \(5\cdot11\cdot13\cdot17\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_memory.py
~~~

The run took .63 M4 CPU seconds, 1.36 elapsed seconds
and 33,783,808 bytes peak RSS. No production powers,
training, GPU or cloud work. Even the free-seed model
fails the target through the stated memories. The
[budget](quadratic_line_radius_strip_singular_budget.md)
still allows 238,684–253,599 seconds per balanced-plan
answer or 15,277–16,235 per unweighted-plan answer,
including seeds and all transitions inside that price.
There is no improvement to the direct estimate.


