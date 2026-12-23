# Localization with complete unweighted rows only

## Protocol · 2026-12-19

Use the [random singular row](quadratic_line_radius_strip_singular_budget.md)
with \(H=7\cdot3^{104795156}\), 262,144 terms and no
43 deletion. Replace every weighted query by another
complete sum \(R(A,Bd^2)\) for odd prime powers
\(d\le z\). Holding \(A\) fixed tests the positions
whose positive odd parameter is a multiple of \(d\).
Can this single type of coefficient locate a prime in
the conditional half-odds model with a moderate count
of queries, all containing hundreds of positions?

* Test \(z=31,61,127,251,509,1021\). Count indices
  identified uniquely by the entire divisibility
  vector. Independently check by enumeration and
  counting possible divisors of the bounded least
  common multiple. Accept a row only for an odd bit
  and a unique consistent index. Reject guaranteed
  decoding if any ambiguous singleton is accepted.
  Exhibit an adversarial multiple-mark false return.
* Use the same first, pair and triple inequalities
  under Dirichlet GRH. Give the adversary every triple
  as a possible bad stop. Charge a separate cap on
  the number of odd rows examined, including failed
  decodings. Search up to 2,048 primary probes and
  64 odd rows, comparing total complete evaluations
  at a common price. Use rigorous lower rounding and
  a per-row debit for false marks and randomness.
  Reject plans below one half, including the given
  caps. Account for setup, localization and terminal
  proof. Test every small mask and compare the
  restricted sums with direct recomputation at the
  new dilation. No target-sized arrays or powers.

## Recovery using a single type of coefficient

Assume access to
\[
          R(A,B)=[q^A]\Delta_1^5\Delta_B,\qquad
         \Delta_j=\sum_{t>0\ {\rm odd}} q^{jt^2}
                        \quad\text{over }\mathbb F_2 .
\]
In the [complete-row distribution](quadratic_line_radius_strip_singular_budget.md)
the support in \(t\) is exactly \(1,3,\ldots,T\),
\(T=524287\), with \(n=262144\) labels. For any odd
\(d\), \(R(A,Bd^2)\) is the parity of just the terms
with \(d\mid t\). This follows by the bijection
\(t=dv\) with \(v\) positive odd, including the
endpoint. All calls keep the same sieve, eligible
sizes and trace conditions. There is no clipping,
shifted center or individually weighted query.

On an odd row, query once per odd prime power \(d\le z\).
Accept only vectors compatible with **exactly one**
parameter \(t\). For \(z=509\) this costs 108 complete
bits. Every secondary sum has at least 515 terms.
The largest is at \(d=3\), covering 87,381 positions.
With a single marked label, the answers are the
divisibility vector of its parameter. A collision
causes the row to be discarded. With several marks
the observed vector may be inconsistent or misleading.
Only a deterministic certificate can settle the returned
label.

### Counting the uniquely decodable parameters

Let \(M\) be the least common multiple of all tested
powers. A parameter's divisibility vector determines
\(d_0=\gcd(t,M)\) by the longest initial run of yes
answers at each prime. Inconsistent runs are rejected.
Every \(d_0\mid M,\ d_0\le T\) occurs since it is
itself an odd parameter. The next parameter with that
vector, ignoring the upper bound, is
\[
               d_0\ell,\quad
 \ell=\min\{q\text{ odd prime}:v_q(d_0)=v_q(M)\}.
\]
An odd multiplier preserves the gcd exactly when it
uses only such primes. This includes every prime above
\(z\). The vector is therefore unique iff \(d_0\ell>T\).
The [replay](quadratic_line_radius_strip_singular_divisors.py)
counts such divisors recursively and independently
sieves the odd parameters, multiplying the code by
\(q\) on multiples of each \(q^j\). Each recorded
unique code equals the parameter itself.

### Finite stopping rule

Let \(U\) be the set of uniquely decodable positions.
First consider the true prime bits. Let \(S\) count
primes on \(U\) and \(K\) count all primes on a random
row. With \(g_0=.013775187\), the same marginal and
ordered pair bounds as in the complete-row calculation give
\[
  \Pr(K=S=1)\ \ge\ \mathbb E[S(2-K)]
      \ \ge\ |U|g_0/n .
\]
In the mixed pair term each position of \(U\) has
\(n-1\) possible partners on the entire row. Every
odd response which can give a wrong accepted parameter
has \(K\ge3\) on the ideal inputs. Bound this event
by \(\delta=.000525\) from the third factorial moment.
The probability of an odd response is at most
\(q=.0268\) by the first moment.

Allow at most \(r\) primary rows and at most \(c\)
attempts to decode odd rows. Stop at the first accepted
parameter and count an incorrect stop as a failure.
Let \(p\) be \(|U|g_0/n\) rounded down to a multiple
of \(10^{-12}\). Set the lower bound \(F(0,c)=F(r,0)=0\)
and otherwise take
\[
 F(r,c)=p+(q-p-\delta)F(r-1,c-1)+(1-q)F(r-1,c)
\]
rounded down on the same grid. The continuation value
with more decoding budget is greater or equal. Replacing
a success by a continuation, a continuation by a bad
stop, or an even row by a neutral odd row can only
lower success. This proves the recurrence by induction
with independent draws. The implementation checks
monotonicity on every visited state. Finally subtract
\(36\cdot10^{-9} r\) by coupling to the sampled marks,
using the per-row false mark and bit rejection bound.
There is no extra debit for visiting the same label
in multiple sums.

### Results

The table minimizes the worst-case number of
coefficients for this rounded lower bound over the
stated grid. Blank schedules fail the cap. The search
can stop at a fixed \(z\) when even one further set of
secondary queries would exceed the best total.

| \(z\) | Secondary bits | Smallest support | Unique positions | Rows | Attempts | Calls | Net floor |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 13 | 8,456 | 449 | | | | |
| 61 | 21 | 4,297 | 3,711 | | | | |
| 127 | 37 | 2,064 | 14,911 | 1,477 | 38 | 2,883 | .500035277968 |
| 251 | 62 | 1,044 | 32,576 | 554 | 13 | 1,360 | .500165193617 |
| 509 | 108 | 515 | 57,170 | 302 | 7 | **1,058** | **.500265783465** |
| 1,021 | 188 | 257 | 85,075 | 333 | 4 | 1,085 | .500013295322 |

The 509 case charges 79,167,488 primary labels,
82,575,074 position visits including repeat appearances,
and up to 8,380,504,832 random bytes streamed over
the draws. With a 75-day reserve, a millisecond per
position visit and the same 90.23–101.97 T4-days
for the trace and independent replay, the remaining
equal allowance per complete coefficient is **16,235,
15,498 or 15,277 seconds** at product-to-square ratios
1, 1.5 or 2. This remains conditional on Dirichlet
GRH and requires a sufficiently fast implementation.
Even \(R(A,B)\) itself has no measured acquisition cost
within that limit. These are break-even prices.

### Small controls

For \(n=4,8,16\) use cutoffs \(3,5,7,11\). The
direct coefficient comparison with \(H=3,7,9,21\),
\(B=3H^2,\ A=B(2n-1)^2+13\), passed 132 dilations.
All 544 odd input patterns across the smaller two
widths and four cutoffs gave 152 unique-vector
acceptances, including 54 wrong returns on multiple
marks. All 48 singleton tests were consistent.
At \(n=8,z=5\) the marks \(t=9,13,15\) give no
at three and yes at five, falsely identifying \(t=5\).
The triple allowance covers this failure mode.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_divisors.py
~~~

The M4 replay used .56 CPU seconds, .66 elapsed seconds
and 34,766,848 bytes peak RSS. Only small labels and
the ordinary 19-bit parameter indices were formed.
No production powers, GPU, cloud or training.

An independent gcd table using the explicit least
common multiple confirmed all 57,170 unique codes at
509. A separate 50-decimal evaluation used the closed
form
\[
 p\sum_{i=0}^{r-1}\sum_{j=0}^{\min(i,c-1)}
 \binom{i}{j}(q-p-\delta)^j(1-q)^{i-j}.
\]
After the debit it gives .49980608982302 at 301 rows
and .50026578355155 at 302 with seven attempts.
The independent check used .15 M4 CPU seconds, .19
elapsed seconds and 18,317,312 bytes peak RSS.

