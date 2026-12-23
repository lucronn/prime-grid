# A measured wheel pass across 6,144 moving rows

One synthetic pass over 25,165,824 addresses and 65,536 public
primes took 4.600 CPU seconds for list generation, wide reductions
and all row updates. It changed 125,836 bits. Two high slices near
\(2^{35}\) gave 70.236 and 70.046 µs per prime over the whole grid
by component timing. At 70.24 µs, the count upper bound through
\(2^{35}\) projects to 105,633 seconds rounded up, or 29.35 hours.
The conditional one-year schedule permits 115,000 seconds there
and 2,050 µs per added bit plus 10 ms per visit thereafter.

The next band is \((2^{35},2^{54}]\). Explicitly traversing it at
the same rate projects to **over 1,071 CPU-years** even with just
one shared traversal. Retire that extension. Throughput over the
entire first pass and a practical source for the remaining replies
are open. The timing data are synthetic. The probability bounds
assume Dirichlet GRH for supply and the projected T4 proof calendar.

## Draw and setup

Use the [unit-step prime generation law](prime_norm_window_sampler_rails.md#sampling-law)
with wheel \(m\) through \(2^{20}\), its origin \(o\), no prior
exclusions, \(K=2^{219000000}\) and \(H=332192840\). For
\(0\le j<B=6144,\ 0\le i<w=4096\) generate the addresses
\[
                   o+m(x_j+2jK+i),\qquad 0\le x_j<K.
\]
Rows are disjoint and increasing since \(w<K\), and the total
index range is below \(2^{16}K\). The original digit and proof
conditions apply. The lower prime rate below also gives more
than \(2^{218999976}\) prime intercepts per fixed address.
Uniformly sample the initial \(x_0\). For each transition use a
fresh independent prime \(2^{60}\le q<2^{61}\), an independent
uniform \(u\bmod q\) and an independent 48-bit jitter \(v\).
The next word is
\[
                  x'=(x+\lfloor Ku/q\rfloor+v)\bmod K.
\]
This moves only one wide coefficient.

For the [rational-shift estimate](prime_norm_window_sampler_rotate.md#a-short-additive-walk-with-ordinary-residue-updates),
the number of available primes exceeds
\[
 C=\frac{2^{61}}{61\log 2}-\frac{1.25506\,2^{60}}{60\log 2}.
\]
Here and below \(\log\) is natural. A nonzero centered frequency
has at most \(219000000/60\) such divisors. Thus the ideal
centered norm is at most
\(\lambda=\lfloor219000000/60\rfloor/C+\pi/2^{48}
<1.849\cdot10^{-10}\). Generate the denominators from at most
\(80B\) independent 60-bit trial words, using 59 bits to choose
each odd integer uniformly. The mean number accepted exceeds
\(80BC/2^{59}\). Chernoff at \(B\) successes charges below
\(2^{-1000}\) for exhaustion. Couple a fresh 192-bit word
reduced modulo each \(q\) to the ideal numerator with loss below
\(2^{-131}\). Total tape including the initial word and jitters
is at most 31,245,690 bytes.

The high word suffices to check each wrap. Put
\(D_j=\lfloor2^{64}x_0/K\rfloor+\sum_{l=1}^j\lfloor2^{64}u_l/q_l\rfloor\).
In high-word units the unwrapped sum belongs to
\([D_j,D_j+1+2j)\). Indeed flooring and a jitter together cost
less than two high-word units per jump. Check both endpoints
give the same wrap quotient on division by \(2^{64}\). Failure
costs at most \(B(1+2B)/2^{64}\) since the first high word is
independent uniform. Subtract consecutive quotients for the
individual wrap \(b\).

## What the pilot generates

The [native pilot](prime_norm_window_sampler_rowpass.c) uses
the [existing GMP batch tree](quadratic_line_radius_strip_singular_grid_cmbatch.c)
for the first row origin and wheel step. For each public prime
\(p>2^{20}\) there is just one excluded column class per row.
The initial class is the negative origin divided by the step
modulo \(p\). As \(p>w\), at most one column is affected.
Advance the class by subtracting the change in the row start,
which obeys
\[
 q(x'-x+2K)=(u+(2-b)q)K-(Ku\bmod q)+qv .
\]
All early public primes here are below \(2^{40}\), so every
\(q\) is invertible. Use ordinary prefix products for simultaneous
inversion of the jumps at one public prime and subtractive
Montgomery products on words. Keep a bitmap across batches. For
a full pass, prime batches must be contiguous in the ordered
prime list, with the last partial batch charged in full.

The [independent small replay](prime_norm_window_sampler_rowpass.py)
uses the actual large integers on a 16 by 32 toy grid with
\(K=2^{128}\), wheel through 31 and origin 1. For two seeds it
checks four complete intervals ending at exponents 8, 12, 16
and 20 against direct arithmetic with the product of each
interval's primes. First exclusions counted 176, 106, 49, 32
and 172, 103, 62, 41. These 4,096 site decisions all matched.
To exercise wider products the replay shifts the origin to place
a public exclusion at the first or last column of each row near
five different endpoints \(2^{32},2^{35},2^{36},2^{39},2^{40}\).
All 81,920 mask bits on the 160 additional slices matched.

At physical width use an intentionally even dummy first origin
of 332,192,840 bits, the dense 112,241,877-bit wheel step, a
synthetic starting high word and seeded jumps. Each run prepares
65,536 consecutive public primes near its endpoint and reduces
both wide operands against all of them, checking three direct
residues per operand. The row operation processes the indicated
number of primes from that batch. Count actual changes and check
against a separate bitmap population count. The main grid uses
3,145,728 bitmap bytes. Every row of the table starts afresh.

| End exponent | Rows | Row primes | List + reductions, s | Row work, s | Newly excluded | Combined µs per prime |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 6,144 | 65,536 | 1.230711 | 3.368932 | 125,836 | 70.185 |
| 32 | 12,288 | 2,048 | 1.326227 | .200257 | 13 | 118.018 |
| 35 | 6,144 | 8,192 | 1.277587 | .415674 | 5 | 70.236 |
| 35 repeat | 6,144 | 8,192 | 1.324583 | .408244 | 5 | 70.046 |
| 36 | 6,144 | 8,192 | 1.257526 | .409823 | 4 | 69.216 |

The combined rate adds list and tree seconds divided by 65,536
to row seconds divided by the row sample count. The 12,288-row
control uses width 2,048. All other rows use width 4,096.
On the main grid 127,117 trial words produced the jumps. Their
Python generation and serialization took under .030 CPU seconds,
native operand and jump preparation under .380 seconds, and the
final bitmap check under .001 seconds. The separate setup and
input budgets must cover these one-time costs, including generating
the real initial origin, which the pilot omits. Persistent data
transfer, sustained performance and the last partial batch must
also fit the overall budget. For projection, take 70.24 µs per
prime and apply [Rosser and Schoenfeld, Theorem 1](https://doi.org/10.1215/ijm/1255631807)
\(\pi(X)<X(1+3/(2\log X))/\log X\), even charging the wheel primes.
The sample rate is an extrapolation input and can vary with load.

## A clock comparison in 25 levels per rank

Pay a fixed fee \(F\) upfront for preparing the whole early grid.
For the later work use the [concurrent two-proof schedule](prime_norm_window_sampler_overlap.md)
at full overlap and final exponent \(h=70000000\), starting the
finer bands at the end of the early pass. The available times are
\(T_1=10704688.7075\ldots-F,\ T_2=3775363.8787\ldots-F\).
This keeps 75 reserve days, 10,800 setup seconds, 120 input
seconds, the slower T4 projection, separate 1 ms linear charges
and an independent replay. The per-row handling, transition
and upward rounding allowance becomes \(H_0=.001w+1.25\).

Only use a row's own upper price and leading mark in the ordered
scan. The early pass may prepare all rows together since its
charge is fixed. At a cut between rows and for fixed suffix data,
acceptance for either live proof rank is a threshold \(t\le U\)
on the integer clock \(t\) already spent. With no prior mark
and suffix costs \(x,y\) through the first and second occupied
rows, the thresholds are \(T_1-x\) for a prime or
\(\min(T_2-x,T_1-y)\) for false then prime. After an eligible
false, the next prime only needs \(T_1-x\). Other failures give
an empty acceptance set. Floor and cap nonempty thresholds.
Absorbed paths depend only on the prefix.

Both integers fit 24 bits. Decompose \(t\le U\) by their first
differing bit or equality. At any one of these 25 levels the
event is a disjoint union of rectangles \(A_j\times B_j\) with
the \(A_j\) disjoint and the \(B_j\) disjoint. For example,
at a differing bit the two integers share the high prefix and
have bits zero and one there. Conditional prefix and suffix
probability functions have squared centered norms bounded by the
corresponding event probabilities. Cauchy across the rectangles
therefore charges at most \(\lambda\) at a level, for each rank.
Replacing all transitions by independent rows costs at most
\(2\cdot25(B-1)\lambda\), plus the tape and guard costs.
The combined debit is below .000056791. This permits using the
61-bit shifts in the timed comparison.

## Stopped costs with dependence inside a row

Use the [unit-step two-site bounds](prime_norm_window_sampler_rails.md#two-site-bounds)
\(P_M,M_M\) for a prime and mark or two marks, and the
[one-site envelopes](prime_norm_window_sampler_laddercost.md#ordered-outcomes-in-a-segment)
\(p_-,p_+\) for primes and \(\ell,m_+\) for final marks, padding
one-site probabilities by \(2^{-150}\). The unconditional probabilities of a row leading with a
prime or a false mark are respectively at least \(a\) and in
\([b_-,b]\) using
\[
 a=wp_--\binom w2P_M,\qquad
 b_-=w(\ell-p_+)-\binom w2M_M,\qquad b=w(m_+-p_-).
\]
Each lower bound removes every possible earlier mark.

For joint survival at up to four distinct positions at cutoffs
\(u_i\), choose sides \(0<r_i\le u_i\) summing to at most
\(L=109499900\). The simultaneous upper bound is
\(\prod_i(36/r_i)\). To see this, the positions have distinct
residues at every prime above the wheel. If \(\nu_p\) of the
sides allow that prime, the local sum of harmonic weights over
all nonzero exponent vectors obeys
\[
             (1-1/p)^{-\nu_p}-1\le\nu_p/(p-\nu_p).
\]
This follows from Bernoulli's inequality. Strip wheel primes from
all tuples of positive integers \(d_i\le 2^{r_i}\). The sum of
reciprocals loses at most a factor \(V_-^{-\#i}\) from restoring
these primes. Each remaining radical lies below \(2^L\).
The [simultaneous upper square](prime_norm_prefix_message.md)
therefore has denominator mass at least
\(\prod_i(V_- r_i\log 2)\) by the harmonic integral. The endpoint
factor \(1+(1+2L\log 2)2^{2L}/K\) fits inside the rounding to 36.

Let \(c\) be the full cost of later bands at a position. As in
the [stopped moment proof](prime_norm_window_sampler_overlap.md#empty-and-occupied-charges),
sum the increments of cumulative price to the power \(r\) using
the marginal upper survival probabilities for \(m_r\). Do the
same with \(36/\min(u,Q)\) for \(x_r\), where \(Q=L/4\) and
\(u\) is the entering exponent. This latter weight may exceed
one. It allows multiplication over distinct positions.

Independently thin leading primes to \(a\), then convert enough
empty symbols to false to attain \(b\), retaining all charges.
Write \(e=1-a-b\). For the new empty conditional moments take
\[
\begin{aligned}
 eM_1&=wm_1-(a+b_-)c,\\
 eM_2&=wm_2+w^2x_1^2,\\
 eM_3&=wm_3+3w^2 x_1 x_2+w^3 x_1^3,\\
 eM_4&=wm_4+w^2(4x_1x_3+3x_2^2)+6w^3x_1^2x_2+w^4x_1^4.
\end{aligned}
\]
At least \(a+b_-\) of the mass remains occupied with a genuine
complete charge \(c\), justifying the first subtraction. The
other bounds use unconditional powers with enlarged counts of
distinct positions.

For either original occupied symbol remove one full charge.
With one other position the distinguished prime can use side
\(3Q\), a false mark side \(h\), and the other at most \(Q\).
With two others give the distinguished position \(2Q\le h\).
After summing over possible leading positions, use the common
residual bounds
\[
 A=\frac{36w^2}{\min(3Qa,hb_-)},\qquad
 D=\frac{36w^3}{2Q\min(a,b_-)},\qquad
 u_*=Ax_1,\qquad v_*=Ax_2+D x_1^2 .
\]
The replay checks these also dominate the original empty
moments using probability at least \(1-wm_+\). This covers every
reclassification. Apply the [empty-run and two-arrival bounds](prime_norm_window_sampler_overlap.md#waiting-time-before-an-occupied-segment)
with these moments and deadlines. Charge finite exhaustion, the
first wrap, movement, tape, high-word ambiguity and the usual
\(.002102+2^{-60}\) arithmetic and execution risk.

## Calendar and stopping decision

The [192-bit replay](prime_norm_window_sampler_rowclock.py)
checks 87,380 dyadic threshold pairs and 28 local inequalities.
The projection column rounds upward with the single 70.24 µs
price. The floors round downward and require meeting the actual
fees, including speculative work.

| Exact early exponent | Projected early s | Upfront fee s | Later µs per bit | Conditional floor |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 14,521 | 30,000 | 2,050 | .50087928 |
| 34 | 54,463 | 75,000 | 2,050 | .50054837 |
| 35 | 105,633 | 115,000 | 2,050 | .50003278 |
| 36 | 205,064 | 260,000 | 1,950 | .50127550 |
| 38 | 774,764 | 950,000 | 1,500 | .50533600 |
| 39 | 1,507,710 | 1,650,000 | 1,200 | .50110171 |

At 35 the first and second credits exceed .32022285 and
.18252089. Finite supply costs below .00055218, other losses
below .00215880. The next visit costs at most .04895 seconds
per entering address in this contract. Even giving every address
a visit allows only 1,231,867.09 seconds. The elementary lower
count for the next interval exceeds \(4.8128\cdot10^{14}\)
public primes. A single explicit pass over this grid would need
over 390 million whole-grid updates per second, about 27,442
times the sampled rate. Further increases in the exponent make
the gap grow exponentially. This calculation rejects the measured
extension and leaves implicit acquisition open.

## Reproduction

Build in a temporary directory and pass the binary path as the
first argument. The first call checks complete toy draws. The
others time separate public slices. For timings keep the original
single-thread offline settings.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 -I/opt/homebrew/opt/gmp/include prime_norm_window_sampler_rowpass.c -L/opt/homebrew/opt/gmp/lib -lgmp -o /tmp/prime_norm_rowpass
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_rowpass.py /tmp/prime_norm_rowpass
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_rowpass.py /tmp/prime_norm_rowpass 24 6144 4096 65536
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_rowpass.py /tmp/prime_norm_rowpass 32 12288 2048 2048
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_rowpass.py /tmp/prime_norm_rowpass 35 6144 4096 8192
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_rowpass.py /tmp/prime_norm_rowpass 36 6144 4096 8192
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_rowclock.py
~~~

Two builds, two small controls and five native pilots including
the 35-bit repeat took 16.42 CPU seconds, 16.97 summed wall seconds
and at most 247,873,536 bytes peak RSS. The analytic work including
the parameter sweeps, an initial moment guard failure and two
final interval runs used under 7.5 CPU seconds, 8 summed wall
seconds and 90,000,000 bytes RSS. All runs used a low-priority
M4 thread. No predictive holdout, production search or GPU work.
