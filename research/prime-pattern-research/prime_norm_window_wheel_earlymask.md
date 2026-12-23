# What do the first 68 bits of sieving buy?

## Protocol · December 20, 2026

Keep the [independent long panels](prime_norm_window_wheel_buchstab.md),
fixed wheel through \(2^{25}\), 256 panels of 32,768
or 192 panels of 43,690 ranks, up to eight primaries
and an independent replay of the successful proof.
Keep the whole input, execution, sampler, digit, guard,
handoff and reserve charges. Study what is observable
after striking every prime through \(2^{68}\), including
every earlier intermediate mask and the actual identities
of primes hitting each rank. Require the physical
calendar to include the price of finding those strikes
before charging the later sieve.

1. Test whether an empty early mask saves more than
   one second in expectation under a per-panel allocation
   of the full acquisition budget, or improves the
   worst-case calendar. Compare a direct check for a
   common divisor and count all missed panels. Quantify
   the prime mass lost by skipping other low-count
   panels, against random skipping at equal volume.
2. Test the stronger prediction that **every** adaptive
   choice of at most eight proofs using all the early
   records, its own independent randomness and previous
   binary proof results has probability below .000003.
   Use the all-fail path. Include all ranks and panels.
   Require a bound on the law of the complete records,
   before selecting a rank, that survives data-dependent
   choices. A proof that assumes independence after
   selecting the best panel fails this test.
3. Use a signed expansion of the categorical record at
   each prime, stopping at order \(8l\) on a panel of
   length \(l\). Try to include strike multiplicities
   up to seven and charge all higher ones. Test the
   unconditional law against independent local CRT
   states, and test the law at a fixed prime rank by
   shifting the intercept and varying the slope.
   Bound the actual endpoint error of that shift.
4. Require exact joint histograms on complete small CRT
   periods at primes 3 and 5, and 5 and 7. Include prime
   powers, common divisors, rank collisions beyond the
   permitted range, an incomplete box and three-prime
   signed expansions. Compare all-fail union accounting
   with exact adaptive outcomes on independent pairs
   of toy panels. Include deliberate leakage of prime
   labels as a failed control. Use symbolic physical
   sizes and one low-priority M4 thread, no fitted
   model, production draws, GPU or cloud.

## Result

Even with the complete early strike records available for
free, **eight adaptive proposals have success probability
below .000002922254** under the same prime-rate hypotheses.
An early mask is empty with probability below
\(2.598\cdot10^{-9}\). Once common divisors are detected,
the joint event of an empty mask and no common divisor
has probability below \(2^{-17000}\). At the full later
stage allocation this saves at most 1.440 ms in expectation
on 256 panels, or 3.003 ms on 192.

### What the observer receives

Let \(r=166096404,\ Y=2^{25},\ z=2^{68}\),
\(P=\prod_{5\le p\le Y}p,\ D=2^{110730965}\)
and \(H=18DP\). With the same fixed passing class \(c\),
write \(N(u)=2^{2r}+1+D(3+18c)+Hu\). A panel has
\[
 N_i=N(v+iw),\quad w=1+2t,\quad 0\le i<l,
 \qquad v<V=2^{173058884},\quad t<R=2^{173058804},
\]
with both uniforms independent starting at zero. There
are \(g=256\) or 192 independent panels and
\(l=\lfloor2^{23}/g\rfloor\) respectively. At each
prime \(Y<p\le z\) the record is the vector of valuations
of every label. This includes strike identities, their
order by prime, all intermediate masks, and the ranks
and counts of every duplicate strike. The observation
model allows the whole set of these records and arbitrary
functions of them, including ranking or fitting on the
observations. The independent random tape used for
decisions is separate from the hidden label draws.
Access to the latter, to exact nonzero residues, to
intermediate proof states or to further divisibility
information would enlarge the observation model.

First clip every valuation at seven. By varying \(v\)
at fixed slope, the probability of any actual clipping
error on any panel is at most
\[
      2^{23}\left(\frac{1}{7Y^7}+\frac zV\right)<2^{-154}.
\]
This uses the event \(p^8\mid N_i\) and the integral
bound on \(\sum_{n>Y}n^{-8}\). Charge this once for
the entire observation.

### Independent local records over a finite box

In the reference experiment, sample \(v,t\) independently
and uniformly modulo \(p^7\), afresh at each prime.
The chance a particular rank survives is
\(\theta=\prod_{Y<p\le z}(1-1/p)\). By the
[Rosser–Schoenfeld product bounds](quadratic_line_radius_strip_square_budget.md),
\[
  \theta\ge
  \theta_0=\frac{\log Y}{\log z}\,
    \frac{1-1/(2\log^2Y)}{1+1/(2\log^2z)}
       >.36695230,\qquad
  \sum_{Y<p\le z}1/p\le-\log\theta<1.02.
\]
At each prime, with probability \(1/p^2\) both
the first label and the slope vanish modulo \(p\),
striking every rank. Otherwise at most one rank
is struck, as \(p>l\). The probability of any strike
is \(l/p-(l-1)/p^2\), so the mean number of striking
primes is at most \(\lambda=1.02l\).

The entire joint law is close in total variation,
including the identities of the striking primes.
To see this, use the signed point-mass decomposition
\[
 \delta_{X_p}=\delta_0+(\delta_{X_p}-\delta_0)
\]
for each vector \(X_p\), with 0 the empty vector.
Expand the tensor product in increasing prime order.
On reaching \(K=8l\) difference factors, keep the
remaining suffix equal to its original point mass.
For any realization with \(B\) striking primes the
sum of the norms of these remainder terms is at most
\(2^K\binom BK\) in \(\ell^1\). Indeed the selected
factors must all be nonzero records, each difference
has norm two, and the untouched suffix has norm one.

For any set of at most \(K\) primes the joint CRT
modulus \(M\) divides the product of their seventh powers.
It has \(\log_2 M\le476K\le166371520\). In the actual
box every joint residue probability differs from its
ideal value by at most a relative \(3M/R<\epsilon=2^{-6600000}\),
by counting complete periods in both coordinates.
The same bound therefore holds for every joint event
on that subset. Let \(\rho_p\) be its individual
reference strike probabilities, summed over all
primes to at most \(\lambda\). For each fixed set
\(A\) of \(j<K\) indices the two expected expansion
terms differ in norm by at most
\(\epsilon 2^j\prod_{p\in A}\rho_p\), by summing
over the possible nonzero vectors at those indices.
The two remainder bounds use
\(\sum_{|A|=K}\prod_{p\in A}\rho_p\le\lambda^K/K!\).
The aggregate law error in \(\ell^1\) is at most
\[
 \epsilon e^{2\lambda}
       +(2+\epsilon)(2e\lambda/K)^K<2^{-90000}.
\]
Here \(2e\lambda/K<1/\sqrt2\) and
\(2\lambda/\log 2<130000\). Every deterministic
compression or adaptive traversal of the records
inherits the same total variation allowance.

### Conditioning on the rank that could win

Fix a rank \(i\) and translate to \(y=v+iw\).
For a fixed \(y\) with \(N(y)\) prime, every prime
in the observed range sees a unit at rank \(i\).
At each \(p\), dividing the line by this unit gives
\[
       N_j/N_i=1+(j-i)\,Hw/N_i\pmod {p^7}.
\]
In the reference law conditional on survival of \(i\),
the unit at \(i\) and \(w\) are independent, and
\(Hw/N_i\) is uniform. For fixed \(y\) the latter
is still uniform on a complete slope period. Thus the
one-coordinate version of the preceding expansion
compares the actual uniform slope at this fixed \(y\)
with exactly the reference law conditioned on \(i\)
surviving. Its per-prime strike probability is
\((l-1)/p\), so the same error bound applies.

The translated box contains the rectangle
\(2lR\le y<V,\ t<R\) and is contained in
\(0\le y<V+2lR,\ t<R\). Both intervals are long
enough for the [prime rate bounds](prime_norm_window_wheel_buchstab.md)
under Dirichlet GRH. Set \(\delta=2lR/V\le2^{-63}\),
\(p_-=(1-10^{-6})13404079617/10^{17}\),
\(p_+=(1+10^{-6})13404080092/10^{17}\).
For any \(0\le f\le1\) of all clipped records, let
\(I_i\) indicate survival and \(E_*\) denote expectation
in the product of the reference panels. If \(P_i\)
is the actual prime flag, then
\[
\begin{split}
E[P_i f]&\le p_+(1+\delta)
       \left(E_*[I_i f]/\theta+2^{-89000}\right),\\
E[P_i f]&\ge p_-(1-\delta)
       \left(E_*[I_i f]/\theta-2^{-89000}\right).
\end{split}
\]
This follows by summing first over the eligible \(y\)
and then over the full slope rectangle. The doubled
error allowance covers replacing all other panels by
their independent references. These are weighted
expectation bounds, so they apply even to very rare
data-dependent choices without dividing by a tiny
selection probability.

### Adaptive proof paths

Fix the decision tape and the full early records.
Run the choice procedure on the path where each
attempt reports failure. Let \(f_i\) indicate that
rank \(i\), now including its panel address, occurs
at least once on this path. Early stopping, retries
and guesses on struck ranks are allowed. We have
\(\sum_i f_i\le8\). A first success must occur on
that same path up through the first positive answer.
Summing the upper bound yields
\[
 \Pr(\text{a prime in at most eight proposals})
 \le\frac{8p_+(1+2^{-63})}{\theta_0}+2^{-150}
 <.000002922254 .
\]
The slack covers the union of clipping errors and
all finite-box errors. Previous proof feedback
here consists of a binary pass or fail, with a
failed or skipped proposal consuming its slot.
If the deterministic guard or digit cap can be
checked for free before a slot is charged, add
their all-rank exceptional probability bounded by
\(2^{-59}+2^{-259}\), which preserves the displayed
rounded ceiling. A proof and an independent replay
can only certify a genuine prime on the selected
path. This bound covers simultaneous inspection
of all early cutoffs, with no trial factor for
trying different patterns on the same observations.

### Skipping based on the entire mask

In the reference law any two distinct ranks have
independent survival flags because the map from
\((v,t)\) to their two residues is invertible at
each prime. Thus for \(S=\sum_{i<l} I_i\),
\[
       E_*S=l\theta,\qquad
       \operatorname{Var}_*S=l\theta(1-\theta).
\]
For a panel-discard rule \(f\in[0,1]\) with
\(E_*f=\alpha\), summing the weighted bounds shows
that the relevant fraction of prime mass is
\(E_*[Sf]/(l\theta)\), up to the explicit prime-rate
and box errors. Cauchy gives
\[
 \left|\frac{E_*[Sf]}{l\theta}-\alpha\right|
 \le\sqrt{\alpha(1-\alpha)(1-\theta)/(l\theta)}.
\]
This also holds for the average over all panels by
including an independent uniform panel index in
the expectation. With all other records available,
the best improvement over random skipping is bounded
by .003628 and .003142 of total reference prime mass,
respectively. For a 10% discard rule, even after
multiplying the lower bound by
\((1-\delta)p_-/p_+\) and charging the record errors,
at least **9.782%** or **9.811%** of expected primes
are lost. This controls expected prime counts, prior
to the later rough sieve and quota stopping.

### Empty masks and calendar

By partial summation using the
[prime count inequalities](prime_norm_window_wheel_factorial.md)
the probability of any common strike is at most
\[
 \sum_{p>Y}p^{-2}
 \le -\frac{\pi(Y)}{Y^2}
       +2\int_Y^\infty\frac{\pi(t)}{t^3}\,dt
 <\frac{2\cdot1.25506-1}{Y\log Y}
 <2.597145\cdot10^{-9}
\]
in the reference law. Conditional on no common strike,
each prime independently strikes each specified rank
with probability \(1/(p+1)\), hitting at most one.
The chance that every rank is struck is bounded by
the product of the separate hit probabilities.
Indeed, conditioning a rank to be missed can be
implemented by redrawing only strikes at that rank
from the remaining categories, so hitting all the
other ranks becomes at least as likely. Apply this
inequality recursively. Each rank's survival
probability under this conditioning is at least
\(\theta\), hence the all-hit probability is at most
\(e^{-l\theta}\). Adding the box error leaves the joint
probability of no common strike and no survivor below
\(2^{-17000}\). This event needs only divisibility,
so no valuation clipping loss is needed. Every common
strike is already detected by \(\gcd(N_0,Hw)>1\).
Computing that gcd would itself require time.

Charge all panel setups up front. With \(k\le8\)
primaries and \(b\) successful-proof replays, \(b=0\)
on exhaustion and \(b=1\) on a verified success, the
projected seconds used are
\[
\begin{aligned}
&75\cdot86400+9400g+.0010003\cdot2^{23}\\
&\quad+k(2444166.9146681768+1)+b\,2555077.8216681768\\
&\quad+\sum_{\rm reached}\bigl(C_{\rm early}
                     +[S>0]\,C_{\rm later}\bigr).
\end{aligned}
\]
The proof powers include one handoff second apiece
and each primary has a further CPU second. Charge any
prefetched masks before stopping, all failed work,
generation, correction, decoding and transfer. With
the base-3 guard proof and independent base-6 verification
of the first success, the conservative \(k=8,b=1\)
budget gives the following bounds. Setup, slot and
proof charges are identical with and without exact
empty-panel skipping. The savings assume a fixed
later charge no greater than the indicated per-panel
allocation and give all early work for free.

| Panels | Input bytes | Seconds left | Later seconds per panel | Maximum expected saving | Early break-even per panel |
|---:|---:|---:|---:|---:|---:|
| 256 | 11,075,766,016 | 554,387.7364 | 2,165.5771 | 1.440 ms | 5.625 µs |
| 192 | 8,306,824,512 | 1,155,987.7364 | 6,020.7695 | 3.003 ms | 15.637 µs |

The worst case saves zero later calls. Before any
panel is observed the expected saving per reached
panel is bounded by its allocation times the empty
probability. For prefetching, the sum over all panels
bounds savings even under arbitrary reordering.
One additional read of the two long uniforms per
panel at 320 decimal GB/s takes 135.20 µs. A literal
shared prime sweep through 68 bits takes over 198
years at one visit per nanosecond, even with free
prime generation and free application to all ranks.
A sieve integrated into the later calculation may
reduce individual-rank work. These bounds concern
skipping entire panels and using early records for
nomination.

Keep all [prior losses and supply](prime_norm_window_wheel_buchstab.md),
including .002002 per allowed proposal, \(13404080092/10^{17}\),
\(2^{-59}+2^{-259}+2^{-27}+2^{-215}+2^{-70}
+2^{-1000}+10^{-32}\), and over \(2^{173058861}\)
prime lifts per rank under GRH. Empty-only skipping
preserves the .50 conditional stopping calculations
at the same later cutoffs, pending an affordable
evaluator. There is no measured reduction in the
[direct .50 estimate](prime_norm_window_reciprocal.md)
of about 138,222 years on a T4 and a concurrent M4
thread. The next test is whether early strikes can
reduce the price of covering the remaining ranks
inside each panel without an explicit prime sweep.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_earlymask.py
~~~

The [replay](prime_norm_window_wheel_earlymask.py) enumerated
51,850 lines on two complete CRT periods and checked
336 fixed unit anchors. Each full histogram factored
into local laws and the anchored slope histograms
matched the survival-conditioned laws exactly. At
rank gap five modulo five the pair-survival count was
20 instead of 16. In a separate 270-line incomplete
box the four signed truncations had unnormalized
errors 484, 634, 264 and 0 against bounds 834, 832,
264 and 0.

Across 1,500,625 ordered pairs of toy panels, the
two-query policy used 2,490,624 actual queries and
won 622,656 times. The all-fail paths used 2,822,400
queries and carried exactly 705,600 prime flags, one
quarter per query as predicted. Reading the hidden
prime labels gave 1,172,296 wins, violating the
mask-only upper bound. One low-priority M4 run used
.17 CPU and .20 wall seconds, peak RSS 17,661,952
bytes. No production labels, GPU, training or cloud.
