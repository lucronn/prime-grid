# One step across all rows and three-bit prefix counts

Three rows of 6,700,000 positions each can use the same step.
The only selection queries are **69 comparisons** of unmasked
prefix counts modulo eight. The fixed arithmetic weights use
only the binary lengths of the indices. The model gives a net
discovery floor above .50038235 under Dirichlet GRH and timely
acquisition, including three primary attempts and one replay.

The [native pilot](prime_norm_window_sampler_rotate.c) computed
three starting positions per 52-bit sieve prime in 187.13 ns
on one M4 thread. Reducing three wide synthetic operands for
those calculations cost **37,013 ns per prime**. Even spending
the whole screening budget on the interval from \(2^{32}\)
through \(2^{52}\) allows only 59.90 ns. Retire this explicit
sweep. An implicit evaluation of the prefix counts remains open.

## The measurements

Keep the [unwrapped population](prime_norm_window_sampler_bulk.md)
with \(W=2^{20}\), \(K=2^{219000000}\), \(H=332192840\),
\(m=8\cdot3^{69863450}\prod_{5\le p\le W}p\) over primes,
and the same origin \(o\) and zero prior exclusions. Put
\(T=K/2^{40}\). Take a common uniform integer \(K\le y<K+T\).
With starts \(x_j\) specified below the labels are
\[
       n_{ji}=o+m(x_j+i y),\quad 0\le i<N\le2^{26}.
\]
The starts are below \(y\). Even the upper bound
\(m\,2^{28}K<2^{H-30}\) preserves the digit range and
the [deterministic proof and replay](prime_norm_window_turns.py).

Use either of two definitions of a mark.

* For the [fixed dyadic score](prime_norm_window_sampler_tol.md)
  put \(R=2^{22}\) and
  \[
  A(n)=\sum_{d\mid n,\ d\le2^{109051891}}\mu(d)
  \left(R-\left\lfloor
     \frac{\operatorname{bitlength}(d-1)+12}{26}\right\rfloor\right).
  \]
  The bit length at zero is zero. Mark precisely
  \(A(n)\equiv R\bmod 2R\). This version needs 23 bits
  per completed slot. A mark implies \(A(n)^2/R^2\ge1\).
* For a [smooth sieve](prime_norm_window_sampler_smooth.md) with
  exponent \(h\), mark each slot with no strike through \(2^h\).

Both mark every prime. Let \(C(t)\) count marks before position
\(t\) in the current row. Choose an independent uniform
128-bit word \(b\) per row. Bisect the slot range and take the
left half at midpoint \(t\) if
\[
           2^{128}(C(t)\bmod B)>b(C(N)\bmod B).
\]
Reuse the total and word throughout. The left end of a subrange
never changes the origin of the prefix. Try the resulting slot
once, stopping at the first proved prime and independent replay.
The calendar permits one proof even on a row with no marks.
With \(0<J=C(N)<B\) the result has rank
\(\lfloor bJ/2^{128}\rfloor\), numbered from zero. The total
variation error is at most \(N/2^{128}\). Give zero credit for
every \(J\ge B\), including rows on which the comparisons
would still succeed.

| Rows \(D\) | Positions per row \(N\) | Mark | \(B\) | Bits returned | Net floor | Seconds left |
|---:|---:|---|---:|---:|---:|---:|
| 3 | 7,000,000 | Fixed | 10 | 69 | .50467408 | 7,483,584 |
| 3 | 6,700,000 | Fixed | 8 | 69 | .50038235 | 7,484,484 |
| 4 | 4,194,304 | Fixed | 6 | 88 | .54445816 | 3,122,538 |
| 3 | 6,000,000 | Smooth at 72,000,000 | 8 | 69 | .50102202 | 7,486,584 |
| 2 | 67,108,864 | Smooth at 74,000,000 | 64 | 52 | .50062462 | 11,735,635 |

For the modulus-eight fixed score the total allowance averages
108,470 whole seconds per comparison. Each comparison includes
a nonlinear mark count, and acquiring the first total also
costs time. The [calendar](prime_norm_window_sampler.py) charges
75 reserve days, 10,800 setup seconds, 120 input seconds,
.001 seconds per position, \(652514127\) square equivalents per
primary and \(664385680\) for replay at .0066899224 seconds each.
All additional work including any preliminary sieve fits only if
it stays within the last column. The probabilities concern discovery
and proof. EFF also requires discovery priority and publication.

## A short additive walk with ordinary residue updates

Choose \(x_0\) uniformly in \([0,K)\). At every transition choose
a fresh uniform prime \(q\in[2^{42},2^{43})\), an independent
uniform integer \(a\in[0,q)\) given \(q\), and an independent
uniform \(b'\in[0,2^{20})\). Set
\[
      x'=(x+\lfloor ya/q\rfloor+b')\bmod y .
\]
At fixed \(y\) the transition preserves the uniform measure on
the cyclic group of order \(y\). To bound its centered operator
norm, take a nonzero centered frequency \(k\) and write
\(t=|k|/y\le1/2\). Before rounding the mean phase over \(a\)
is \([q\mid k]\). The rounding changes the average by at most
\(2\pi t\). The independent jitter multiplies it by a geometric
average of magnitude at most \(\min(1,1/(2^{21}t))\).
Thus the multiplier has magnitude at most
\[
 \lambda=\frac{\lfloor219000000/42\rfloor}
 {2^{43}/(43\ln2)-1.25506\,2^{42}/(42\ln2)}+\pi/2^{20}
 <.000052415 .
\]
The denominator is a lower bound on the number of available
primes by [Rosser and Schoenfeld](https://doi.org/10.1215/ijm/1255631807).
At most the numerator divide \(k\), since \(|k|<K\).
Fourier diagonalization gives the same norm for arbitrary
centered square-integrable functions.

Couple the initial start to a uniform residue modulo \(y\)
at cost at most \(2^{-40}\). Replace one transition at a time
by an independent uniform start. Conditional on each endpoint
the failure probabilities of the prefix and suffix are in
\([0,1]\). Each has centered norm at most \(1/2\). Therefore
the change in the all-failure probability is at most
\(\lambda/4\) per replacement. Finally couple the independent
starts to uniforms on \([0,K)\) at cost at most \(D2^{-40}\).
The common \(y\) persists through every comparison.

For each denominator use at most 2,048 independent 42-bit
draws indexing odd integers in the interval. Accept the first
prime by a deterministic small-prime test. The probability
of exhausting these draws is below \(2^{-140}\) by the same
prime count. Reduce a 192-bit word modulo \(q\) for \(a\)
with error below \(2^{-149}\). The three-row tape cap including
all words is 54,771,600 bytes. In addition to these debits and
the rank error, subtract the previous .002102 plus \(2^{-60}\)
for execution and arithmetic.

### The actual shared computation

Let \(S=my\) and \(A_j=o+mx_j\) here denote the step and starts
of the label progressions. If the wrap is \(w\) then
\[
 q(A_{j+1}-A_j)=uS+vm,\qquad
 u=a-wq,\qquad v=qb'-(ya\bmod q).
\]
At physical size \(y/q>2^{20}\), so \(w=0,1\) and the two
multipliers fit in signed 64-bit words. Put \(Q=\prod_j q_j\).
For any period \(d\) coprime to \(SQ\), use a single inverse
\(I=(SQ)^{-1}\bmod d\). The first positions for all rows are
\[
 r_0=-A_0 QI\bmod d,\qquad
 r_{j+1}=r_j-(u_jS+v_jm)(Q/q_j)I\bmod d .
\]
Thus the only wide inputs to this step are \(A_0,S,m\).
When \(d\) shares support with \(SQ\), the miniature implementation
uses each start directly. Write \(g=(S,d)\), skip a row unless
\(g\mid A_j\), then reduce the progression to step \(S/g\) and
period \(d/g\). This handles a zero step modulo \(d\) as well.

## Conditional probability with a shared step

First use independent starts in \([0,K)\) conditional on \(y\).
Let \(P\) be the number of primes in one row. The
[GRH supply bound](prime_norm_window_sampler.md) at each fixed
slope and slot uses
\[
 \rho=\frac1{V_+H\ln2}-2^{-180},\qquad
 \rho_+=\frac1{V_-(H-34)\ln2}+2^{-180}
\]
with \(V_-=.04049846092781,\ V_+=.04049846092782\).
The progression has length \(K\) in the start and both endpoints
remain in the stated magnitude range. Thus each slot has over
\(2^{218999976}\) prime starts at each slope.

For distinct \(i,j\) bound the probability of a mark at \(j\)
given a prime at \(i\), **averaging over the slope**. Freeze
\(x+i y\). Each fiber has an interval of slopes, with at most
\(K+NT\) fibers. The step for \(j\) is \(m(j-i)\).
There is at most one prime \(p>W\) in the gap. When it occurs,
the second label is nonzero modulo \(p\) since it agrees with
the first there. For the fixed score use the squared Fourier
norm on a complete period before substituting the step. Its
mean square conditional on avoiding \(p\) is at most \(p/(p-1)\)
times the unconditional mean by nonnegativity. All terms
involving \(p\) now vanish. The other residues retain their
full uniform distribution by CRT, giving exactly the restricted
norm required for the new step. For the smooth sieve the same
factor comes from the change of wheel density.

Use the [line Gram estimate](prime_norm_window_sampler_bulk.md)
with \(z=2^{109499900}\) or the smaller fixed level. Relative
endpoint cost is bounded by
\[
 \frac{(K+NT)z^2(1+2\ln z)}{\rho KT}<2^{-107}.
\]
Hence the conditional mark probability is at most
\[
 c=(1+2^{-20})(1+2^{-107})c_0,\qquad
 c_0=3.751279\cdot10^{-7}\quad\text{or}\quad
 c_0=1/(V_-S_*(h)).
\]
Use the [fixed norm](prime_norm_window_sampler_tol.md) or the
[smooth harmonic sum](prime_norm_window_sampler_smooth.md) respectively.

For each fixed \(y\) let \(a_*=N\rho\) and
\[
 t_y=1+\mathbb E[P(J-1)\mid y]/a_*,\qquad
 \mathbb E_y t_y\le \bar t=1+(N-1)c\rho_+/\rho .
\]
Define \(I(t)\) by linear interpolation of \(1/j\) at integer
\(1\le j\le B/2\), then a line to zero at \(B\), then zero.
It is convex and decreasing in the weak sense. The last line is
tangent to \(1/t\) at \(B/2\). It minorizes the credited reciprocal
on the integers. Weight the law of \(J\) by
\(P/\mathbb E[P\mid y]\) and use Jensen. Since
\(\mathbb E[P\mid y]\ge a_*\), the ideal row success probability
is at least \(a_* I(t_y)\). This includes the entire overflow debit.

With \(D\) independent starts at that slope the success floor is
\(1-(1-a_*I(t_y))^D\). It is concave on each linear piece of \(I\)
in the feasible range \(a_*I(t_y)\le1\). Let
\(h(j)=1-(1-a_*/j)^D\), \(k=\lfloor\bar t\rfloor\).
Use the affine line through \(h(k),h(k+1)\) at their respective
abscissae. The [replay](prime_norm_window_sampler_rotate.py)
checks the earlier knots, the zero endpoint at \(B\) and,
when \(s=\lfloor a_*\rfloor>0\), the left endpoint
\(2s+1-s(s+1)/a_*\) with value one. Later reciprocal knots follow
by convexity of \(h\) at \(j\ge(D+1)a_*/2\), which starts by
\(k\). The line decreases, so its value at \(\bar t\) bounds the
mean success from below. In the three-row modulus-eight fixed
case it is below zero at 8 by .00125426. A separate 72-digit
calculation reproduced every displayed floor.

## Five binomial sums for one three-bit count

For the fixed gate at modulus eight define \(n=A+R-1\).
At any integer \(A\), including negative scores,
\[
 [A\equiv R\bmod 2R]\equiv
 \sum_{j=0}^4 c_j\binom{n}{2R-1+jR/2}\pmod 8,\qquad
 (c_0,\ldots,c_4)=(1,4,2,4,4).
\]
To see this first take \(n\ge0\). The target is one at
\(n\equiv2R-1\bmod2R\). Its ordinary generating function is
\(x^{2R-1}/(1-x^{2R})\). Substituting \(x=z/(1+z)\) and
dividing by \(1+z\) gives the generating function for coefficients
in the basis \(\binom n k\), namely
\[
              z^{2R-1}/((1+z)^{2R}-z^{2R}).
\]
For a power of two \(R\ge2\) the valuation of an interior
coefficient at \(k\) in the denominator is
\(v_2(2R)-v_2(k)\). Only \(k=R/2,R,3R/2\) survive modulo eight.
The middle coefficient is six since
\(\binom{2R}R=2\prod_{j=1}^{R-1}(1+R/j)\), with only \(j=R/2\)
changing the product modulo four. Invert by \(1-U+U^2\) for
the nonconstant part \(U\). This gives precisely the five terms.
The difference after shifting \(n\) by \(2R\) has all binomial
coefficients zero modulo eight by forward differences at zero.
It therefore vanishes at negative integers too. The top coefficient
is four, so degree \(4R-1=16,777,215\) is necessary for an exact
universal representation in this binomial basis.

One prefix count is thus a linear combination of five coefficients
of \(\sum_{i<t}(1+z)^{A(n_{ji})+R-1}\) over the ring modulo eight.
One can multiply the factors for the active indices instead of
forming a gate at every slot. Constructing this sum cheaply is
the outstanding step. A dense 3-bit coefficient vector through
the last order takes 6 MiB per slot. Across 6.7 million positions
one pass through such vectors would move over 42 TB per row.

## Measured controls and rejection of the explicit sweep

The scalar replay checked 175,122 shift equations and 3,336 Fourier
modes. All 1,024 miniature labels agreed with independent primality
and both proof ladders, including 200 primes. There were 144 stopped
walk comparisons. Among 12,290 prefix searches, 2,168 wrapped
and 1,899 of those selected the wrong rank. An independent check
of 2,325 two-point distributions included 1,342 wrap cases.

The joint 32,767-position test used three rows, 8,269 shared
periods and 441 exceptional periods. It included weight formation
and 336,020 visits at the small upper limit 32,768 in .030315 CPU
seconds. A separate expansion of every cutoff agreed everywhere.
The five terms agreed on every prefix, 10,080 individual binomials
and 614 synthetic scores at the full orders. Dropping any term
changed at least eight full-order controls.

The M4 native pilot used 65,536 public sieve primes from
4,503,599,623,176,209 through 4,503,599,625,523,441 and synthetic
operands. The first start had 332,192,840 bits, the wheel operand
112,242,000 bits and the step used \(y=K+T-1\).
The median for all three starts from the two short shifts was
187.13379 ns per prime. Given the three reduced starts directly,
the common-step control took 118.82019 ns. All 196,608 congruences
were checked. Zero roots landed in the short windows at 52 bits.
A separate 32-bit control produced 320 clipped hits and checked
another 196,608 congruences.

The [earlier 300-line pilot](prime_norm_window_sampler_cubic.md)
on the same machine, repeated on its original 2,048-prime batch,
took 30.63086 µs per prime across the 300 distinct steps. The
factor 163.68 between medians compares the root calculations of
two different designs. The new schedule also uses more positions.

The three reductions using the same GMP tree cost 1.018899,
.404331 and 1.002448 CPU seconds, or 37,012.91 ns per prime.
Generating the public batch took another .274394 seconds.
The count beyond \(2^{32}\) through \(2^{52}\) exceeds
\(2^{52}/(52\ln2)-203280221\). Applying the sampled reduction
and shift rates to just that lower count projects 147.39 M4
CPU-years, excluding prime generation, bitmap processing and all
later stages. This is a rate extrapolation from one window.
Even one operation per sieve prime up to the actual cutoff would
exceed the whole year at any of these rates. No search speedup
is credited.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_rotate.py
rtk proxy nice -n 19 cc -O3 -std=c11 -Wall -Wextra -I/opt/homebrew/opt/gmp/include prime_norm_window_sampler_rotate.c -L/opt/homebrew/opt/gmp/lib -lgmp -o /tmp/prime-rotate-pilot
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime-rotate-pilot
~~~
