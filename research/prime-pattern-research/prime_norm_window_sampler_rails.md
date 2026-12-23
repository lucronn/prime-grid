# Two attempts from affine rows

A unit step with one wide random intercept needs **27,588,993
random bytes** for the 12,582,912-position design. The earlier
[cubic schedule](prime_norm_window_sampler_meter.md) used
131,578,862 bytes. A second wide word for a common random step
permits 96 rows and 95 displacements. In both cases use the
first mark of each of the first two occupied rows.

The bounds below assume Dirichlet GRH, the same proof calendar
and the same hypothetical price for obtaining the screening
bits as in the cubic schedule. No implementation has met this
price. The [replay](prime_norm_window_sampler_rails.py) uses
interval arithmetic and synthetic Boolean observations.

| Step | Rows × width | Positions | Random bytes | Group modulus | Cap | Cached floor | Modular floor |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Unit | 768 × 16,384 | 12,582,912 | 27,588,993 | 16 | 7 | .50363699 | .50066653 |
| Shared | 96 × 131,072 | 12,582,912 | 54,776,505 | 32 | 8 | .50345337 | .50153422 |
| Shared | 192 × 65,536 | 12,582,912 | 54,803,289 | 16 | 7 | .50906394 | .50469061 |
| Shared | 174 × 65,536 | 11,403,264 | 54,798,267 | 32 | 8 | .50142906 | .50055462 |

## Sampling law

Use the [same wheel and origin](prime_norm_window_sampler_origin.md).
Write \(K=2^{219000000}, H=332192840, W=2^{20}\),
\(m=8\cdot3^{69863450}\prod_{5\le p\le W} p\) over primes.
Take the first \(o\ge8\cdot3^{209590327}\) that is five modulo
eight, two modulo seven and one modulo \(m/56\).
For rows \(0\le s<B\), columns \(0\le i<w\), let \(N=Bw\le2^{24}\).
The labels are \(o+m t_{si}\) with either
\[
 t_{si}=x_s+2sK+i \qquad\text{or}\qquad
 t_{si}=x_s+(sw+i)y .
\]
In the second case draw one uniform \(y\in[K,2K)\) for the
whole population. All \(x_s\) lie in \([0,K)\). Either law
is strictly increasing, including row boundaries. In the
second case a step of at least \(K\) exceeds any possible
decrease of the intercept. Even \(m2^{26}K<2^{H-30}\), so
the earlier digit bounds, deterministic primary proof and
independent replay apply. Use zero prior exclusions.

Take a uniform \(x_0\) and, for every transition, draw a fresh
uniform integer \(q\in[2^{1023},2^{1024})\) by setting the
top bit of a 1024-bit word. Independently draw a 1152-bit
word reduced modulo \(q\) for \(u\), and 56 bits for \(v\).
Each step costs 279 bytes. Use the [rational shift](prime_norm_window_sampler_rotate.md)
\[
 x'=(x+\lfloor Ku/q\rfloor+v)\bmod K,\quad
 q(x'-x)=(u-q\,\mathrm{wrap})K+qv-(Ku\bmod q).
\]
Here the modulus is always \(K\). Composite denominators
are allowed. Couple to uniform \(u\) given \(q\) at cost
at most \(2^{-128}\) per step. The ideal walk preserves the
uniform law.

For a nonzero centered frequency \(k\) the same rounding and
jitter estimate bounds its multiplier by
\(\Pr(q\mid k)+\pi/2^{56}\). For \(\sigma=.91\),
\[
 \Pr(q\mid k)\le 2^{1+1024(\sigma-1)}
                \prod_{p\mid k}(1-p^{-\sigma})^{-1}.
\]
Indeed each eligible divisor contributes at least
\(2^{-1024\sigma}\) to the sum of inverse powers of divisors.
For \(Y=2^{27}, a=\log Y\), bound the log of the product by
\[
 \frac{Y^{1-\sigma}}{\sigma}
 \left[1+\log\!\left(e^\gamma(a+1/(2a))\right)\right]
 +\frac{219000000}{27(Y^\sigma-1)}.
\]
For small primes use \(1/(p^\sigma-1)\le
Y^{1-\sigma}/(\sigma(p-1))\), then bound the sum of
\(1/(p-1)\) by the log of the reciprocal Mertens product
plus \(\sum_{n\ge2}1/(n(n-1))=1\). The [product
estimate](quadratic_line_radius_strip_square_budget.md)
applies at \(Y\). At most \(219000000/27\) larger primes
divide \(|k|<K\). This gives resonance below \(2\cdot10^{-16}\)
and a centered walk norm \(\lambda<2.5\cdot10^{-16}\).

## First mark in an occupied row

Mark every site surviving through \(2^h\) at \(h=70000000\).
With \(V_-=.04049846092781,\ V_+=.04049846092782\), use
the [fixed-step GRH supply](prime_norm_window_sampler_rotate.md)
and [finite sieve](prime_norm_window_sampler_mix.md). Each
site has prime probability between \(p\) and \(p_+\) and
mark probability at most \(r\), even at fixed \(y\), where
\[
 p=\frac1{V_+H\ln2}-2^{-180},\qquad
 p_+=\frac1{V_-(H-34)\ln2}+2^{-180},
\]
\[
 r=\frac{(1+E^+_j)e^{-\gamma}}
 {V_-(h\ln2-1/(2h\ln2))}+2^{-800},\qquad
 j=\lfloor1024\cdot218999000/h\rfloor .
\]
The numerical values are about \(1.07237271\cdot10^{-7}\),
\(1.07237282\cdot10^{-7}\), \(3.32561320\cdot10^{-7}\).

First compare to independent uniform intercepts while retaining
the common \(y\). A row sends a prime, a marked composite or
nothing according to its first mark. Stop after success, two
failed attempts or exhaustion. Let \(g=wp,\ u_*=wr,\ f=u_*-g\).
At each fixed \(y\), the chance of sending a composite is at
most \(f\) by a union bound. The chance of sending a prime
is at least \(g-C_s(y)\), where
\[
 C_s(y)=\sum_{j<i}\Pr(i\text{ prime},j\text{ marked}\mid y)
\]
within row \(s\). This counts any prime preempted by an
earlier mark.

Replace the rows **from the front** by independent symbols of
probabilities \(g,f,1-u_*\). The already replaced prefix
reaches row \(s\) with probability
\[
 d_s=(1-u_*)^s+s f(1-u_*)^{s-1}.
\]
This weight is independent of \(y\). Given a live prefix,
the suffix success value is highest after a prime, next after
an empty symbol and lowest after a failure. Therefore the
increase on replacing that row is at most \(d_s C_s(y)\).
Average over \(y\) after the comparison. For a uniform upper
bound \(P_M\) on the unconditional prime and earlier mark
probability, success is at least
\[
 \left(g-\binom w2 P_M\right)\sum_{s=0}^{B-1}d_s .
\]
This avoids assumptions on the conditional ordering of marks.

## Two-site bounds

For a shared random step, freeze \(x_s+(sw+i)y\). There are
at most \(NK\) fibers, each an interval of slopes. Another
label in that row has step \(m(j-i)\), whose prime support
is in the wheel since \(w<W\). The additive interval error
in the finite sieve, averaged over all fibers and divided
by the probability of the first event, is bounded by
\(2^{218999000+90+24+24}/K<2^{-800}\). Both a prime and a
mark have probability above \(2^{-24}\). Thus take
\(P_M=p_+ r,\ M_M=r^2\), with \(M_M\) bounding two marks.

For a unit step apply the [two-residue frequency
estimate](prime_norm_prefix_message.md) to the uniform
intercept of one row. Set \(L=109499900\). At primes in
\((W,2^h]\) both events forbid two distinct intercept
residues, since \(0<|i-j|<W\). For a prime and a mark
also forbid the prime site's residue through \(2^L\).
If \(\nu_p\) is the number forbidden, form \(G\) by summing
\(\prod_{p\mid d}\nu_p/(p-\nu_p)\) over squarefree supported
\(d\le2^L\). The probability is bounded above by
\((1+\epsilon)/G\) with
\(\epsilon=(1+2L\ln2)2^{2L}/K<2^{-170}\).

Lower bound \(G\) with harmonic weights \(1/(ab)\), \(ab\le2^L\),
\(b\le2^h\), imposing \(a\le2^h\) also for two marks. Stripping
wheel factors from \(a,b\) can increase the sum by a factor
of at most \(V_-^{-2}\) when restoring all their preimages.
For each remaining radical the local sum over positive combined
exponent is at most \((1-1/p)^{-2}-1\le2/(p-2)\) for two
residues, or \(1/(p-1)\) for one. The unrestricted harmonic
sum dominates the corresponding integral by rounding both
variables down. The two log areas therefore give
\[
 P_M\le\frac{1+\epsilon}{(V_-\ln2)^2(hL-h^2/2)},\qquad
 M_M\le\frac{1+\epsilon}{(V_-\ln2)^2(h^2-(2h-L)^2/2)} .
\]
The replay uses \(2.43343\cdot10^{-13}\) and
\(2.86149\cdot10^{-13}\) as rounded-up equivalents here.

## Counting and movement errors

With cached marks scan the rows directly. For modular access
divide the rows into three equal consecutive groups. Test for
a nonzero interval count modulo \(R\), bisect to the first
mark, skip the rest of that row and repeat. If every group has
fewer than \(R\) marks, all answers agree with the exact scan.
At most two empty groups and two searches of at most 23 replies
cost 48 binary replies in total.

For independent intercepts at fixed \(y\), each group has
occupied row count dominated by \(\mathrm{Bin}(B/3,u_*)\).
Charge three tails above cap \(A\). On at most \(A\) occupied
rows with \(R\) or more marks, balancing their counts gives
at least \(A\binom{\lfloor R/A\rfloor}2+
(R\bmod A)\lfloor R/A\rfloor\) within-row pairs. Charge
\(B\binom w2 M_M\) divided by this quantity by Markov's
inequality.

Transfer success with no group overflow to the ideal walk by
replacing transitions one at a time. At each cut a prefix
state and its suffix acceptance function are bounded between
zero and one given the corresponding intercepts. Their centered
norms are at most \(1/2\). The error costs at most \(\lambda/4\)
per active state. Cached selection has two live states.
Modular selection has at most \(3R\), tracking zero attempts,
one failed attempt or a win, and the current group count until
overflow. The group resets at deterministic boundaries. The
finite-tape coupling is charged once over all \(B-1\) steps.

## Price and dependence

Use the [stopped cost calculation](prime_norm_window_sampler_meter.md)
with all 68 bands, first occupied count modulo 16, 10 ms per
visited band and 250 µs per bit of exponent increase. The
290-day budget includes 10,800 setup seconds, 120 input
seconds, .031 seconds per position, .25 seconds per transition,
two primaries and one independent replay at the slower T4
projection and 1 ms per separate linear operation. Keep
the .002102 plus \(2^{-60}\) arithmetic and execution debit.
For 768 rows the remaining cost budget is 3,385,101.85 seconds,
expected visits below 61,718,134, mean cost below 1,909,619
seconds and standard deviation below 88,303 seconds. Cantelli
charges less than .00356884 for delay. The first occupied
counter wrap charge is below \(1.328\cdot10^{-10}\).

For a shared step the same within-row bounds apply after
averaging the slope, allowing \(2^{24}\) in place of the
earlier \(2^{16}\) line multiplicity. For early conditional
probabilities the endpoint error is at most
\(2^{200\cdot10^6+48}/K\). Late bounds use
\((1+2a\ln2)2^{2a+24}/K<2^{-180}\) for exponent \(a\le h\).
For total price \(Z\), the conditional expectation at every
\(y\) is at most \(N\mu\), using the single-site price bound.
Apply Cantelli to \(Z-E[Z\mid y]\). At fixed \(y\), row
covariances at distance \(k\) are bounded by \(\lambda^k\)
times the product of the two row standard deviations. Sum
with \(2ab\le a^2+b^2\). Then average over \(y\) and bound
each expected conditional row variance by its unconditional
variance. This yields the same \((1+\lambda)/(1-\lambda)\)
inflation for the sum of row variance bounds as before.

For a unit step the first charge is deterministic. For
different sites with two early exponents through \(10^6\)
use [Bonferroni orders 199 and 200](prime_norm_window_sampler_occupancy.md).
There are at most two forbidden residues per prime. The
endpoint and complete-period errors together are bounded by
\(2^{200(1+10^6)}/K+22^{200}/200!<2^{-352}\).
The full-period joint probability is at most the product of
the marginal probabilities since \(1-2/p\le(1-1/p)^2\).
Hence covariance is bounded above by \(3\cdot2^{-352}\).
For any other pair of exponents \(a,b\), use the same
two-residue harmonic proof, restricting the harmonic variables
to the rectangle with log base two side lengths
\(\min(a,L/2),\min(b,L/2)\). The joint probability is at
most \(U_a U_b\) with \(U_a=36/\min(a,L/2)\). For charges
\(c_a\) let \(E=\sum_{20<a\le10^6}c_aU_a\) and
\(D=\sum_{a>10^6}c_aU_a\). Use \(2ED+D^2+2^{-150}\) for
the cross-site cost covariance. All other cost terms agree
with the stopped cost calculation.

## Why a single row needs more information

An exchangeable synthetic law reproduces exact homogeneous
pair independence at \(N=12582912\). Set \(\mu=Np\),
\(F=N(N-1)p^2\). Give the prime count \(P\) probability
\(\mu-F/2\) at two, \((F-\mu)/3\) at three, and the remaining
mass at zero. Place the primes uniformly, then mark each
nonprime independently with probability \((r-p)/(1-p)\).
The first two factorial moments give pair independence of
prime indicators and hence of the three site symbols.
Conditional on the entire mark bitmap and the counts, primes
are uniform among marks. Even choosing two marks adaptively
misses with probability \(\binom f2/\binom{f+P}2\) given
\(P>0\) and \(f\) marked composites. Summing just the misses
for \(2\le f\le39\) bounds success above by **.458621**.
Thus homogeneous two-site rates alone cannot certify the
target for one long row. This example concerns the information
in those rates. The actual arithmetic distribution may have
additional structure.

The replay checked 1,764 safe modular searches, including
731 where skipping a row mattered. It found 1,185 errors
under deliberate overflow. Among 3,125 synthetic row laws
the comparison held throughout, and omitting the preemption
charge failed 1,671 times. The walk bound passed 896 small
Fourier checks. The low-priority replay took .76 CPU seconds,
.80 wall seconds and 85,327,872 bytes peak RSS. Exploratory
checks used another .07 CPU seconds and .17 summed wall seconds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_rails.py
~~~
