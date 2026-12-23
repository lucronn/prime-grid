# The square-step budget under Dirichlet GRH

## Protocol · 2026-12-18

Use \(a=69863443,\ D=3^a,\ X=3^{3a-1}\) and the product \(P\)
of primes from 5 through \(2^{24}\). Put \(W=3^{(a+1)/2}P\)
and \(m=8W^2\). Choose \(C=5\bmod8,\ C=1\bmod W^2/49\)
and \(C=2\bmod49\). Use every \(N=C\bmod m\) in \((X/2,X)\).
Under the same [Dirichlet GRH bound](quadratic_line_radius_strip_grh.md)
test two schedules with at most 23 replies each.

* Use 127 independent consecutive windows of 65,536 slots and
  a Selberg level \(2^{86000000}\). Also test the next larger
  dyadic width. Compare keeping the same inverse wheel density
  in both moments with the cruder universal cap of 31.
* Use four independent unwrapped progressions of lengths
  \(2^{22},2^{21},2^{20},2^{19}\), each with a fresh stride
  \(1\le b\le2^{166096600}\). Compare with three groups and
  with bounding the two density occurrences separately.
  Require a floor above one half after composite marks, sampling
  failures, the deterministic certificate and its replay. Find
  the break-even means within a millionth.
* At \(a=5,7\) use products 7 and 35 respectively. Check all
  eligible labels by direct positive-square enumeration, trial
  primality and the cubic certificate. Exhaust all legal starts
  for widths two and four and strides through two and three where
  they fit. Check the enlarged pair domain, repeated windows,
  exact XOR and odd descent. Keep the tests miniature and on
  one local thread. No production powers or model fitting.

## One wheel parameter for the whole calculation

Write \(N_i=N_0+mi,\ 0\le i<H\), with \(N_0\) the first
admissible label. Put
\[
 S=2^{23},\quad V=\varphi(m)/m,\quad
 \mu=\frac S{V\log X},\quad x=\frac{\mu}{S},\quad
 \epsilon=2^{-120},\quad R=\frac{332192810}{332192809}.
\]
Here \(\mu\) normalizes the logarithmic main term. The true
prime fraction \(\rho\) has a small separate endpoint error.
The [quotient census](quadratic_line_radius_strip_dense.md)
and [logarithm bounds](quadratic_line_radius_strip_third.md)
give
\[
 \begin{aligned}
 23600394&<\log_2 P<24678263,\\
 332192810&<\log_2 X<332192811,\\
 110730938&<\log_2(3D)<110730940,\\
 157931729&<\log_2 m<160087469,\\
 172105339&<\log_2 H<175000000 .
 \end{aligned}
\]
Use \(|H-X/(2m)|\le1\). Every label is large enough and
satisfies the hypotheses of the
[sum trace and centered check](quadratic_line_radius_strip_third.md).
The extra factor three in the modulus is allowed.

The prime divisors of \(m\) are exactly the primes through
\(Y=2^{24}\). By the
[Rosser–Schoenfeld product bounds, Theorem 8](https://doi.org/10.1215/ijm/1255631807),
the inverse \(1/V\) lies between
\(e^\gamma\log Y(1\pm1/(2\log^2Y))\), in particular below 30.
The [rational replay](quadratic_line_radius_strip_square_budget.py)
uses \(1.781<e^\gamma<1.782\). For that check, if \(H_n\)
is the harmonic sum then
\[
 \frac1{2(n+1)}<H_n-\log n-\gamma<\frac1{2n}.
\]
Sum \(\log(1+1/k)-1/(k+1)\) from \(k=n\) to infinity,
bounding its integrand \((1-t)/((k+t)(k+1))\) on \(0\le t\le1\)
by replacing \(k+t\) with the endpoints. Use \(n=256\) and
the degree-12 exponential series with tail at most \(2/13!\).
This encloses \(\mu\) between 1.07743099 and 1.08193848.
For all schedules use the wider rational interval
\[
                  1.0774\le\mu\le1.0820 .
\]

### Error terms conditional on Dirichlet GRH

The [explicit cyclotomic estimate](quadratic_line_radius_strip_grh.md)
applies to any reduced residue modulo \(q\) below, at
\(X/2\le y\le2X\). The degree is \(\varphi(q)\),
and the log discriminant divided by the degree is at most
\(\log q\). With \(q\le m2^{22}\), the single-endpoint error
in \(\pi(y;q,r)-\operatorname{Li}(y)/\varphi(q)\) has absolute
value below \(\sqrt y\log y\).
[Explicit inequality, equation (39)](https://arxiv.org/pdf/2301.13457v2#page=24)

At \(q=m\) use \(X/2,X\). The prime-count error relative
to \(X/(2\varphi(m)\log X)\) is at most
\(4m\log^2 X/\sqrt X<2^{-6000000}\), using \(\log(2X)<2^{28}\).
The denominator rounding costs even less. Since
\(\log X/\log(X/2)<R\),
\[
              (1-\epsilon)x<\rho<(1+\epsilon)Rx .
\]
For a unit residue with \(q=md,\ 1\le d<2^{22}\), the
same \(V\) applies because all prime divisors of \(d\)
already divide \(m\). Put \(B=2^{166096600}\). At an earlier
prime label \(N_h\), the \(B\) candidates \(N_h+qb\) for
\(1\le b\le B\) are in one reduced class, in
\((N_h,N_h+qB]\subset(X/2,2X)\). The error divided by \(B\)
is at most
\[
 \frac{2\sqrt{2X}\log(2X)}{B}<2^{-165}<\epsilon x.
\]
The later prime fraction is therefore at most \((1+\epsilon)Rx\)
uniformly over the earlier prime and every such \(d\).

## Offsets, false marks and coins

For a window of \(n\) consecutive indices take one independent
uniform start among \(J=H-n+1\). For an unwrapped progression
take independent uniform \(b\in[1,B]\) and \(0\le t<J\)
with \(J=H-(n-1)B\), and use indices \(t+ib\).
For both schedules \((H-J)/J<\epsilon\), since even
\(2^{22}B<2^{-6000000}(H-1)/2\). At each fixed offset and
stride the samples cover \(J\) distinct indices, giving
prime mass at least \((H/J)\rho-(H-J)/J\).

Every prime has Gaussian marker \([q^N]\Delta^5=1\bmod2\).
Any composite mark is \(p f^2\) with \(p\) prime, \(f>Y\)
and \((f,m)=1\). Use the
[small-square estimate](quadratic_line_radius_strip_dense.md)
with \(1/V<30\). For \(f\le2^{60}\), the candidate primes
occupy one reduced class modulo \(m\) over a length at most
\(m(H/f^2+1)\). The interval Brun–Titchmarsh bound and
the 48 unit classes modulo 210 give a total population
fraction at most
\[
 \frac{60(1+\epsilon)}{(172105339-120)\log 2}
       \,48\left(\frac1{Y^2}+\frac1{210Y}\right).
\]
For \(2^{60}<f<\sqrt X\) sum \(1/f^2+1/H\), giving at most
\(2^{-60}+\epsilon\). Multiply the sum of both bounds by
\(S(1+\epsilon)\) for all positions with the start restriction.
The chance of any false mark is below **\(5.749\cdot10^{-8}\)**.
Overlaps and repeats need no independent-mark assumption.

Take 175,000,128 random bits per start, rejecting the trial
on an incomplete final multiple of \(J\). Take exactly
166,096,600 additional random bits per stride for \(b-1\).
The probability of rejection is below \(2^{-104}\) across
either entire plan. Use a common debit
\(\eta=10^{-7}+2^{-104}\) for false marks and rejection.
All descent queries reuse the originally charged positions.

## Fixed step with 127 windows

For distinct offsets in a width-\(n\) window, each prime
above \(Y\) has two forbidden residues since \(n<Y\).
Use the [two-root Selberg bound](quadratic_line_radius_strip_dense.md)
at \(z=2^{86000000}\). The endpoint term
\(z^2(1+\log z)^2/J<\epsilon\). The ordered pair prime probability
is at most
\[
 c=\frac{2}{(V\log z)^2}+\epsilon
   \le 2x^2\left(\frac{332192811}{86000000}\right)^2+\epsilon .
\]
If a window contains \(K\) primes, its odd indicator is
at least \(K-K(K-1)\). Consequently its odd probability is
at least
\[
 g=n((1-\epsilon)x-\epsilon)-n(n-1)
       \left[2x^2(332192811/86000000)^2+\epsilon\right].
\]
The true probability is below \(n(1+\epsilon)^2Rx<1/2\)
for both widths checked. Independent starts give independent
window parities on this fixed population. At \(n=65536\)
use successive groups of 64, 32, 16, 8, 4, 2 and 1 windows.
An odd reply permits halving the window list and then the
remaining interval. The product of the dyadic miss probabilities
gives the lower certificate with \(L=S/n\),
\[
            1-\frac{1-(1-2g)^L}{2gL}-\eta .
\]
It increases with \(g\) in the indicated range. At this width
\(g\) increases for \(1\le\mu\le1.1\) by direct differentiation.
Thus the common lower endpoint suffices. Keeping only
\(1/V<31\) in the pair penalty would lose the half-odds result.

The next width, 131,072 with 63 starts, fails. In fact for
any larger dyadic width in this same arrangement there are
at most 63 starts. Even maximizing the displayed quadratic
over \(x\) gives
\(g\le n/(4(n-1)\cdot29)\), since
\(2(332192811/86000000)^2>29\).
Even the probability of at least one odd window under the
best such lower parameter is below half. This limit applies
to the stated certificate.

## Four fresh multiples of the square step

At \(n_j=S/2^j,\ j=1,\ldots,4\), draw a new start and
stride. For \(i<k\), map \((t,b)\) injectively to
\((h,b)=(t+ib,b)\). Enlarge to all \(H B\) pairs.
There are \(H\rho\) prime earlier labels. For each use the
uniform later prime bound with \(d=k-i\). Thus the ordered
pair probability is at most \((H/J)\rho(1+\epsilon)Rx\).
Together with the first moment and the positive bracket
in the next display this yields the row lower bound
\[
 g_j=n_j\left[(1-\epsilon)x\{1-(n_j-1)(1+\epsilon)Rx\}-\epsilon\right].
\]
The full certificate is \(1-\prod_j(1-g_j)-\eta\).
The same \(x\) occurs in every row. Using opposite endpoints
for the two occurrences within each row loses the result.

For a joint minimization write \(1-g_j=T-A\mu+C\mu^2\),
with \(T=1+n_j\epsilon,\ A=n_j(1-\epsilon)/S,\)
\(C=n_j(n_j-1)(1-\epsilon^2)R/S^2\).
The log miss has positive second derivative, with numerator
\[
          2CT-A^2+2C\mu(A-C\mu)>0
\]
on \([1,1.1]\). The replay verifies \(2C>A^2\),
\(A>1.1C\) and a negative sum of first derivatives of the
log misses at 1.1. Their sum is therefore decreasing
throughout the range. The worst joint floor is again at
the common lower endpoint, even though the first row
individually decreases near that point.

Each answer for one progression starting at \(N_t\) is
\[
  [q^{N_t+(n-1)mb}]\Delta(q)^5 G_n(q^{mb}),\qquad
              G_n(z)=\sum_{k=0}^{n-1}z^k .
\]
Bisection preserves that form. In the fixed plan, equal-width
windows at starts \(t_i\) instead use
\([q^{N_{H-1}}]\Delta(q)^5 G_n(q^m)\sum_i q^{m(H-n-t_i)}\).
In either plan a hit in group \(j\) takes at most \(23-j\)
more replies. Odd descent selects a marked label even when
repeated positions cancel at an earlier stage.

## Results and budget

The [exact checks](quadratic_line_radius_strip_square_budget.py)
use rational arithmetic. The following floors are rounded down.
Each sufficient mean is the first passing point on a millionth
grid for the corresponding common-parameter certificate.

| Schedule | Charged floor | Sufficient \(\mu\) | Control | Control floor |
| --- | ---: | ---: | --- | ---: |
| 127 fixed windows | .502434389791 | 1.064283 | Loose inverse cap 31 | .492410778151 |
| Four random multiples | .500230304995 | 1.075586 | Opposite wheel endpoints | .499159030551 |

The next fixed width gives .383693737434 at the lower endpoint.
The first three random multiples give .466739885814 there.
The two successful certificates apply separately to the same
population. Their gains are not multiplied.

| Plan | Planned slots | Random bytes | Replies | Maximum interval visits |
| --- | ---: | ---: | ---: | ---: |
| Fixed | 8,323,072 | 2,778,127,032 | 23 | 143 |
| Multiples | 7,864,320 | 170,548,364 | 23 | 23 |

The fixed plan visits at most \(127+16\) individual intervals,
including lists read during descent. Either can require
\(2^{23}-1\) raw visits if expanded again during descent.
Use the [cubic sum ladder and cheaper independent replay](quadratic_line_radius_strip_third.md)
with the terminal centered integer check. Two paths take
90.23–101.97 modeled T4-days at 6.6899224 ms per square
and one to two square times per product, assuming fused linear
work. Allow 75 days for generation, wheel, endpoint construction,
decoding, gap arithmetic, retries and validation, plus 1 ms per
planned slot. The remaining seconds per answer and per interval
are two ways of allocating the same budget.

| Product / square | Fixed per answer | Fixed per interval | Multiples per answer or interval |
| ---: | ---: | ---: | ---: |
| 1 | 750,082 | 120,642 | 750,102 |
| 1.5 | 716,148 | 115,184 | 716,168 |
| 2 | 705,987 | 113,550 | 706,007 |

Independent direct uniform draws need 5,373,882–5,396,826
tests at half odds under the GRH bounds, corresponding to
664,219–747,038 T4-years at the same modeled rates and one
independent final replay. No learned ranking or inference is
used. Timing the actual interval coefficient remains open.

The [older disk construction](quadratic_line_radius_strip_square_line.md)
would have over \(W/30>2^{78965858}\) low seeds, since the
unit norm count is \(W\prod_{p\mid W}(1-\chi_{-1}(p)/p)\).
Here \(78965863<\log_2W<80043733\). Its determinant
\(32W^3<2^{240131204}\) no longer gives the old one-line
spacing guarantee across the whole disk of radius \(\sqrt X\).
The random-multiple evaluator must additionally enforce the
stride \(b\) within the fixed progression. An interval
algorithm must account for these costs and both endpoints.

## Miniature controls

The two complete small populations gave 36 labels, six primes
and one composite marker. Direct positive-square parity marked
all six primes. The deterministic criterion matched trial
primality. All 1,352 ordered pairs of windows satisfied the
independent-start XOR law. Seven fitting progression domains
gave 256 draws, with successful descent on all 72 odd prime
counts. The enlarged pair bound was strict in two domains.
Replacing the step by one changed 43 prime parities. These
controls test arithmetic and sampling, without estimating the
target density.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_square_budget.py
~~~

One M4 replay used .10 user and .01 system seconds, .12 wall
seconds and 20,774,912 bytes peak RSS. No target powers,
accelerator time or cloud charges.
