# A complete bilateral theta search and the cost of triangular cancellation

## Protocol · 2026-12-20

Continue the [Euler-power calculation](prime_norm_window_fibres.md)
on the same dense band. Use a single low-priority M4 thread
offline, exact counting and tiny pilot labels. No production
labels, predictive holdouts, GPU or cloud. Test two ways to
use the quartic recurrence before expanding either series.

* Take a geometric mask through \(E^3 H=E^{20}+q^2H^4\).
  Verify every child and its finite endpoints, both with
  full marks and with a finite valuation cutoff. Test the
  first 16,384 coefficients and dyadic spacings through
  256, including a non-power-of-two odd part. Try wrong
  stride, wrong cutoff and a missing endpoint. Count
  actual surviving bits after combining translated
  triangular equations. Also test dyadic dilations.
* At the top label of a block try the special indices
  \(k=2^{r-1800}W(2j+1),\ 0\le j<2^{256}\).
  Seek more than \(2^{220}\) **prime-valued** marks
  with probability above .03 under GRH on exact input.
  Price the sparse list after any \(2^{67}\) translated
  or dyadically dilated triangular rows. Use the
  agent's conic sieve for simultaneous intersections.
  For cutoffs 25 through 30 include the annulus debit
  on prime labels only, sieving their representations
  through 4,096. Test the optimistic success ceiling
  of stopping when the list is unaffordable. Check
  the exceptional coincident conic and a nonsingular
  dilation giving more than two hits on small examples.
* As a constructive alternative make shifted arguments
  the candidates themselves. Set \(n=2^{18}\),
  \(Q=2^{r-1417-18+7}W,\ m=Q(n-1)\) and use a fresh
  base label sampled across the entire shortened wheel
  band. Raise it by \(12m(m+1)\), then subtract
  \(12k(k+1)\) with \(k=Q(2j+1)\) for all integers \(j\).
  Require the physical clip itself to select exactly
  \(n\) good-size arguments. Try one unrestricted
  bilateral product for every child. Check both signs,
  all residue children, the first exterior terms and
  the complete theta product on toy bands. Reject on
  an endpoint, coefficient or proof mismatch.
* Target a combined pair charge below 32.4 times the
  squared mean lower bound, and net .50 within 110
  exact questions after all prior charges and the
  revised certificate. Test the adjacent lower block
  count. Include the number of shifted labels, first
  moment, proof digit cap, sieve work, and timing
  limits. Compare a literal scan to the annual price.
  Eliminate the expanded sums before assigning any
  improvement to direct search.

### Additional check before the parent replay

The new bilateral mask has a common dyadic spacing
\(S=2^{r-1428}=4^{83047488}\) after its smallest exponent
is removed. Project to that class before expanding.
Test the exact inverse multiplier proposed by the
prime-researcher for all four-power sections through
256, including a wrong-residue control. Check whether
a rational filter with at most \(2^{67}\) explicit
terms can reproduce the required finite prefix even
when the denominator has arbitrary degree. Use the
sharper \(2^{18}X\) height and compare both pair
roundings 32.4 and 32.18.

### Tightening after the first complete parent run

The rounded pair bounds both took 91 blocks. The
32.18 schedule just missed .50 at 90. For all primes
above 1,024 the first moment of the singular multiplier
and the square-cofactor sum used every integer in their
tails. Keep only the two reduced classes modulo six.
Test a 32.06 price and the two adjacent block counts
without modifying the draw. Apply the same improvement
to the original triangular-row obstruction. Test the
three deleted Euler residue classes directly on the
toy products.

## Result

A new search uses **one complete bilateral theta product
per question**, including every child during recovery.
At 90 independent blocks of 262,144 positions, at most
107 questions give a net floor of **.500481150258**
under Dirichlet GRH and timely answers. Each series has
three explicit residue classes deleted from the Euler
denominator. Its unconstrained integer support supplies
the exact clip. The modeled allowance for all remaining
work is 19,770,405 seconds. No evaluation at that price
has been established.

For the earlier geometric blocks the triangular recurrence
can force more than \(2^{220}\) actual prime contributions
in one row. Even after \(2^{67}\) translated or dyadically
dilated cancellations a literal list can exceed the annual
price. The new product avoids forming that list. A sparse
rational filter for its projected tail still needs more
than \(2^{41524576}\) explicit terms in total.

## What the geometric recurrence computes

Work over the binary field. Use the [previous notation](prime_norm_window_fibres.md)
\(r=166096404,\ X=2^{2r},\ D=2^{r-175},\ g=r+172\),
\(W=\prod_{5\le p\le1024}p,\ \ell=1417,\ B=W/\varphi(W)\).
Write \(E=\prod_{i\ge1}(1+q^i)\), \(T_k=k(k+1)/2\),
\(P(u)=u(3u+1)/2\). Then
\[
 E^3=\sum_{k\ge0}q^{T_k},\qquad
 H=\frac{E(q^6)^3}{E(q)},\qquad
 H_J=\sum_{j<J,\ j\ge0}q^{2(4^j-1)/3}E^{1+16\cdot4^j}.
\]
Here \(H[h]\) is \(r_2(24h+17)/8\bmod2\), a binary mark
on every prime in this class. Use \(J=\infty\) for \(H\).

For \(M_L=\sum_{i<n}q^{Li}\) with \(4\mid L\),
\[
 E^3 M_L H_J = (M_{L/4}E^5)^4 +
                   q^2(M_{L/4}H_{J-1})^4 .
\]
The actual \(h_i=(N_i-17)/24\) on a geometric block has
\(3h_i+2=(N_i-1)/8\) of valuation \(r-178\).
For the full series, 83,048,113 successive divisions
\(h\mapsto(h-2)/4\) are integral along this branch.
The inhomogeneous term vanishes on every such step.
The finite version stops when \(H_0=0\).
Each step gives a smaller answer for the triangular
**convolution**. To read \(M_LH_J\) itself at the top
address \(h_{n-1}\), move all \(k>0\) terms to the
other side. For a fixed \(k\) the remaining positions
start at \(\max(0,\lceil(T_k-h_0)/L\rceil)\) and stop at
\(n-1\), including equality. This is where the auxiliary
terms enter.

## Using the shifted labels as the search

Take \(n=2^{18},\ a=r-1428,\ Q=2^aW,\ m=Q(n-1)\).
Put \(A=W2^{g-\ell}\). Independently in each block choose
\(x=c+Wy\) uniformly over \(0\le x<A\) with
\((N_0,W)=1\), where
\[
 N_0=X+D(3+6x)+1,\quad N_*=N_0+12m(m+1),\quad
 N(j)=N_*-12k(k+1),\quad k=Q(2j+1).
\]
Here \(N_0\) denotes the sampled base, not the position
at \(j=0\). Use no prior exclusions.

Write \(\theta=W/2^\ell>.957\), so \(Q=\theta 2^{r-11}\).
For \(-n/2\le j<n/2\) one has \(|k|\le m\) and
\(N(j)\ge N_0>X\). The least outside value of \(k(k+1)\)
is at \(k=-Q(n+1)\). Its extra cost from the endpoint is
\(24nQ(2Q-1)>42nQ^2>2X>N_0\). Also
\(N_*<(2+12\cdot2^{14})X<2^{18}X\).
Thus the eligible labels have 100,000,000 through
100,000,005 decimal digits. The remaining labels are
negative. All in-band labels are 17 modulo 24 and
have the same residue modulo \(W\) as the sampled base.
For \(j\ne j'\) their difference has valuation
\(a+3+\nu_2(j-j')<r-175\). Hence the bands of different
positions are disjoint even as \(x\) varies. A repeated
draw at the same position is allowed and charged.

### A complete product for every child

Put \(h_*=(N_*-17)/24\). For the class \(j=b\bmod2^d\),
take \(P_*=2^{d+1}Q\) and choose \(k_0=Q(2b+1)\bmod P_*\)
in \([-P_*/2,P_*/2)\). Set \(V=P_*^2\) and
\(u=P_*(P_*+2k_0+1)/2\). Then
\(0<u<V,\ u\ne V/2\). The Jacobi triple product gives
\[
 \Theta_{b,d}=\sum_{t\in\mathbb Z}q^{T_{k_0+P_*t}}
   = q^{T_{k_0}}\prod_{\substack{i>0\\i=0,\pm u\bmod V}}(1+q^i).
\]
Indeed the extra exponent is \(Vt(t-1)/2+ut\).
The answer is exactly
\[
 [q^{h_*}]\Theta_{b,d}H
  =[q^{h_*-T_{k_0}}]\,
 \frac{E(q^6)^3}
 {\prod_{i>0,\ i\not\equiv0,\pm u\bmod V}(1+q^i)} .
\]
At the root \(k_0=-Q,\ V=4Q^2,\ u=Q\). Both signs are
essential. Each child fixes the next least significant
bit of \(j\bmod n\). Convert the selected rank to its
signed representative before constructing the candidate.
There is no extra truncation of the bilateral sum.
An equivalent ternary norm is
\(N_*+3=x_1^2+x_2^2+3(2k+1)^2\) with the same class of
\(k\) and the [canonical square signs](prime_norm_window_gaussian_lifts.md).

### Supply, pair bound and recovery

Write \(\rho_*=(1-2^{-80})3/((2r+18)\log2)\).
For each fixed \(j\), every prime in the shifted band
passes the wheel. Use the [two GRH endpoints](quadratic_line_radius_strip_grh.md)
for the reduced class modulo \(6D\) over length \(6DA\).
Both endpoints are in \([X,2^{18}X]\), and the combined
error divided by \(A\) is below \(2^{-130}\).
Each position has more than \(2^{166096549}\) genuine
prime choices since \(A\rho_*>2^{g-27}\). The mean
prime count in one block is at least \(z=nB\rho_*\).

The [ordinary composite argument](prime_norm_window_fibres.md)
still needs \(N(j)=p f^2,\ f>1,\ (f,6W)=1\).
Use GRH for \(f\le2^{60}\), with the endpoint error
above divided by \(f\). For larger \(f\), sum
\(1/f^2+1/A\) through \(2^{r+9}\) before conditioning.
The resulting false mean is below .00013 times \(z\).

For ordered distinct positions set \(d=j-j'\) and
\(s=j+j'+1\). Their difference is
\(-24Qd(2Qs+1)\). Define
\[
 g_1(v)=\prod_{\substack{p>1024\\p\mid v}}\frac{p}{p-1},
 \qquad
 L_0=\frac{2}{1024^2}+\frac{1}{3\cdot1024}.
\]
Every six integers above 1,024 contain two possible
prime classes, giving \(\sum_{p>1024}1/(p(p-1))\le L_0\)
by summing the first pair and integrating the rest.

For a fixed admissible \(c\), apply the
[additive large sieve derivation](prime_norm_window_fibres.md)
to \(2^{g-\ell}\) possible \(y\) values, with
\(Z=2^{\lfloor(g-\ell)/2\rfloor-200}\). For a prime pair
or an ordered prime and false pair with \(f\le2^{100}\)
the bound in units of \((B\rho_*)^2\) is
\[
 \frac{18(1+2^{-190})}{(\rho_*\log Z)^2}\,
            g_1(d(2Qs+1))\, g_1(f)/f^2 .
\]
Use \(f=1\) for a prime pair. If an off-wheel prime
divides both the gap and \(f\), the pair is impossible.
The total cofactor multiplier is at most
\(\exp((1+1/1024)L_0)\). The large-\(f\) remainder is
at most \(B(2^{-100}+2^{-160})\) before normalization,
averaging over both \(c\) and \(y\).

To average \(G_1=g_1(d(2Qs+1))\), take \(t=40\log2\),
\(v=\log(1.782(t+.5/t)/(3B))\) and
\(\eta=(r+8)/(40(2^{40}-1))\). By the
[Rosser–Schoenfeld upper product](https://doi.org/10.1215/ijm/1255631807)
and counting prime factors above \(2^{40}\),
\(\log G_1\le v+\eta<\log4\). The count uses
\(|2Qs+1|<2^{r+8}\) and \(|d|<2^{18}\). For \(p>1024\)
the chance of \(p\mid d\) is at most \(1/p\).
For \(p\mid 2Qs+1\) fix \(j\) and use
\((n/p+1)/(n-1)\). Consequently
\[
 {\mathbb E}\log G_1
 \le 2L_0+(L_0+v)/(n-1)+\eta < .000663911.
\]
On \(0\le u\le\log4\) the exponential lies below its
endpoint chord \(1+3u/\log4\). This gives a combined
factor below **32.057119** for the two ordered pair
charges. Using every integer above 1,024 in the tails
gave 32.167950. Keeping only the two admissible residues
saves one block in this certificate.

As in the [geometric decoder](prime_norm_window_fibres.md),
an odd block has success probability contribution at
least \(G_0=z-32.06z^2\), and bad contribution at most
\(B_0=.00013z\), both unconditional on the parity.
The first odd block is followed down its odd child at
each step. Try the last block without asking for its
parent bit. With \(q_0=G_0+B_0\) the net credit is
\[
 G_0\frac{1-(1-q_0)^b}{q_0}-.002002-2^{-260}-2^{-78}.
\]
At 89 and 90 blocks this gives .496607441429 and
.500481150258. With 32.18 the values are .499401003659
at 90 and .503241195862 at 91.
The 32.4 control gives .497414707896 at 90 and
.501248258958 at 91. No independence of labels within
a block enters the bound.

### Proof and annual model

Every \(N(j)\) is one modulo \(D'=2^{a+3}\) since
\(m-k\) is a multiple of \(2Q\). The [two Euler tests](prime_norm_window_affine.md)
at bases 3 and 6 apply even with extra factors of two
in \(N(j)-1\). Either pass forces all prime factors to
be one modulo \(D'\). In a composite split
\((1+D'x_1)(1+D'x_2)\) one must have
\(x_1x_2<2^{2868}\) and \(x_1+x_2\le2^{2868}<D'\).
Thus quotient and remainder give the product and sum,
resolved by a discriminant of at most 5,736 bits.

For fixed \(j\), write the proof exponent as
\(D(C_j+3x)+R_j,\ 0\le R_j<D\). The remainder is a
multiple of \(D'/2\) with at most 1,251 set bits. The
quotient has fewer than \(2^{g+20}\) possible nonnegative
values. On uniform raw \(x<2^g\) its low \(g\) bits are
uniform. Conditioning on the permitted band costs at
most \(2B\) in probability. Hoeffding with excess
\(2^{17}\) and a union bound over 110 blocks give
risk below \(2^{-260}\). Removing the leading bit
leaves a cap of \(g/2+2^{17}+1270=83180630\) small
products. Each proof uses at most 332,192,824 squares.

Use at most 512 draws of \(\ell\) bits for \(c\) and
\(g-\ell\) bits for \(y\), with total failure debit
\(2^{-78}\) as before. The 90-block cap is 1,876,732,470
random bytes. Charge 365.25 days, 75 reserve days, 4,700
seconds per block for setup and inputs including rejections,
.0010003 seconds per raw position and one CPU handoff
second. Each T4 square costs .0066899224 seconds in
the model. The primary and independent replay use two
and three .001-second linear actions per small product
respectively and one T4 handoff second each. This gives
2,388,706.474397 and 2,471,887.104397 seconds. At
23,592,960 raw positions and 107 questions the remaining
19,770,405 seconds must cover all acquisition, decoding,
additional setup, rejections and transfers. This allows
184,770 seconds per question averaged over the worst
path. These are projections.

## Which arithmetic still fails

### Actual nonzero terms in the original triangular expansion

Here use the **earlier geometric** schedule with
\(w=17\) at \(J=25\) and 18 at \(J=26,\ldots,30,\infty\).
Take its highest position \(N_{\rm top}=24h+17\). Put
\(M=2^{256},\ V_0=2^{r-1800}W\), and consider just
\[
 k=V_0(2j+1),\quad 0\le j<M,\qquad
 P_j=N_{\rm top}-12k(k+1).
\]
These \(k<2^{r-126}\) give \(X<P_j<2X\), still 17
modulo 24 and in the same wheel classes. In fact
\(\nu_2(P_j-1)=r-1798\). They occupy only a tiny
part of the first triangular row.

For each \(j\) the top position ranges over the last
\(WU\) consecutive raw x values, conditioned on the
wheel, \(U=2^{g-w-\ell}\). The GRH endpoint argument
gives prime probability at least \(\mu=B\rho\) with
the original \(\rho=(1-2^{-80})3/\log(2X)\), since
\(WU>2^{r+171-w}\). For distinct \(j,j'\) the off-wheel
gap factor is bounded by
\(g_1(j-j')g_1(2V_0(j+j'+1)+1)\).
Bound this product by the average of the two squares.
For either argument and \(j\) fixed, divisibility by
a squarefree off-wheel \(d\) costs at most \(1/d+1/M\)
averaged over **all** \(j'\), deleting the diagonal
first. Each factor in the expansion of \(g_1^2\) has
increment at most \(3/p\). The average off-diagonal sum
divided by \(M^2\) therefore costs at most
\[
 \exp(3L_0)+(1+(r+1)\log2)^3/M .
\]
For the remainder use
\(\sum_{d\le 2^{r+1}}\mu_{\rm Mob}(d)^2 3^{\omega(d)}/d
\le(1+(r+1)\log2)^3\), counting ordered factorizations
into three parts. The arguments are nonzero and below
this limit. The large sieve with \(U\) replacing
\(2^{g-\ell}\) gives an off-diagonal second moment at
most \(32.032091(M\mu)^2\).

For finite \(J\) discard a prime only if its unique
positive representation has even coordinate divisible
by \(4\cdot2^J\). Use the [annulus bound](prime_norm_window_fibres.md)
on the shifted single-slot interval, still of length
\(6DWU\). The norm class is now
\(1+D-12k(k+1)\bmod 2D\), still one modulo 16,
so the same horizontal class count holds. Only omitted
**primes** matter here. Sieve the representations by
all 562 primes from 5 through 4,096, using upper
Bonferroni through order 14. With
\(u_p=(2p-1)/p^2\) at split primes and \(1/p^2\) at
inert primes, the main factor is at most
\[
 \prod(1-u_p)+(\sum u_p)^{15}/15! < .192720923341 .
\]
The error weight \(\sum_{i\le14}2^i\binom{562}i<2^{106}\).
After factoring out \(B2^{-J}\), the per-unit error is
below \(2^{w+3-171}\) by the horizontal rounding
\(4(2^r/(4\cdot2^J)+1)\) and the earlier vertical
bound. Thus omitted prime probability is below
\(.201817 B2^{-J}\). This extra sieve is only in the proof
of the bound, with no extra exclusions in the sampler.

Let \(Y\) count the remaining prime taps. Lower-bound
\({\mathbb E}Y\) by subtracting the omission and
upper-bound \({\mathbb E}Y^2\) by the full prime pair
count plus \(M\). Cauchy gives
\[
 \Pr(Y>2^{220})\ge
 \frac{(1-.201817\,2^{-J}/\rho-2^{-36}/\mu)^2}
 {32.032091+1/(M\mu^2)} .
\]
All the numerators before squaring are positive on
the stated range. The resulting probabilities exceed
.009039 at 25 layers, .018457 at 26, .024413 at 27,
.030307 at 30 and .031201 at infinite depth.

### Adaptive cancellation and the essential exception

Suppose a second row has taps \(h'-cT_l\) with dyadic
integer \(c\ge1\). An intersection with the special
indices forces
\[
 (2k+1)^2-c(2l+1)^2=C,\quad C=8(h-h')+1-c.
\]
For \(C\ne0\), at any prime \(p\nmid c C\,2W\) at
most \((p+3)/2\) residues of \(j\) are possible.
The first coordinate is affine and invertible modulo
\(p\). The quadratic character sum for \(x^2-C\)
is minus one, by counting \((x-y)(x+y)=C\). Allowing
two zero roots yields the claimed bound for either
character of \(c\).

Use primes in \((2^{127},2^{128})\). The
[Rosser–Schoenfeld bounds](https://doi.org/10.1215/ijm/1255631807)
\(\pi(y)>y/\log y\) and
\(\pi(y)<(1+1.5/\log y)y/\log y\) give more than
\(2^{120}\) usable primes even after deleting \(2^{26}\).
That covers all divisors of a nonzero \(C\) for rows
of physical size \(0\le h',c\le2^{332192850}\).
Each prime contributes at least \((p-3)/(p+3)>1/2\)
to the [additive large sieve](prime_norm_window_mobius.md).
The number of intersections is below
\(2^{257}/(1+2^{120}/2)<2^{138}\).
For \(C=0\) the two odd square coordinates require
\(c=1,\ h'=h\) for dyadic dilations. Combine identical
rows first. With general square dilations this exception
can have many intersections.

Consequently, when the target row remains with coefficient
one, any \(2^{67}\) such other rows touch fewer than
\(2^{205}\) of its special taps. One additional point per
right-hand child and the target mask itself cost at most
\(2^{67}+2^{18}\) more. The intersection bounds hold
simultaneously even for choices depending on the data.
On the event above a literal list of remaining nonzero
prime terms exceeds \(2^{219}\) entries. At 320 GB/s
less than \(2^{67}\) one-bit entries fit in a year.

This gives a probability ceiling for a specific direct
implementation. Require it to complete the reduced list
on each requested parent in the original fixed order.
Let a list over budget end that run. A block eligible for
success before such an event has probability at most
\(z_+=2^w B(1+2^{-80})3/\log X\), using the upper
endpoint bound over the full band. If the event probability
is at least \(p_*\), this implementation succeeds with
probability at most \(z_+/(z_++p_*)\) by competing first
events on independent blocks. Equivalently use induction
with continuation probability bounded by this ratio,
starting with the final unqueried parent of success at
most \(z_+\). The ceilings are below .43848 at 25 layers,
.43338 at 26 and .31151 at full depth. This argument
prices an explicit surviving-support algorithm. It leaves
open direct computation of a parity, changing the order
using extra input information, or using the shifted primes
as the search population as above.

### A sparse inverse for the new bilateral mask

Write \(S=2^a=4^t,\ t=83047488,\ e=2(S-1)/3\).
For any child remove its minimum exponent \(T_{k_0}\)
from \(\Theta\). All remaining exponents are multiples
of \(Q\), so write the remaining series as \(M'(q^S)\).
Its constant is one. The target \(h_*-T_{k_0}\) is
congruent to \(e\bmod S\) by the candidate congruence.
Denote its quotient by \(b\), with \(b\ge X/(32S)\).
Through degree \(b\) at most \(2^{18}\) terms of \(M'\)
enter. For \(\Lambda_{S,e}\) the operation selecting
coefficients \(Sn+e\) and indexing them by \(n\), put
\(A_S=\Lambda_{S,0}E\). The exact tail identity gives
\[
 M'\Lambda_{S,e}H=M'\Lambda_{S,e}H_t+
                 \frac{M'A_S}{E}\ H .
\]
The second term uses the zero section of \(E\), since
the tail has already supplied the residue \(e\).

Suppose polynomials \(P_0,D_0\) with constant one give
\(P_0 E=D_0 M'A_S\bmod q^{b+1}\). Test the distinct
base Euler exponents \(P(v)\) for
\(0\le v<2^{r-t-3}\). All are below \(X/(32S)\).
Apart from the constant shift on the left, a numerator
shift \(d>0\) can reach one only by a difference of
two squares \(24d\). A shift \(d\) on the right requires
\[
 (6u+1)^2-S(6v+1)^2=1-S-24Sd .
\]
The right side is nonzero and has magnitude below \(X\)
when \(d\le P(v)\). Since \(S\) is square, each such
equation factors into two integer terms and has at most
\(2\tau(|1-S-24Sd|)\) solutions. The same bound with
\(24d\) applies on the left. For \(m\ge1\),
\(\tau(m)\le2^{216}m^{1/8}\): primes at least 256
need no constant since \(b'+1\le2^{b'}\), and for
each of 54 smaller primes use
\((b'+1)2^{-b'/8}\le(1-2^{-1/8})^{-1}<16\).
Counting the required matches gives
\[
 (\operatorname{wt}P_0-1)+2^{18}\operatorname{wt}D_0
       \ge 2^{3r/4-t-220}.
\]
Thus the combined weight is at least \(2^{41524577}\).
This applies to explicit numerator and denominator
supports of arbitrary degree matching the full prefix.
Joint cancellation with the first term or a single
specialized coefficient needs a different test.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_triangular.py
~~~

The [replay](prime_norm_window_triangular.py) matched
1,966,080 parent bits and 65,280 inverse bits. Wrong
stride, cutoff, endpoint and inverse residue changed
142,257, 119,998, 135,969 and 32,919 bits respectively.
All 408 toy children and 40 first exterior terms agreed.
Dropping one sign failed 305 comparisons. Deleting
the three classes matched 25,960 bits, with 95 errors
from restoring one extra factor. There were two
nonsingular five-intersection cases and 92 degenerate
hits. Both proof paths agreed on 1,680 miniature labels
including 268 primes and 840 extra valuations.

The first parent run stopped on a float in the Decimal
prime-count bound. After its correction the next two
runs passed, including the tighter prime tail. Combined
parent usage was 1.67 CPU seconds, 1.90 summed wall
seconds and 61,472,768 bytes peak RSS. Independent
prime-researcher checks included 819,200 recurrence bits,
290,816 inverse bits, 340 independent shifted sections,
2,898 toy residue children and 2,944 proof evaluations.
An early agent toy failed disjointness because its
valuation slack was only one bit. The replacement toy
and the physical 1,250-bit slack satisfy the condition.
Timed agent work included about .57 CPU seconds plus
small scalar controls. No production or accelerator use.

Keep the [working direct calendars](prime_norm_window_affine.md).
There is no qualifying discovery under the December 20
[EFF listing](https://www.eff.org/awards/coop) and
[rules](https://www.eff.org/awards/coop/rules).
Next test the three deleted residue classes together
with the numerator. Exploit the signed index pair and
the exact boundary in a single projected product.
Charge acquisition of every retained coefficient,
including any shift used to convert the full theta
product back to a single address.
