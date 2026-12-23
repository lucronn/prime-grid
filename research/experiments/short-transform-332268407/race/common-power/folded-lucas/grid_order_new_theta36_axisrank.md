# How much information does the full elimination map give?

Scaling the sample by the prime divisors of the slope cuts the average
number of raw proposals from 170 million to **under 97,572,379**, saving
**42.60%**. The [single-progression search](grid_order_new_theta36_axis.md)
keeps its sufficient cap of 2,585,690 long tests through \(Y=2^{50}\).
The saving applies to address generation and bookkeeping. The trial
prime sweep and the cost of testing each survivor remain substantial.

For the adjusted sample, a predictor that sees the **entire first-strike
map** and the public data below has **less than 3.699%** chance of
naming a prime in 731 guesses. At least 16,056 guesses are necessary
for a 50% chance. These are ceilings on selection using the specified
information. They cover arbitrary joint analysis of the map, including
adaptive choices based on failed nominations. A separate
[50-bit sum](grid_order_new_theta36_axisfive.md) would give information
outside this model if it could be evaluated affordably.

[Interval and reduced checks](grid_order_new_theta36_axisrank.py) ·
[First-remainder prediction on several starts](grid_order_new_theta36_rowwords.md)

## Adapting the number of addresses

Use the [axis draw](grid_order_new_theta36_axis.md#draw-and-cost)
with \(T=2^{44}\), \(n_i=A+iB,\ A=1+q(D+Z),\ B=qV\).
The V range can use \(D/2^{70}\) or the
[shorter \(D/2^{106}\)](grid_order_new_theta36_axisparity.md#narrowing-the-progression).
Keep the full gcd check and draw V first, repeating Z as needed.
Write \(C_x=\prod_{p\le x}p/(p-1)\), \(J=100000,\ M_0=160500000\).
Draw M independent uniform addresses with replacement, where
\[
 C_0=\prod_{p\le J,\ p\mid V}p/(p-1),\qquad
 M=\lfloor M_0/C_0\rfloor.
\]
Since \(\prod_{p\le J}p<2^{145000}\), completing the last period of V
changes the mean by less than \(2^{-800}\). The mean before flooring is
\(M_0\prod_{p\le J}(1-1/p^2)=97572378.124884\ldots\).
The saving is largest when small primes divide the slope.

For uniform testing in proposal order skip repeated addresses and stop
at \(r=2585690\) distinct survivors or exhaustion. Use the earlier
[conditioned moments](grid_order_new_theta36_axis.md#why-a-common-slope-can-work).
Let W be the survivor count divided by \(T C(V)/C_Y\), where \(C(V)\)
uses primes through Y dividing V. Given the line, the number L of
accepted occurrences counting repeats is binomial with mean
\(M C(V)W/C_Y\ge mW\), where \(m=(M_0-22)/C_+(Y)\) since
\(C_0\le C_J<22\). Conditional on L the accepted addresses are iid
uniform on the survivors. By concavity of the hit probability in the
draw count, using fewer than r occurrences costs at most
\((r-L)_+/r\). Distinct testing includes every address among those
first \(\min(L,r)\) occurrences.

Couple the binomial to a reference with M trials and mean
\(m(1-d)\) by using identical uniform coins, with \(d=0.001\).
The expected normalized shortage is at most
\[
 \exp\!\left(-\frac{(m(1-d)-r)^2}{2m(1-d)}\right)
 +\frac{mE(1-d-W)_+}{r}
 \le \exp\!\left(-\frac{(m(1-d)-r)^2}{2m(1-d)}\right)
 +\frac{m D_S}{4dr}.
\]
Here \((x-d)_+\le x^2/(4d)\). The total is below \(8.845\cdot10^{-10}\),
less than the earlier \(400 D_S\) reserve. All other losses fit the
earlier calculation, giving a success lower bound of 0.50000005148.

## What the predictor sees

Fix any eligible q. Supply q, all addresses in order and both Z and V
modulo the primorial through J. For each prime \(J<p\le B_0=14000000\)
also reveal the index class \(-A/B\bmod p\), with infinity when
\(p\mid B\). Through Y reveal the first prime that strikes every
remaining position, or survival. Thus both the full map and the exact
locations of all its overlaps are visible. The undisclosed parts of
the two coefficients are hidden. The rule can nominate any index
below T and receives its primality bit. Fix independent training data
and random choices. Before the first success the rule follows its
all-fail path, a list of at most g guesses determined by the transcript.
The 731-choice case corresponds to the [dense write allowance](grid_order_new_theta36_axis.md#draw-and-cost).

First condition Z only on \(\gcd(A,V,J\#)=1\) at fixed V. The
average change on imposing the full gcd is at most
\[
 \frac{C_J}{1-2^{-800}}\left(1/J+(1+\log R)/D\right)
 <22/J+2^{-80},
\]
by summing \(\Pr(p\mid V)(1/p+1/D)\) for \(p>J\) with R the
slope range. A redraw abort cannot improve success. When both A and
B vanish modulo \(p>J\), assign a fresh uniform direction out of
the \(p+1\) possibilities. This extended rule agrees on every line
accepted by the full gcd. The same conditioning charge covers the
extension.

## An ideal map and a stopping rule

In a comparison experiment use uniform V modulo \(J\#\), uniform Z
modulo \(J\#\) subject to the small gcd, and independent uniform
projective directions at larger primes. These are exactly the
directions obtained from independent pairs of complete residues,
including the random assignment at the origin. In the actual draw
the small residue probabilities differ relatively by less than
\(2^{-800}\). At fixed low residues, V and Z lie on independent
progressions of step \(J\#\).

Condition in the ideal experiment only on the low V residue.
Let \(S_x\) count surviving occurrences after primes through x.
For \(x\ge B_0\), the survival probability per occurrence is
\[
 \lambda_x=\frac{C_0}{C_x}\prod_{J<p\le x}(1-p^{-2})^{-1}.
\]
Thus \(E S_x\le M_x=a/C_x,\ a=M_0(1+2/J)\).
At distinct indices with gap d, the local joint probability divided
by the square of the marginal is

* 1 for \(p\le J\) dividing V,
* \(1-1/(p-1)^2+[p\mid d]p/(p-1)^2\) for the other small primes,
* \(1-1/p^2+[p\mid d]\cdot(p+1)/p^2\) above J.

Expand the products in nonnegative terms. Using the frequency
\(\le1/e\) for \(e\mid d\) across distinct ordered indices with
denominator \(T^2\) gives at most \(\prod_{p>J}(1+1/p^3)
\le e^{1/(2J^2)}\). Equal indices contribute \(\lambda_x/T\).
Consequently for \(M_+=a/C_-(B_0)\),
\[
 \operatorname{Var} S_x\le\sigma^2=M_+(1+M_0/T)+M_+^2/J^2 .
\]
This uses the average over the low Z residues and all proposals.

For \(B_0<p\le Y\) let \(g_p\) be the number of distinct active
index classes modulo p divided by \(p+1\). Record a hit \(H_p=1\)
and its direction when the class is active, otherwise record a miss.
Put \(w_p=2\log_2p-21,\ b_p=M_{p-}/p=M_{p-}-M_p\). Accumulate
\[
 F=\sum w_p[H_p+2g_p(1-H_p)].
\]
Stop on first crossing \(F_*+\tau\), or after Y. Costs are
nonnegative with overshoot below 160. At each prime the ideal
conditional expected increment is \(w_p(3g_p-2g_p^2)\). As
\(b_p<1/2\), concavity bounds this by
\(w_p(3b_p-2b_p^2+3(S_{p-}-M_{p-})_+/p)\).
The centered increments are martingale differences
\(w_p(1-2g_p)(H_p-g_p)\) whose variance sum is at most
\(79^2\sum b_p\). Add their norm to the triangle bound on the
positive parts. With \(M_-=a/C_+(Y)\),
\[
 \Pr_{\rm ideal}(\mathrm{stop\ early})\le(\sigma_F/\tau)^2,\quad
 \sigma_F=79\left(\sqrt{M_+-M_-}
     +3\sigma\log(C_+(Y)/C_-(B_0))\right).
\]
Charge a crossing at the final prime in this event too.

For \(F_*\) use [the bounds f and h](grid_order_new_theta36_rowmask.md#cost-of-a-typical-transcript)
on \(\sum b_p\log p\) from above and \(\sum b_p^2\log p\)
from below with area a. Summation is over \(B_0<p\le Y\).
Then
\[
 F_* =3\left(2f/\log 2-21(a/C_+(B_0)-a/C_-(Y))\right)
 -2h(2/\log2-21/\log B_0).
\]
The replay gets \(F_*<395383739,\ \sigma_F<548009\).

## Transferring the map to the actual rectangle

At each stopped or completed transcript keep the prescribed directions.
A missed prime must avoid the set of active index classes. Write
\(E=\sum_{\rm misses}g_p w_p\). Majorize the avoidance indicator by
a [Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
supported on products d of distinct miss primes satisfying
\(\sum_{p\mid d} w_p\le E+c,\ c=600000\).
The linked formula and coefficient bound \(|\lambda_d|\le1\)
hold for any divisor-closed support by replacing the condition
\(j\le z/d\) with membership of \(jd\) in the support.
Omit zero-density events. Its ideal mean costs a factor at most
\(1/(1-\eta)\) over true avoidance. Indeed the normalizer times
the miss probability is the chance that independent Bernoulli
choices with probabilities \(g_p\) have total weight at most \(E+c\).
Since \(E\le211000000\), Bernstein gives
\[
 \eta=\exp\left[-c^2/(2\cdot79(211000000+c/3))\right]<0.00002065 .
\]
On completed maps multiply by a second square for a nominated prime,
avoiding \(n_i=0\bmod p\) at \(Y<p\le2^s,\ p\nmid q\), with
ordinary divisor level \(2^s\). Its ideal mean is at most
\(C_+(Y)(1+2^{-492})/(s\log2)\) by the
[reciprocal sum](grid_order_new_theta36_rowmask.md#bounding-the-chance-for-a-chosen-position).
All trial primes in this second square are smaller than every label.

### Averaging Fourier errors over adaptive histories

Fix the low residues, addresses and coins. In each progression
coordinate enlarge the interval by \(2H\) at both ends and convolve
twice with the uniform distribution on \(0,\ldots,H-1\). Use
\(H=\lfloor\min(\text{two interval lengths})/2^{64}\rfloor\),
so \(H\ge2^{h_0},\ h_0=221243946-145000-107-1-65\).
This majorizes the original box, with total relative inflation
below \(1+2^{-57}\). The majorants being transferred are nonnegative.

In a CRT expansion term group frequencies by their **reduced common
denominator m**. At each prime dividing m the local frequency is
nonzero, elsewhere it is zero. Write \(r=H\bmod m\). Parseval for
the uniform smoothing interval gives a sum of squared transform
magnitudes \(1+r(m-r)/H^2\) over all frequencies modulo m. Hence
in two coordinates the sum of absolute smoothing factors outside zero
is at most \(3(m/H)^2\), using
\(r(m-r)/H^2\le\min(m^2/(4H^2),m/H)\).
Using all frequencies at denominator m only enlarges this estimate.

For each m, **fix the frequency before summing branches**. The affine
coordinate changes are invertible at every participating prime.
The local indicator of a direction is its line indicator minus
\(p/(p+1)\) times the origin indicator, after averaging the random
choice at the origin. At a fixed nonzero frequency its normalized
Fourier coefficient, up to a common phase, is
\[
          [\text{aligned}]/p-1/(p(p+1)).
\]
Exactly one direction aligns. Through \(B_0\), summing magnitudes
over all reported directions costs at most \(2/p\), or one at zero.
Charging \(p^2\) for each prime in m gives a factor \(1+2p\).

For a later prime in the screen, the square expansion allows one
hit direction or one of three nonempty memberships in the two
miss divisors. For a set J' of k active directions, the sum of hit
magnitudes plus three times the magnitude of the union coefficient
is at most \(4/(p+1)\) at nonzero frequency. If the aligned direction
is active the numerator over \(p(p+1)\) is
\(p+k-1+3(p+1-k)\), otherwise it is \(4k\).
At zero the total is at most four. A miss absent from both divisors
adds one at zero only. These bounds hold for every prefix, so one
can sum over the tree backwards. A stopped suffix has no conditions.
The total weight of the union of hits and both miss divisors is at
most \(F_*+\tau+160+2c\). Multiply by two to that power and charge
\(2^{-w_p}\) for each present prime. The resulting local factor is
at most \(1+(4+4/B_0)2^{21}/p\).

For each fixed pair of large-prime divisors \(d,e\le2^s\), the
selected position puts one linear condition at each prime in their
lcm. Both zero and nonzero Fourier magnitudes are at most \(1/p\).
Including the m charge costs
\(\prod_{p\mid[d,e]}(1+p^2)/p\le2[d,e]\).
Summing over the pair costs at most \(2^{4s+1}\), uniformly over
all selected addresses. For stopped histories omit this second square.

Consequently the summed nonconstant error per guess or stopping
event is at most
\[
 3\cdot2^{F_*+\tau+160+2c+4s+1-2h_0+L_1+L_2}
\]
before the small box inflation. The two log-product bounds used are
\[
 \begin{aligned}
 L_1&=1.0005 B_0(1/\log2+1.0001/\log J),\\
 L_2&=(4+4/B_0)2^{21}\log(C_+(Y)/C_-(B_0))/\log2 .
 \end{aligned}
\]
The first uses the checked bound on \(\theta(B_0)\) and \(p>J\).
The second uses the reciprocal-prime sum. The numerical room
\(2h_0-L_1-L_2-F_*\) exceeds 16,363,249 bits.
Set s to the floor of this room less \(\tau+2c+2048\), divided by
four before flooring. The total rounding charge is below \(2^{-500}\)
even for 16,056 guesses.

## Result and checks

Together the probability of naming a prime is bounded by
\[
 22/J+2^{-80}+2^{-500}
 +\frac{1+2^{-55}}{1-\eta}
 \left((\sigma_F/\tau)^2+g\,\frac{C_+(Y)(1+2^{-492})}{s\log2}\right).
\]
With \(\tau=6000000,\ s=2290300,\ g=731\) this is 0.03698687
rounded up. At \(\tau=2500000,\ s=3165300\), the bound is below
one half for 16,055 guesses. The argument uses both hidden coordinates.
A predictor given V in full or allowed to evaluate numerical tests
on the labels can obtain additional information.

An exhaustive CRT control compared 11,025 residue pairs with 192
direction tuples over 3, 5 and 7. All 73 history probabilities agreed.
Fourier checks included all active subsets through 11, and six weighted
Selberg supports gave the exact mean on all 64 event subsets.
On 256 reduced lines, a fixed sample of 96,000 addresses and an
adjusted sample of 56,087 gave 202 and 201 certified hits respectively.
The same prefix and direct gcd controls verified each pair of pools.
The reduced run tests the mechanics. The bounds above apply to the
specified random draw and information channel at full size.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisrank.py
~~~
