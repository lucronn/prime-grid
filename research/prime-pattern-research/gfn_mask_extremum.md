# Which factor-size evidence gives the highest modeled prime yield?

## Protocol · December 21, 2026

A prime-researcher derived a rearrangement bound for the
continuous prior in the [late-window study](gfn_late_window.md).
That study postulated an ideal tag for the absence of
large proper prime factors. Compare that tag with **every**
choice of missing factor-size intensity of the same raw
log mass A, including arbitrary holes and fractional changes.
Test the proof's integral inequality on a second set of
finite profiles. Compare the exact continuous result to
a bound with the 44-bit lower cutoff and quantify how much
suboptimality can still be hidden by the cutoff.

Use the 3,271,642 candidates measured through 44 bits,
the two homogeneous heights, the nominal and .99 prime
masses, k=11, 12, 13, and gross goal .504091771761 from
the [one-winner calculation](gfn_late_window.md#one-independently-verified-winner).
First allow arbitrary dependence given a uniform marginal
bound. Next assume independent signals and conditional
outcomes across rows. Derive a finite-inventory upper
bound allowing arbitrary ordering by posterior probability
and compare with the best previously priced sharp upper
interval at the same quota. For the first comparison
count only mass on proper increments. Treat each nonzero
posterior as coming from a multiplicatively thinned law
with unmodified singleton, followed by a specified stress
to prime weight. Scores known to be composite can have
posterior zero. No physical decision is made from this prior.

Accept a numerical necessity bound only if the directed
inequality certifies the rejected endpoint, the existing
tag passes at the proposed sufficient endpoint, and the
endpoints are ordered. Check the finite-supply extremum by
exact enumeration of small conditional score distributions.
Retire fragmented-mask optimization as a source of a
tenfold reduction **in required exposure** if the two
endpoints are within 10% in every case. This decision
concerns raw intensity, not how much it might cost to
obtain a given signal.

## The upper interval is extremal in the continuous limit

Let \(q:[0,1]\to[0,1]\) be the fraction of intensity
suppressed, \(g=1-q\), and
\[
 A(t)=\int_0^t q(x)\,\frac{dx}{x},\qquad A=A(1)<\infty.
\]
Use independent uniforms to break off a uniform fraction
of the remaining length, starting at t and continuing
indefinitely. Retain each piece of size x independently
with probability \(g(x)\). Write \(h(t)\) for the
probability every piece is retained. This is the
size-biased decomposition of the conditioned continuous
model. Directly from the first break,
\[
 h(t)=\int_0^1 g(tx)h(t(1-x))\,dx.
\]
For an independent connection with the convolution law
see the finite comparison below.

Write \(\rho\) for the Dickman function, equal to one
on \([0,1]\), zero on the negative half-line and solving
\(u\rho'(u)=-\rho(u-1)\) for \(u>1\). Then
\[
 \boxed{h(1)\ \ge\ R(A)=\rho(e^A).}
\]
Equality holds for deletion of the entire upper interval
\((e^{-A},1]\). Thus at the same log cost even a
fractional or disconnected mask cannot give smaller
survivor weight in this limit. The singleton is of
zero measure in the continuum. The physical prime
probability uses the finite comparison below.

### Proof by one uniform break

It suffices to prove that \(R(A(t))\) is a subsolution
of the recursion. Rescale to t=1. Write
\[
 c=e^{-A},\quad T=1-c,\quad M=\int_0^1q(x)\,dx,\quad
 S(a)=-R'(a)=\rho(e^a-1).
\]
Let \(y(a)\), \(0<a<A\), be the increasing quantile
of \(q(x)dx/x\), indexed by mass. Since this measure
is dominated by \(dx/x\),
\(y(a)\le z(a)=ce^a\) and \(y(a)/z(a)\) is nondecreasing.
Indeed the log distance between any two quantiles is
at least their mass difference. In particular,
\(\int_0^A y(a)\,da=M\) and \(\int_0^A z(a)\,da=T\).
For zero mass the assertion is immediate.

Expanding R from its endpoint and exchanging integrals gives
\[
 J=\int_0^1g(x)R(A(1-x))\,dx
  =(1-M)R(A)+\int_0^A S(a)\int_{1-y(a)}^1g(x)\,dx\,da.
\]
The inner integral is nonnegative and at least \(y(a)-M\).
For \(A\le\log2\) we have \(S=1,\ R(A)=1-A\), so
\(J\ge (1-M)(1-A)+M-AM=R(A)\).

Now \(c\le1/2\). Let \(a_0=\log(T/c)\),
\(d=z-y\ge0,\ D=T-M=\int_0^A d\). For the upper interval,
\(y=z,\ M=T\), and the inner integral is \((z-T)_+\).
The corresponding J is
\[
 \int_0^c \rho((1-x)/c)\,dx=\rho(1/c)=R(A)
\]
by \(u\rho(u)=\int_{u-1}^u\rho(v)\,dv\) for \(u\ge1\).
For general q, retain only the contribution above \(a_0\)
and use \(y-M=z-T+D-d\). Subtracting the upper-interval
identity gives
\[
 J-R(A)\ge D R(a_0)-\int_{a_0}^A S(a)d(a)\,da .
\]
After changing from a to z, the weight \(d/z=1-y/z\)
is nonnegative and nonincreasing. By integrating its
superlevel sets, it suffices to check each prefix
\([c,w]\). For \(w<T\) there is no negative term.
For \(T\le w\le1\) the required inequality is
\[
 \int_T^w\rho(z/c-1)\,dz\le(w-c)\rho(T/c).
\]
Equality holds at \(w=1\) by the same integral identity
at \(u=T/c\). The left derivative is at least the right
derivative throughout, since \(z/c-1\le T/c\). This
proves the subsolution. In fact when \(c\le1/2\) the
proof only used the part of R at or below \(R(a_0)\)
inside the integral.

Iterate the subsolution along uniform breaks. The
remaining length tends to zero almost surely, where
\(R(A(t))\to1\). Bounded convergence gives the stated
probability inequality. For the upper interval the
integral identity holds at every residual size, with
the constant solution one below c, proving equality.

## Restoring the physical lower cutoff

Normalize H to one, \(a=44/H\), and restrict q to
\([a,1-a]\). Set \(q(1)=0\) to preserve the prime.
Let \(\nu(dx)=q(x)dx/x\) and let
\[
 K=\exp_*(-\nu)=\delta_0+\kappa(t)\,dt
 =\sum_{j\ge0}\frac{(-1)^j}{j!}\nu^{*j}.
\]
The total variation is at most \(e^A\). Multiplication
by t marks a jump, so \(t K=-(q\,dt)*K\).
Consequently \(K*{\bf1}_{[0,\infty)}\) on \([0,1]\)
is h. To see this, multiply that convolution by t and
distribute t over the two summands. The result is the
convolution of \(1-q\) with the same function. This
is exactly the uniform-break recurrence above and it
equals one below a. Iteration therefore identifies it
uniquely among bounded solutions.

Write \(C_g\) for the positive density of the
unnormalized convolution exponential of
\(g(x){\bf1}_{x\ge a}dx/x\). Extend g by one above one,
which does not affect the target. For \(g=1\) the
[finite prior](gfn_size_conditioning.md#finite-error-without-integrating-millions-of-intervals)
has \(C_1(t)=\omega(t/a)/a\), with Buchstab
\(\omega=0\) below one. Factor the convolution
exponential, including its atom, and put \(c_0=e^\gamma\).
For the positive density at one this gives
\[
 c_0a C_g(1)-h(1)
 =c_0a\kappa(1)+(K*D_a)(1),\quad
 D_a(t)=c_0\omega(t/a)-1\quad(t\ge0)
\]
with D zero on negative arguments.
The singleton contribution to \(C_g(1)\) is exactly one.

### A signed error bound for every mask

For each \(j\ge1\), marking in the positive j-fold
convolution gives
\[
 0\le \frac{t\,\nu^{*j}(t)}{j!}
 \le \frac{A^{j-1}}{(j-1)!}.
\]
Here the numerator uses its density. Split by parity
to get \(-\cosh A\le t\kappa(t)\le\sinh A\).
At one, \(q(1)=0\) removes the first negative term,
so \(\kappa(1)\ge-(\cosh A-1)\).

In units of a, the first interval of D is −1.
On \([1,2]\) it is \(c_0/u-1\), with positive area
\(P=c_0\log c_0-c_0+1\) and negative area in magnitude
\(N_-=2-c_0-c_0\log(2/c_0)\). From two to 100,
the sum of the absolute error integrals is bounded by
\(L=c_0\sum_{n\ge2}1/(n+1)!=c_0(e-5/2)\)
by the Buchstab contraction. On this whole local
range the density of K is evaluated at \(t\ge1-100a\).
For the remaining tail use total variation, including
the atom at zero. Thus
\[
 \begin{split}
 E(a,A)={}&c_0a(\cosh A-1)\\
 &+\frac{a}{1-100a}
 \big[\sinh A(1+N_-)+\cosh A(P+L)\big]
 +\frac{c_0 e^A}{101!},\\
 C_g(1)\ \ge{}& \frac{\rho(e^A)-E(a,A)}{c_0a}.
 \end{split}
\]
The bound weakens monotonically with A. It permits
arbitrarily rapidly varying masks because it uses
integral and pointwise bounds on the signed series,
with no regularity assumption on q.

## How much can a multilevel score buy?

Let \(Q_*=\max(0,(\rho(e^A)-E)/(c_0a)-1)\).
A favorable posterior arising by thinning with cost
at most A and multiplying the singleton by \(\delta\)
is at most \(U=\delta/(\delta+Q_*)\). Allow adverse
posteriors down to zero. This is essential for calibration
since a population of pure upward tilts cannot preserve
the prior mean unless all tilts have zero gain. Under arbitrary conditional
dependence and binary feedback the all-miss list bounds
the gross probability by \(kU\).

For the stronger comparison, let the independent
posteriors \(P_i\in[0,U]\) have common mean
\(\pi=\delta p\), using the [44-bit baseline](gfn_late_window.md#paying-for-scarce-tags).
Suppose outcomes are independent conditional on
these posteriors. For a realized vector the best
success probability is
\[
 \max_{|S|\le k}\left[1-\prod_{i\in S}(1-P_i)\right].
\]
This is convex in each coordinate separately, as
a maximum of affine functions in that coordinate.
The chord between zero and U dominates it. Replace
each coordinate in turn by the endpoints, putting
mass \(\pi/U\) at U. Independence preserves the
means in every replacement. The upper bound becomes
\[
 E[1-(1-U)^{\min(k,T)}],\qquad
 T\sim{\rm Bin}(3271642,\pi/U).
\]
This extremal law allows even the most favorable
supply of high scores with the required mean. It
also shows why a smooth range of posteriors cannot
outperform the two-point law under these assumptions.
With correlated scores only the first bound here is
used. The sharp interval example is itself an
independent two-point law, with its actual U from
the finite tag calculation.

## Results

The [directed replay](gfn_mask_extremum.py) certifies
the following **necessary lower endpoints** rounded
down and **sufficient hypothetical tag costs** rounded
up. The separate tag is validated at its original
integer cutoff. The last column bounds the percentage
of its log exposure that a better mask might avoid
under the independent law, using unrounded values.

| H | Density | k | Union lower | Independent lower | Tag upper | Maximum reduction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 332,192,807 | 1 | 11 | 1.851496 | 1.868468 | 1.887846 | 1.027% |
| 332,192,807 | 1 | 12 | 1.847922 | 1.865018 | 1.882863 | .948% |
| 332,192,807 | 1 | 13 | 1.844563 | 1.861763 | 1.878300 | .881% |
| 332,192,807 | .99 | 11 | 1.851885 | 1.869328 | 1.889113 | 1.048% |
| 332,192,807 | .99 | 12 | 1.848321 | 1.865881 | 1.884094 | .967% |
| 332,192,807 | .99 | 13 | 1.844972 | 1.862628 | 1.879500 | .898% |
| 333,192,839 | 1 | 11 | 1.851648 | 1.868767 | 1.888214 | 1.030% |
| 333,192,839 | 1 | 12 | 1.848074 | 1.865315 | 1.883221 | .951% |
| 333,192,839 | 1 | 13 | 1.844716 | 1.862058 | 1.878649 | .884% |
| 333,192,839 | .99 | 11 | 1.852036 | 1.869646 | 1.889513 | 1.052% |
| 333,192,839 | .99 | 12 | 1.848473 | 1.866198 | 1.884483 | .971% |
| 333,192,839 | .99 | 13 | 1.845124 | 1.862942 | 1.879878 | .901% |

The largest gap under independence is below **1.052%**
of tag exposure. Even the dependence-robust necessary
endpoints are within 2% of the independent example.
The latter comparison does not assert the example
works for every dependence law. This closes the
proposed tenfold reduction by rearranging suppressed
sizes in this model. It leaves open the computational
difficulty of acquiring the score, signals that change
joint laws beyond multiplicative thinning, and transfer
to actual primes.

## Verification

A separate prime-researcher directly integrated the
one-break inequality on all 4,032 binary masks of
7 through 12 equal cells with the first cell retained.
All 57 upper intervals agreed within \(2.23\cdot10^{-16}\)
and the minimum slack was above \(-2.23\cdot10^{-16}\)
at tolerance \(10^{-12}\). That calculation used
backward unit Taylor series through degree 80.

The parent replay uses [half-interval Taylor series](gfn_late_window.md#enclosing-the-high-tail)
and 192-bit balls on 972 masks with suppression 0,
one half or one in each free cell on grids of 6 and 7.
The first cell stays intact. On each other cell
\(v=e^{A(y)}\) is constant or proportional to y or
its square root. Thus \(v^2\) at endpoints is rational
and integration needs only \(\int_0^v\rho\) and
\(\int_0^v x\rho(x)\,dx\), evaluated by the delay
recurrence in the [moment check](gfn_late_window.md#latest-onset-compatible-with-half-probability).
All slacks exceeded \(-10^{-25}\), 59 enclosed zero,
including all 13 upper intervals. Exact rational sums
over 2,178 small score vectors passed 90 comparisons
against the two-point bound. The lower endpoints use
a search in steps of \(10^{-6}\) in \(e^A\) followed
by a direct rejection check.

A second computation used 65-place decimals, 180-term
backward Taylor series, explicit parity and factorial
series and direct binomial weights. It matched four
lower endpoints. For the first row, \(e^A=6.369347\)
gives a union upper bound of .504090570502. At
\(e^A=6.478368\) the independent bound is
.504091486129, with finite error .0000012497582031.
Increasing the latter argument by .000001 raises
the upper bound to .504092130902. The physical
height and assumed mass law matter far more than
the displayed numerical precision.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_mask_extremum.py
~~~

Two parent M4 runs used 1.43 CPU / 1.66 wall seconds,
peak RSS 72,253,440 bytes. Independent checks used
.22 CPU / .33 wall seconds, peak 38,469,632 bytes.
No new accelerator work, cloud allocation or physical
labels. The discovery budget receives **0% saving,
1.00×**. The [annual schedule](gfn_late_window.md#one-independently-verified-winner)
still requires a way to rank the inventory and the
[full schedule](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check)
still costs 125,907.976 nominal T4-years at the later
paired prices, with proof and independent verification.

The next test should allow signals that constrain
**pairs** of increments while every marginal is
preserved. First establish whether a consistent tilt
can have the required posterior and supply at all.
If so, require a candidate-side statistic that can
be evaluated before a full test and a new disjoint
panel for falsification.
