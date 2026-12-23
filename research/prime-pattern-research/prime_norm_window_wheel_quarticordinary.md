# Ordinary parity at the exact signed addresses

## Protocol · December 20, 2026

The [Gaussian parity](prime_norm_window_wheel_quarticneighbors.md)
has degree four over the odd-square field before dissection.
Try to preserve low algebraic degree on the actual signed
quartic sections. Use \(F=\Delta H^{16}\), with \(H\)
the positive square series. Reuse the local
[dyadic theta tower](<../experiments/short-transform-332268407/race/common-power/folded-lucas/proth_eta_field.md>).
Test the field intersection, the action on each section,
the total trace and normality. Use \(m=2a\) for the
common low section and \(m=3a+2\) to separate the 633
addresses with \(q\)-indices shifted to put all requested
coefficients at \(2^{a-2}\). Check a proper subset and
an even-weight combination. Account for the vanishing
of the square terms on a finite prefix before interpreting
an infinite-series degree.

* Rebuild the ordinary sections by square classes for
  \(4\le m\le11\) through 16,384. Compare direct
  positive counts, the dyadic products and the telescoped
  sums. Test the tower recursion, trace and the two
  lifts of each multiplier using the coefficient field
  of four elements. Compare with the agent's 254-section
  control through \(m=10\).
* At \(a=8,9,10,12,16\) check every physical row's signed
  representative, alignment and least odd-square index
  by independent lifting. Use the same 633 signed pairs
  as the physical panel, including the parity alternation.
  Verify the claimed vanishing through the full band
  maximum at each height and check where the lower
  bound first breaks. Test the trace shift separation
  on a mask with rational weights.
* Derive the pole weight of each ordinary section.
  Check the proposed telescoping inequalities and
  finite exclusion at \(m=a\) using the
  [contact estimate](prime_norm_window_wheel_quarticcontact.md).
  Test a separate initial-gap obstruction after TF18
  and the Jacobi gate at three. Require an unconditional
  nonzero mark before the target at \(m=2a-65\), with
  all Bonferroni and rounding costs billed. Quantify
  the precise extent at \(m=2a\).

One low-priority CPU thread, small exact controls, no
target primality powers or device work. Give no runtime
credit to a field degree or a single false mark.

## Exact degree on the actual signed addresses

Write \(k=\overline{\mathbf F}_2,\ t=\Delta(q)\),
\(H=\sum_{n>0}q^{n^2}\) and \(F=tH^{16}\).
For \(M=2^m,\ m\ge4,\ r=1\bmod8\), let \(D_{m,r}\)
and \(F_{m,r}\) be the parts of \(t,F\) with exponent
\(r\bmod M\), keeping the exponents intact.

Each \(F_{m,r}\) has **degree \(2^{m-2}\)** over \(k(t)\).
Its conjugates form a basis of the extension. The common
low section at \(m=2a\) therefore has degree \(2^{2a-2}\).
At \(m=3a+2\) every nonempty rationally weighted sum of
the **normalized** 633 signed sections has degree
\(2^{3a}\) even over the perfect closure of \(k(q,t)\).
These are degrees of entire series.

### The two extensions and their common subfield

For odd \(b\) with \(b^2=r\bmod M\),
\(D_{m,r}=\sum_{n=b\bmod 2^{m-1}} q^{n^2}\) with \(n\)
running over signed integers. This is the earlier
tower's \(Z_{m-1,b}\). Its field \(E_m\) over \(k(t)\)
is cyclic of degree \(2^{m-3}\), with multiplier
\(b\mapsto5b\), or \(r\mapsto25r\).

For completeness, for the residue one put \(Y_j=Z_{j,1}\),
\(Y_1=0,Y_2=t\). The half-sum and half-difference of two
coordinates give, with \(L=2^{j-1}, c=(b+b')/2,d=(b-b')/2\),
\[
 Z_{j,b}Z_{j,b'}=(Z_{j,c}Z_{j,d})^2+
                    (Z_{j,c+L}Z_{j,d+L})^2 .
\]
The two possible parities of the quotient shifts give the
two terms. Taking \(b=1,\ b'=1+L\) gives
\[
 Y_j^2+Y_{j-1}Y_j=t^{2^{2j-3}}(Y_{j-1}+Y_{j-2})^2 .
\]
In the first layer \(Y_3/t+t^4+t^2+t\) satisfies
\(B^2+B=t\), irreducible by the odd pole order. In each
next layer the product rule with \(b'=1\) recovers all odd
classes in increasing order up to sign. Even classes reduce
to the lower level and the two lifts sum to the parent.
Extending the prior generator sends \(Y_j\) to one of
\(Z_{j,5}, Z_{j,5+L}\) by the same quadratic. The product
rule then gives that multiplier on every class. Both
choices at \(j\ge4\) have order \(2^{j-2}\) up to sign
modulo \(2^j\), by repeated squaring. This attains the
quadratic tower bound.

By \(H^4+H=t\), \(k(H)\) has group the translations by
\(\mathbf F_4\). Its intersection with \(E_m\) is exactly
the quadratic field of \(B=H^2+H\). This field lies in both
by the preceding first layer, and the common group must be
cyclic of exponent at most two. The compositum has degree
\(2^{m-2}\). A multiplier \(u=5^i\) admits the two lifts
\(H\mapsto H+c,\ c^2+c=i\bmod2\).

### Action and trace

Separate the second square according to
\(d=2v_2(y)=4,6,\ldots\). For \(d<m\), its nonzero classes
come from \(2^dz\) where \(z\) runs over odd squares
modulo \(2^{m-d}\). The contribution to \(F_{m,r}\) is
\[
 \sum_z D_{m,r-2^d z}\,D_{m-d,z}^{2^d}.
\]
At levels one, two and three the only odd-square section
is \(t\). The remaining tail contributes
\(D_{m,r} H^{2^{2\lceil m/2\rceil}}\).
Multipliers permute the two square indices together and
the translation only affects the tail. Thus the action is
\[
 F_{m,r}\longmapsto F_{m,u^2 r}+cD_{m,u^2 r}.
\]
Adding the two lifts leaves \(D_{m,u^2r}\). Summing over
multipliers gives \(t\ne0\). Nonzero trace implies a
normal basis here. Indeed any nonzero submodule of the
regular module of a finite two-group in characteristic
two contains a nonzero invariant. In this abelian case
one may successively take kernels of the commuting
nilpotents \(g-1\) on that submodule. The invariant line
is spanned by the sum of all group elements. A relation
among the conjugates would give a nonzero kernel
containing this sum, contradicting the trace.

### Aligning the selected coefficients

For \(X=2^a,\ m=3a+2\), use signed representatives
\[
 b_i=1+v_i X^2+(-1)^a s_i X^3,\qquad
 G_i(q)=\sum_{n\ge0} [q^{b_i+Mn}]F\ q^n
\]
with negative coefficient indices set to zero.
All \(b_i\) are distinct modulo \(M=4X^3\), since
\(|v_i-v_j|\le478<2X\) for \(X\ge256\).
Also \(|b_i|<M\) and every requested coefficient is
at the common \(n=X/4\). We have
\(G_i^M=q^{-b_i}F_{m,b_i}\).

Since \(q\) is transcendental over \(k(t)\) and perfect
closure is purely inseparable, the Galois group persists
over \(k(q,t)^{\rm perf}\). For any weights
\(w_i\in k(q,t)\), not all zero, the trace of the
\(M\)-th power of their combined series is
\[
 t\sum_i w_i^M q^{-b_i}\ne0.
\]
Indeed \(w_i^M\in k(q^M,t^M)\) and the shifts are distinct
modulo \(M\). This works with even support and with
rational shifts in the normalized variable. Trace and
Frobenius commute, so the combination itself is normal.
For the unnormalized 633-term sum, odd cardinality
already gives trace \(t\).

There is an important finite limitation. Since
\((b_i-1)^2/4\) is divisible by \(M\), one square root
is \(1+(b_i-1)/2\). Its least absolute representative
up to sign modulo \(M/2\) has size at least
\((X^3-239X^2-2)/2\). Squaring exceeds the top of the
physical band \(X^4+X^3+239X^2+1\) at every \(X\ge256\).
Consequently **the paired lifts agree through the full
required band** at these addresses. Full-series normality
alone cannot force an expensive computation of the
selected coefficient.

## Pole order and two finite exclusions

### A cancellation in the second coordinate

Measure pole orders relative to \(t\) at any place over
infinity. All the tower terms are integral over \(k[t]\).
From the displayed quadratic the exact pole weight of
every \(D_{m,r}\) is \(W_m=(4^{m-2}-1)/3\). It starts
at \(W_3=1\) and increases by \(4^{m-3}\) per level.
Two classes first distinct modulo \(2^\ell\) have sum
of weight at most \(W_m-4^{\ell-3}\). At the split
their sum is the parent. Higher up, subtract the two
quadratics in the tower. The squared difference on the
right propagates the saving, and the cross terms have
weight at most \(W_m+W_{m-1}\le2(W_m-4^{\ell-3})\)
when \(\ell<m\).

In the sum at a fixed \(d\), replace all first factors
by \(D_{m,r}\). The replacement summed over the second
coordinate is \(D_{m,r}t^{2^d}\). The initial change
to \(D_{m,r-2^d}\) saves \(4^{d-2}\ge2^d\) in the
difference, enough to pay for the second factor.
Now telescope the first factors along the binary tree
of residues \(z\) by taking the least positive
representative at each node. Changing to the upper
child at depth \(j\ge4\) first splits the first index
modulo \(2^{d+j}\), saving \(4^{d+j-3}\). Summing the
second factors over that child's descendants costs
only \(2^d W_j\le4^{d+j-3}\). Thus every correction term
has pole weight at most \(W_m\). Rejoining the unchanged
tail gives
\[
 F_{m,r}=D_{m,r}H^{16}+E_0,\qquad
 \text{pole weight of } E_0\le W_m .
\]
Since \(H\) has weight \(1/4\), the exact pole weight of
\(F_{m,r}\) is **\(W_m+4\)**.

### Uniform finite approximation at subdepth \(m=a\)

Let \(R(q,t,Y)\ne0\) have degrees \(D,S,e\) and put
\(D'=\max(D,1)\). If \(D'e\le16\) and
\(D'S\le X^2/8\), it cannot annihilate a series agreeing
with \(F_{a,1}\) through \(X^4/2\). Indeed \(e<2^{a-2}\)
so \(R(q,t,F_{a,1})\ne0\). Take its norm over the tower
with \(q\) free. There are \(X/4\) conjugates. Integrality
and the pole bound give a nonzero polynomial of degrees
at most \(r=XD/4,\ h=X(S+e(W_a+4))/4\) in \(q,t\).
All factors in the norm are integral as series at the
chosen origin. Agreement with a root through the claimed
cutoff would force the norm to vanish that far too.
But \(16rh\le11X^4/24+64X^2,\ r+h<X^3\), so the
[contact estimate](prime_norm_window_wheel_quarticcontact.md)
gives order below \(X^4/2\) for \(X\ge256\).
This is a coarser section containing every requested row.

### A separate initial-gap test with screening

Consider the unnormalized \(1\bmod M\) section of
ordinary parity, retaining the TF18 sieve and
\((3/N)=-1\). Its first possible index is \(M+1\).
A **nonzero** algebraic approximant vanishing through
\(M\) must have \(16DS+D+S\ge M+1\). Remove any common
power of the unknown from its polynomial equation.
The nonzero constant coefficient must vanish at least
as far as the approximant and the contact bound applies.
This argument places no restriction on the equation
degree in the unknown.

To exclude the zero approximant as well, put \(p=262193\)
and choose an odd root of \(p b^2=1\bmod M\), fixing
\(b\) in one class modulo \(M/2\). Such roots exist
since \(p=1\bmod8\). Also impose \(b=1\bmod1155\).
Among the first \(2^{46}\) positive terms of that
progression avoid every remaining odd prime through
\(2^{18}\) and \(p\). There are 22,996 forbidden primes,
each excluding one class. For elementary symmetric
sums \(e_i\) of their reciprocals, third-order Bonferroni
and rounding give at least
\[
 2^{46}(1-e_1+e_2-e_3)-\sum_{i=1}^3\binom{22996}{i}
\]
choices. Outward rounding each reciprocal at scale
\(10^{16}\) gives density above .05640035 and rounding
cost 2,026,775,536,486. At least 1,942,046,787,771
choices remain. For any such \(b\),
\(n=pb^2<2^{129}M^2\) survives the sieve and the
Jacobi gate. The Gaussian ideal count is twice an odd
integer because \(p\) has exponent one and all other
exponents are even. Thus \(n\) is an **ordinary false
mark** proving a nonzero coefficient.

At \(m=2a-65\) this is below \(X^4/2\). At \(m=2a\)
it lies below the full panel maximum for every
\(a\le83{,}154{,}664\), leaving the last 33 exponents
without this guarantee. The bound uses the maximum
over the whole panel in the latter case. Removing the
initial shift or excluding square multiples changes
this argument.

## Replay

The [checks](prime_norm_window_wheel_quarticordinary.py)
agreed on 510 sections through 16,384, 5,856 changed
child terms and 510 lift pairs. The initial 254 sections
and 1,248 edges through level ten reproduced the agent's
counts. All 3,165 signed addresses across the five heights
matched independent binary root lifting, the aligned
index and the square gap. At \(a=8\) the first possible
square was 310,312,501,249 versus the upper band
4,327,407,617. The sufficient inequality first passed
at eight among heights five through twelve. The three
weight controls used all 633, the first 632 and every
other signed representative in sorted order, with
weights \((q^i+t)/(1+q)\). All 400 finite height
corners passed, as did the rounded sieve bound.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticordinary.py
~~~

One M4 run took .46 CPU and .59 wall seconds, peak
57,180,160 bytes. No new target, GPU or cloud work.
No priced coefficient access or savings against the
[269,031.04-year projection](prime_norm_window_wheel_quarticturn.md)
at .500091001. Next target the **finite normalized**
series up to \(X/4\). The square lifts vanish at that
length, so test a computation in which those terms
are removed before any expansion of the second coordinate.
