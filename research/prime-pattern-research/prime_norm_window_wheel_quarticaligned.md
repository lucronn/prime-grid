# Rare shared exponent coordinates can dominate a joint sieve

## Question · December 20, 2026

The [finite wheel bound](prime_norm_window_wheel_quarticwheelcap.md)
controls a product of single-prime survival fractions.
Does the period lattice, together with the projections of
each strike onto the small prime-power coordinates of an
exponent, force a comparable bound for **joint** survival
over the entire common period?

There are two residue models with exactly the same periods,
individual marginals and exterior projections for which the
probability of at least one strike tends to one in one model
and to zero in the other. Even the sum of \(q_pq_r\) over
all pairs whose joint law can change tends to zero. Their
aggregate covariance can nevertheless diverge. The proof
uses Brun–Titchmarsh and elementary probability, without GRH.

These are abstract residue models. The altered residues
need not be roots of a quartic at all, let alone the same
quartic at every prime. The result identifies information
missing from a projection or period-only proof. It supplies
no numerical estimate for the true TF17 survivors.

## Strike sets and observable coordinates

Fix positive integers \(k,J\). Take \(Y\ge3,\ A>1\)
and any subset \(\mathcal P\) of primes in
\((Y,Y^A]\). For each such prime choose
\[
 t_p=(p-1)/j_p,\qquad j_p\mid p-1,\quad 1\le j_p\le J,
 \qquad B_p\subseteq\mathbb Z/t_p\mathbb Z,\quad
 |B_p|=k_p\le k .
\]
The event \(E_p\) is \(X\bmod t_p\in B_p\), where \(X\)
is uniform over a common multiple of the periods. Its
probability is \(q_p=k_p/t_p\). Zero strikes are allowed.

For a fixed exponent class \(b\bmod W\), actual quartic
strikes of \(f((-2)^{b+WX})\) have this form with
\(k=4,\ j_p=\gcd(WI_p,p-1)\) and
\(I_p=(p-1)/\operatorname{ord}_p(-2)\). Indeed the
order of \((-2)^W\) is \(t_p\), so each accessible root
gives a single strike residue modulo \(t_p\). The bounded
index condition applies to any subpanel on which
\(j_p\le J\). It need not hold with one fixed \(J\) on
the entire unbounded quartic search.

Choose a set \(\mathcal H\) of fresh primes, all larger
than \(\max(J,2k)\), with
\[
 M=\prod_{\ell\in\mathcal H}\ell\le\sqrt Y,\qquad
 h=\sum_{\ell\in\mathcal H}\frac1\ell>0 .
\]
Use the uniform law on
\(\mathbb Z/\operatorname{lcm}(M,(t_p)_{p\in\mathcal P})\mathbb Z\).
Adjoining any unused coordinates leaves the strike law
unchanged. By the Chinese remainder theorem the prime-power
coordinates of \(X\) are independent and uniform. Call
all coordinates at primes outside \(\mathcal H\) the
exterior, and let \(\mathcal F\) be the information in
those complete coordinates. In particular the exterior
can include any prescribed fixed wheel by choosing
\(\mathcal H\) disjoint from its prime support.

### Align on just the fresh primes

For each \(p\), enumerate the atoms of \(B_p\) by
\(a=0,\ldots,k_p-1\) in any order. For the atom with
index \(a\), keep its residue unchanged at every
exterior prime power dividing \(t_p\). At each
\(\ell\in\mathcal H\) dividing \(t_p\), replace its
residue modulo \(\ell^{\nu_\ell(t_p)}\) by the integer
\(a\). CRT gives one new atom modulo \(t_p\). Denote
the resulting event by \(E'_p\).

* If there is a fresh factor, distinct atoms have
  distinct codes even modulo that prime. Otherwise
  the entire set is unchanged. Thus there are still
  \(k_p\) atoms, with the same period modulus \(t_p\)
  and marginal \(q_p\). For a nonempty set touching a
  fresh factor the new minimal period is \(t_p\).
  A translation preserving the set must preserve a
  proper nonempty subset of \(\mathbb F_\ell\), hence
  translate by zero there. The injective code then
  fixes every atom, forcing the translation to vanish
  modulo \(t_p\). In the singleton example below both
  old and new periods are minimal.
* For each exterior assignment the number of compatible
  atoms is identical before and after the change. Each
  compatible atom still has the same conditional
  probability, namely the reciprocal of the fresh part
  of \(t_p\). Hence the entire vector of functions
  \(\mathbb E[\mathbf1_{E_p}\mid\mathcal F]\) is preserved
  pointwise. This includes every coarser exterior
  projection, every individual Fourier coefficient
  supported there and the corresponding no-strike
  functions. Products of these projected functions are
  consequently preserved.
* Whenever two periods have no fresh prime factor in
  common, their events are conditionally independent
  given \(\mathcal F\) in each construction. Their
  joint law, even conditional on \(\mathcal F\), is
  then identical. The same holds for a tuple with
  pairwise disjoint fresh supports. The projection
  of an intersection can change when the events
  share a fresh prime. It is important to distinguish
  this from multiplying the individual projections.

For singleton strikes the alignment in fact minimizes
the union over all choices of the fresh residues
at fixed exterior residues. To see this, change one
fresh prime at a time. For each fixed assignment
of all other coordinates, each event on the remaining
prime-power coordinate is empty, full or a single
congruence class modulo a power of that prime.
Replacing each such class by the class of zero makes
the nonempty classes nested. Their union then has
the largest individual size, a lower bound for any
arrangement. Average over the other coordinates and
repeat for each fresh prime. The bound below also
handles several atoms without assuming optimality.

## A finite bound for the aligned union

Put \(C=8kJ(\log A+1/(A\log Y))\). For any
\(\mathcal H\) as above the constructed model satisfies
\[
 \boxed{\displaystyle
 \Pr\!\left(\bigcup_{p\in\mathcal P}E'_p\right)
 \le(1+C)\exp\!\left(-\frac{h}{32(k+1)}\right).}
 \tag{1}
\]
For a sharper finite calculation one can use the two
Bernoulli tails in the proof directly.

Let \(Z\) count the fresh primes where \(X\bmod\ell\)
is in \(\{0,\ldots,k-1\}\). Unconditionally its law is
the sum of independent Bernoulli variables with
parameters \(k/\ell\). Given any nonempty \(E'_p\),
every fresh coordinate with \(\ell\mid p-1\) contributes
one. Indeed \(\ell>J\) makes this equivalent to
\(\ell\mid t_p\). All other fresh coordinates remain
independent with the original parameters. Conditioning
on the identity of a struck atom does not change this
description.

For \(r\) a unit modulo \(M\), write \(f_r(s)\) for
the probability that this forced sum is below \(s\)
when exactly the primes with \(\ell\mid r-1\) are
forced. Then for any real threshold \(s\),
\[
 \Pr\!\left(\bigcup_p E'_p\right)
 \le\Pr(Z\ge s)+\sum_{p\in\mathcal P}q_p f_{p\bmod M}(s).
 \tag{2}
\]
All \(p\) in the range are coprime to \(M\).
For \(v\ge Y\), Brun–Titchmarsh gives
\(\pi(v;M,r)\le4v/(\varphi(M)\log v)\) since
\(M\le\sqrt v\). Partial summation gives, for every
such class,
\[
 \sum_{\substack{Y<p\le Y^A\\p\equiv r\bmod M}}\frac1p
 \le\frac4{\varphi(M)}
          \left(\log A+\frac1{A\log Y}\right).
\]
Using \(q_p\le kJ/(p-1)\le2kJ/p\) thus bounds the
second term in (2) by \(C\) times the uniform unit
average of \(f_r(s)\). This holds for any selection
of the primes in the interval.

Under that unit average the forcing decisions are
independent, with probability \(1/(\ell-1)\) at each
\(\ell\). The average is therefore \(\Pr(Z_*<s)\)
for an independent Bernoulli sum with parameters
\[
 b_\ell=\frac{k}{\ell}+\frac{1-k/\ell}{\ell-1}.
\]
For singleton strikes \(b_\ell=2/\ell\) exactly.
In general \((k+1/2)/\ell\le b_\ell\le(k+1)/\ell\)
because \(\ell>2k\). We have proved the finite estimate
\[
 \Pr\!\left(\bigcup_p E'_p\right)
 \le\Pr(Z\ge s)+C\Pr(Z_*<s). \tag{3}
\]
At \(s=(k+1/4)h\) each tail is at least \(h/4\)
away from its respective mean. The upper Chernoff
exponent for the first is at least
\((h/4)^2/(2s)\) and the lower-tail exponent for
the second at least \((h/4)^2/(2(k+1)h)\). This
proves (1).

## Covariance and a contrasting model with the same records

Take all primes in the range, \(t_p=p-1\) and one
strike per prime. As \(Y\) tends to infinity choose
all primes in
\[
 R=\exp(\sqrt{\log\log Y})<\ell\le\sqrt{\log Y}
\]
for \(\mathcal H\), for sufficiently large \(Y\).
Then \(\log M\le\sqrt{\log Y}\log\log Y=o(\log Y)\),
and the prime reciprocal estimate gives
\(h=\tfrac12\log\log\log Y+O(1)\to\infty\).
These fresh coordinates eventually avoid every
fixed set of primes. Choose \(A=e^h\). By Mertens'
theorem the total marginal mass is
\[
 \lambda=\sum_{Y<p\le Y^A}\frac1{p-1}
         =\log A+o(1)=h+o(1).
\]
The error follows by taking the difference of the
prime reciprocal sums at the two endpoints and
charging \(O(1/Y)\) for replacing \(1/p\).

First translate each singleton by an independently
chosen uniform residue of its period. Averaged over
the translations, every pair covariance under the
uniform exponent law is zero. This follows by
conditioning on the exponent before averaging the
two translations. Hence there exists a fixed
realization with nonpositive sum of pair covariances.
For that model let \(N=\sum_p\mathbf1_{E_p}\). Then
\(\mathbb EN^2\le\lambda^2+\lambda\), so
Cauchy–Schwarz gives
\[
 \Pr(N>0)\ge\frac{\lambda}{1+\lambda}\longrightarrow1.
\]
Apply the alignment to this same realization. By (1)
the new union probability \(\rho=\Pr(N'>0)\), where
\(N'=\sum_p\mathbf1_{E'_p}\), tends to zero because
\(C=O(h)\). The individual projections listed above
are identical. Yet \(\mathbb E N'=\lambda\) still,
so another application of Cauchy–Schwarz gives
\[
 2\sum_{p<r}\operatorname{Cov}(\mathbf1_{E'_p},\mathbf1_{E'_r})
 \ge\lambda^2(1/\rho-1)-\lambda .
\]
Thus the sum of the off-diagonal covariances grows
faster than \(\lambda^2\), despite the unchanged
periods and all the exterior data. With fixed \(A>1\)
the same argument gives a divergent covariance sum
at fixed limiting mass \(\log A>0\), with the first
model's union bounded below by a positive constant.

Only pairs sharing a fresh prime could have changed.
For each \(\ell\in\mathcal H\) the same reciprocal
progression bound gives
\(\sum_{p:\ell\mid t_p}q_p\le C/(\ell-1)\).
The sum of the products of marginals of all possibly
changed pairs is at most
\[
 \frac12\sum_{\ell\in\mathcal H}
       \left(\sum_{p:\ell\mid t_p}q_p\right)^2
 \le\frac{C^2}2\sum_{\ell>R}\frac1{(\ell-1)^2}
 =O(C^2/R)=o(1).
\]
Their intersections can be much larger than the
products. Small product-weighted overlap alone
cannot justify dropping such pairs from a second
moment calculation.

## Small-scale falsification protocol

* Take \(Y=9,A=2,\mathcal H=\{3\}\) and singleton
  strikes at \(0\bmod12\) and \(4\bmod36\) for
  \(p=13,37\). Enumerate all 36 exponents and the
  four exterior classes modulo 4. Both sets of
  individual conditional functions must agree
  before and after alignment. The union changes
  from \(1/9\) to \(1/12\). The pair covariance
  changes from \(-1/432\) to \(11/432\).
* For \(p=199,\ t_p=198,\ \mathcal H=\{11\}\) use
  the four residues \(0,18,36,54\). Each projects
  to zero modulo 18. Codes \(0,1,2,3\) must
  preserve all four atoms and their projection.
  Assigning the same code to all four collapses
  the set, a negative control.
* For a small product of two or three fresh primes,
  enumerate all its units and compare the distribution
  of the forced sum averaged over units to an
  independent convolution with probabilities
  \(b_\ell\). Check every threshold. Also enumerate
  intersections of two events whose fresh supports
  are disjoint and verify that their conditional
  joint law given the exterior is preserved.

Any disagreement rejects the claimed finite identity
or implementation. The asymptotic examples use a
uniform exponent over a full CRT period. A short
consecutive interval can miss or overrepresent the
aligned classes. A stronger conclusion about actual
quartics would need arithmetic information about
their relative strike phases at the shared primes.

Additionally minimize the union by exhaustive search
for singleton periods 12, 18 and 30 using fresh primes
3 and 5. Check every exterior assignment as well as
all 405 fresh alignments per assignment. Use periods
12 and 40 for disjoint supports, including a test with
two atoms. For the forced sums use \(k=1,2,4\) on
\((3,5,7),(5,7,11),(11,13)\) respectively. Compare
direct enumeration of pairs of units and exponents
to rational convolution. Budget one local CPU second
for the finite checks. No candidate tests or new labels.

## Finite replay

The [exact enumeration](prime_norm_window_wheel_quarticaligned.py)
reproduced both unions and covariances. On the four
exterior classes modulo four every individual strike
probability agreed. At period 198 the new residues
were \(0,36,90,144\). The negative control left only
zero. Both disjoint-support tests preserved their full
conditional joint histograms.

All 6,480 assignments of three singleton residues
were checked on the 180-element common period using
integer bitsets. Alignment attained the minimum for
all 16 exterior assignments. The union minima were
\(11/90,13/90,7/45,29/180\), each four times.

The forced-sum counts agree with the convolution at
all thresholds, including the two endpoints.

| Fresh primes | \(k\) | Unit and exponent pairs | Counts from zero upward |
|---|---:|---:|---|
| 3, 5, 7 | 1 | 5,040 | 720, 2208, 1728, 384 |
| 5, 7, 11 | 2 | 92,400 | 18225, 41193, 27559, 5423 |
| 11, 13 | 4 | 17,160 | 6237, 8244, 2679 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_quarticaligned.py
~~~

The run used .06 CPU and .08 wall seconds on one
Apple M4 thread, peak RSS 16,744,448 bytes. No GPU
or cloud. These exact finite checks and the abstract
asymptotic obstruction provide no measurable enrichment
on the [633 real rows](prime_norm_window_wheel_quarticshiftdual.md).
Keep the 304,639.45-year projection at .500083251,
including the independent proof. Look for actual
paired quartic roots beyond TF18 that force the same
value of the common residual shift, and check the
maximum gain that these coincidences could generate.
