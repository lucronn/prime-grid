# Occupied finite positions after the shallow sieve

## Protocol · December 20, 2026

The [joint walk](prime_norm_window_wheel_quarticjointbox.md)
visits low prefixes even when no point survives. Could
a sparse list of the actual surviving pairs be cheap?
Test the prime-researcher agent's proposed positive-row
construction. Seek a stronger lower bound for **coprime**
pairs surviving trial primes through \(2^{18}\) and the
Jacobi gate at three. The results must be about distinct
positions within the finite prefix on the actual signed
classes. A representation alone gives no odd-parity or
primality guarantee.

* First reproduce the simple parabola at heights 8, 9,
  10, testing every physical positive multiplier and both
  sign choices when allowed. The agent found 8,574 raw
  pairs in the restricted windows and a hit only at
  height ten with positive cubic sign. Require a closed
  formula for the index and prove the endpoint excluded.
* For every physical \(v>0\), try the higher construction
  \(P=b+z,\ Q=b^3/4-3b^2 z/4,\ A=(v-3b^4/4)/2\),
  \(x=1-XP^2/2+A X^2,\ y=\sqrt X(P+XQ)\).
  Select dyadic scalings from \(a\bmod6\) to force
  the cubic sign by one odd cube congruence. Test
  the modified nearest \(B\) coprime to six and require
  \(|A|<.52\). Verify monotonicity in the free parameter
  and the finite disk, integrality, sign and index
  directly. Use \(a=540,\ldots,545,622,623\) for
  comparison with the agent and fresh \(a=720,\ldots,725\).
  Test first, second, middle and last admissible values
  per row when available. Use both sign errors and
  perturbations of the cube phase as negative controls.
* To retain primitive terms, bound the common odd primes
  by a single nonzero resultant and at most one forbidden
  class per prime. To retain the shallow sieve, exclude
  roots of an integral quartic and choose a good class
  at three directly. Check the complete local assertions
  by enumeration through 97 on the fresh exponents.
  Use an explicit Bonferroni bound on the number left.
  Require at least \(2^{\lfloor a/6\rfloor-132}\) distinct
  positions in **every** positive signed row on the
  26-bin strip. Price literal storage and compare with
  the endpoint-only alternative. Reject any claim about
  the negative rows, the endpoint, or the final parity
  without its own proof.

One low-priority M4 thread. All coordinate calculations
use small instances or symbolic bounds. No target test,
cloud, GPU, fitting, or prediction from the toy labels.

### Refinement fixed after the initial check

The first construction passed with the budgeted .52
bound and gave \(2^{\lfloor a/6\rfloor-111}\) after
a crude sieve. Test the agent's shorter dyadic denominators
\(L=(10,11,8,9,9,10)\) indexed by \(a\bmod6\) with
\(z\le\sqrt X/32\). Permit \(|A|<.90\), require
\(|x|<.901X^2,\ |y|<.424X^2\), monotone norm,
and less than .992 of \(X^4\) throughout. Check the
full period arithmetic including the sample at the
last allowed parameter. On each residue use all
positive rows at exponents 810 through 815. Tighten
the sieve using inert primes and products over dyadic
intervals. Test an order-21 Bonferroni debit giving
at least \(2^{\lfloor a/6\rfloor-67}\) positions.
Retain both sets of controls.

### Deeper restriction fixed after the refined sieve passed

An objection to a shallow support bound is that the
physical schedule screens much deeper. Repeat the
density estimate at every planned depth up to 61
by proving a bound at 61. Also test the theoretical
cutoff \(2^{50000}\) using dyadic intervals and an
odd Bonferroni truncation of order 265. Require
\(2^{\lfloor a/6\rfloor-170}\) surviving positions at
the larger cutoff including integer rounding errors.
Use a product with only eight numerator and denominator
factors for the extra intervals. Never generate this
list of primes. Check the product identity independently
at small depths and compare to direct local counts.

## Result

For every exponent in the 26 bins and every one of the
318 positive-multiplier rows there are at least the
following numbers of **distinct** indices \(0\le n<X/4\)
in the actual normalized class. Each has an explicit
coprime pair, with positive odd first coordinate and
positive second coordinate divisible by four. Its norm
\(1+vX^2+tX^3+4X^3n\) passes the Jacobi gate at three
and has no prime divisor through the indicated cutoff.

| Cutoff | Lower bound as a function of \(a\) | At the smallest exponent |
| --- | ---: | ---: |
| \(2^{18}\) | \(2^{\lfloor a/6\rfloor-67}\) | \(2^{13841300}\) |
| \(2^{61}\) | \(2^{\lfloor a/6\rfloor-84}\) | \(2^{13841283}\) |
| \(2^{50000}\) | \(2^{\lfloor a/6\rfloor-162}\) | \(2^{13841205}\) |

These are occupied positions **before** adding all
representations modulo two. An explicit list of such
positions or pairs is prohibitive. All the displayed
witnesses lie strictly before the terminal coefficient,
so a method computing only that coefficient can bypass
them. No prime count or label follows from this bound.

## A smaller construction and its limitation

Take \(y\) a multiple of four between \(\sqrt v X\)
and \(\sqrt{v+1}X\), excluding the left endpoint,
and \(x=|1+(vX^2-y^2)/2|\). Then
\[
 x^2+y^2=1+vX^2+(vX^2-y^2)^2/4 .
\]
To hit the signed class, the last term must have
two-adic valuation \(3a\). This requires \(4\nu_2(y)=3a+2\)
since \(vX^2\) has higher valuation than the needed
difference. Hence \(a=4k+2\) and \(t=1\) by the odd
square residue modulo four. Write \(X=4U^4,\ U=2^k\),
\(y=2^{3k+2}u\) with \(u\) odd. Then
\[
       4n=(u^2-vU^2)^2-1.
\]
The difference inside the square is positive and at most
\(U^2\), giving strictly increasing positions below
\(X/4\). Even without the window, reaching \(X/4\)
would require \(X+1\) square, impossible for \(a\ge4\)
by factoring consecutive even neighbors of its odd root.
The first check found exactly 16 such hits among 8,574
pairs at heights 8, 9, 10, all at ten with positive sign.

## Construction for both signs and every physical exponent

The prime-researcher agent proposed the following curve.
Let \(e=a\bmod2\). Choose
\[
 L=(10,11,8,9,9,10)_{a\bmod6},\qquad
 k=(a-5L+e-4)/3,\qquad w=4+6L-3e .
\]
Here the list is indexed from zero, and \(k\) is integral.
Choose \(B\) nearest to \(2^{L-e/2}(4v/3)^{1/4}\)
among positive integers coprime to six. The gap is at most
two. Put
\[
 b=2^{e/2-L}B,\quad z=2^{k+e/2}h,\quad
 P=b+z,\quad Q=(b^3-3b^2z)/4,\quad A=(v-3b^4/4)/2 .
\]
Take positive odd \(h\le2^{(a-e)/2-k-5}\). The coordinates
before taking absolute values are
\[
 x=1-XP^2/2+AX^2,\qquad y=\sqrt X(P+XQ).
\]
There is no numerical square-root calculation. With
\(W=\sqrt X b=B2^{(a+e)/2-L}\) and
\(U=\sqrt X P=W+2^{(a+e)/2+k}h\), these become
\[
 x=C-U^2/2,\quad y=J U+W^3,\quad
 C=1+vX^2/2-3W^4/8,\quad J=1-3W^2/4 .
\]
Thus \(x\) is odd, \(4\mid y\), and all quantities
in these last formulas are integral.

### Locating the signed class

The exact identity is
\[
 x^2+y^2=1+vX^2+X^2(bz^3+z^4/4)
                 +X^3(Q^2-AP^2)+A^2X^4 .
\]
The linear and quadratic terms in \(z\) in
\(P^4/4+2PQ\) cancel. After subtracting \(1+vX^2\)
and dividing by \(X^3\), the only remaining terms
modulo four are \(bz^3/X+7b^6/16-vb^2/2\).
Indeed \(z^4/(4X)\) has valuation
\(4k+2e-2-a\ge2\), the nonconstant terms of \(Q^2-AP^2\)
have valuation at least \(k-5L-4\ge2\), and \(A^2X\)
has valuation at least \(a-8L-6\ge2\).
These bounds also suffice at the smallest test height 540.
Clearing the power of two leaves
\[
 B h^3+7B^6-vB^2\,2^{3+4L-2e}
       =t\,2^w\bmod 2^{w+2}.
\]
There is exactly one odd class of \(h\) because the
right side after moving the constant is odd and cubing
permutes the odd units. Both physical signs work.

### Size and distinctness

Write \(\beta=(4v/3)^{1/4}\). Then
\(|b-\beta|\le1/128,\ 1<b<17/4\), and
\[
 |A|\le(3/2)(17/4)^3/128<.90,\qquad
 |A|\le(3/2)(b+1/128)^3/128<b^3/80 .
\]
In the allowed range \(2^{159}<z\le\sqrt X/32\)
for the physical exponents. Substitution gives
\(|x|<.901X^2,\ 0<|y|<.424X^2\). For example the
largest terms beyond \(A\) in \(x/X^2\) and in
\(y/X^2\) have magnitudes bounded by
\((1/32+b/\sqrt X)^2/2\) and
\(3b^2/128+b^3/(4\sqrt X)+(z+b)/X^{3/2}\).
The norm is below \(.992X^4\), strictly below each
target. Also \(|y|>2X^{3/2}\) since \(Q\) is negative
with magnitude growing at least linearly in \(z\).
The norm therefore exceeds \(1+vX^2+tX^3\). The
derivative of the norm in \(z\) is
\[
 X^2(3bz^2+z^3)+X^3\big((9b^4/8-2A)z-3b^5/8-2Ab\big)>0
\]
by the bounds on \(b,A,z\). Each admissible \(h\)
gives a different normalized index strictly inside
the finite interval.

Before the odd-prime sieve the class supplies exactly
\(T=2^{(a-e)/2-k-5-w-2}\) values. The losses relative
to \(\lfloor a/6\rfloor\) are 53, 55, 44, 46, 48 and
50 bits respectively. These counts alone include
imprimitive and small-divisor cases.

## Keeping coprimality and the sieve

At three, \(W=\pm1,\ x=1-v+U^2,\ y=U+W\) modulo three.
Choose \(U=W\) for \(v=1\bmod3\), and \(U=0\) otherwise.
Then both coordinates are units and their norm is two
modulo three. Since the norm is one modulo four, this
makes the Jacobi symbol at three negative. The new
progression has at least \(\lfloor T/3\rfloor\) terms.

For every remaining odd prime \(p\) the parameter is
a unit-affine change of \(U\) modulo \(p\). The
norm has degree four in \(U\) with leading coefficient
\(1/4\). At most four residue classes are bad. At
\(p=3\bmod4\) there is at most one, since both
coordinates must vanish. If \(J=0\bmod p\) then
\(W\ne0\bmod p\) and \(y\) never vanishes. Otherwise
\(y=0\) determines \(U\) uniquely. Every odd prime
dividing both coordinates divides the fixed integer
\[
 R=16CJ^2-8W^6
   =(1+AX^2)(4-3Xb^2)^2-8X^3 b^6 .
\]
It equals 16 modulo 32 and has absolute value below
\(2^{4a+18}\) by the bounds above. Thus after screening
through any \(2^d\) we need avoid at most one class for
each prime above that cutoff dividing \(R\). The argument
uses its height only.

### Finite lower sieve

For each prime let \(\rho_p\) be its excluded fraction
of residues on the progression after three. For
\(T_0\) consecutive progression terms, CRT gives the
main count on any intersection of distinct primes with
error at most the product of the numbers of excluded
classes. For odd truncation \(m\), inclusion-exclusion
therefore retains at least
\[
 T_0\left(\prod_p(1-\rho_p)-
       \frac{(\sum_p\rho_p)^{m+1}}{(m+1)!}\right)
       -\sum_{j=1}^m\binom{P_0}{j}4^j ,
\]
where \(P_0\) bounds the number of primes in play.
The error in truncating the density product is bounded
by the first omitted symmetric sum by Bonferroni.
Neither random positions nor statistical independence
of an observed sample is assumed.

For \(5\le p\le2^{18}\) the exact prime list and
outward arithmetic at scale \(10^{20}\) give a mass
below 4.878051 and a product above .0029136614.
For \(2^j<p\le2^{j+1}\) each prime divides
\(\binom{2^{j+1}}{2^j}\le 2^{2^{j+1}}\), so the sum
of reciprocals is at most \(2/j\). At TF18 apply
this to common primes only for \(18\le j<27\).
Larger common primes add at most
\((4a+18)/(27\cdot2^{27})\). The total mass is
below 5.8, product above .00110734, using the product
of \(1-2/j\) and one minus the last tail bound.
There are at most 18,501,820 distinct primes using
the 22,998 small ones and the height of \(R\).
With \(m=21\), the omission is below .00005555 and
rounding below \(2^{484}\). Hence the retained count
exceeds \(.00105\lfloor T/3\rfloor-2^{484}>T/2^{12}\)
at \(T\ge2^{500}\).

For \(d=61,50000\), charge **all** the additional
prime restrictions up to \(2^d\). Their mass is at
most \(\sum_{j=18}^{d-1}8/j\). Their product is at
least
\[
 \prod_{j=18}^{d-1}(1-8/j)=
 \frac{10\cdot11\cdots17}{(d-8)(d-7)\cdots(d-1)} .
\]
Remaining common primes add mass below \(2^{-36}\)
at either depth. The total number of primes remains
below \(2^d\), including those beyond the cutoff.
With \(m=265\), rounding is below \(2^{265(d+2)+1}\).
The replay uses rational upper and lower bounds.

| Depth | Mass upper | Product lower | Omission upper | Retained fraction before rounding | Rounding below |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 61 | 14.801 | \(2.7683\cdot10^{-8}\) | \(1.54\cdot10^{-220}\) | \(2^{-26}\) | \(2^{16696}\) |
| 50,000 | 68.538 | \(7.3163\cdot10^{-32}\) | \(1.78\cdot10^{-43}\) | \(2^{-104}\) | \(2^{13250531}\) |

Pay two bits for the progression at three and one
more for rounding. Even the last rounding term fits
under half the remaining main count at the smallest
physical exponent. This proves all three stated bounds.
The last sieve is an analytic stress test only.

## Controls and scope

The [replay](prime_norm_window_wheel_quarticoccupied.py)
uses integer-scaled coordinates and independently solves
the cube class by Newton lifting and by exponentiation.
Changing the cube parameter by two broke the class.
Changing it by \(2^{w+1}\) flipped the sign at every
tested row. All sampled indices increased strictly and
remained below the endpoint.

The initial version uses \(L\) in 10, 11, 12 and
\(h\le2^{\lfloor a/6\rfloor-10}\). Its observed largest
\(|A|\) was .266641. The initial estimate used four
bad classes for every small prime, order 39 and a
single remaining large-prime debit. The mass was
below nine, density product above .0000080125,
omission below \(1.812\cdot10^{-10}\), and rounding
below \(2^{1210}\), giving the weaker 111-bit loss.
The refined coefficients reached \(|A|=.846982\)
and passed the tighter disk bound.

| Version and exponents | Curves | Distinct samples per row summed | Coprime samples |
| --- | ---: | ---: | ---: |
| Initial 540–545, 622, 623 | 2,544 | 9,324 | 8,544 |
| Initial 720–725 | 1,908 | 7,632 | 6,961 |
| Refined 810–815 | 1,908 | 7,632 | 7,014 |

The first heights can have fewer than four sampled
positions after imposing the phase at three. Exhausting
2,012,940 residues at 43,884 prime and curve combinations
on the fresh initial sample gave 1,693 common-root and
4,164 four-root cases, all within their bounds. Of 120
selected full wheel controls, 13 were coprime and survived.
The agent independently checked 504 examples at six
heights, using an alternative nearest-coefficient rule.
All matched the sign, interval, Jacobi and resultant
conditions, with 457 coprime and 79 also passing TF18.
Sample frequencies are descriptive only.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticoccupied.py
~~~

Three parent runs used 5.49 CPU and 5.92 wall seconds on
one M4 thread with peak 57,081,856 bytes. No GPU, cloud or
target verdict. At even one bit per position the TF61
list for one positive row requires at least \(2^{13841280}\)
bytes. The construction relies on \(v>0\) to choose \(b\)
and gives no bound for the other rows. It leaves
cancellation among representations unresolved. Keep the
[269,031.04-year forecast](prime_norm_window_wheel_quarticturn.md)
at .500091001 with zero credited time saving. Next test
whether the entire curve can be summed or excluded directly
at the terminal index, before materializing any position.
