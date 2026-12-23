# Integer pairs behind a signed address

## Protocol · 2026-12-19

For \(y=2^h m\), odd \(m\) prime to five and \(h\ge1\), compare
the full [odd matrix list](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md)
and its distinct rows on the actual integer shell at \(2^h\).
Before taking any parity, predict a vector multiplicity of
\(\prod(2j+1)\) on the split part of the vector content for
the character of minus five. Predict a distinct row and seed
pair per positive representation by \(u^2+5v^2=2N\), with
\(N=2y^2-x^2\). Compare with the target representations by
\(2z^2+5w^2=N\), and seek an exact correction at common
primes. Test the entire ordered-pair bijection via the binary
branches, not just the resulting counts.

Use \(m=1,3,7,9,11,13,17,19\) then
\(21,23,27,29,33,39,49,77\) at heights one through four
with \(y\le640\). Include repeated and mixed primes, both
characters and negative signed coordinates. Require agreement
on all vectors, coordinates and signed bins through six
address bits, with and without seven. Controls assign unit
matrix multiplicity or identical coordinate counts.
Reject each formula on its first discrepancy. Use one
low-priority core. Bound worst-case support from the divisor
product and estimate the probability of a nontrivial ratio
on the [unforced 55M draws](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md).

### Additional support check

The first small-divisor estimate used the shorter variable
and all prime divisors. It gave a \(2^{512}\) support cap
at failure below \(2^{-32}\). Test whether counting inert
prime copies in pairs, assigning split valuations to the
two linear factors, and using the three real characters
modulo forty permits a \(2^{240}\) cap at failure below
\(2^{-33}\). Check the exponent and Euler-product constants
only. No larger shell enumeration.

## Three integer counts

Write \(S_y\) for the integer shell \(2z^2+x^2+5w^2=2y^2\)
with all coordinates one modulo four. Let \(y=2^h m\),
\(h\ge1,\ (m,10)=1\). For \(x=1\bmod4,\ N=2y^2-x^2>0\)
put
\[
 \alpha_p=\left(\frac{-5}p\right),\qquad
 \beta_p=\left(\frac{-10}p\right),\qquad
 j_p=v_p(\gcd(m,x)).
\]
Here \(N=7\bmod8\) and \(5\nmid N\), since two is a
nonsquare modulo five.

**All matrices.** In the complete normalized matrix sum
\(T_m S_{2^h}\) the multiplicity of a target point
\((z,x,w)\in S_y\) is
\[
   \boxed{\prod_{\substack{p^j\parallel\gcd(z,x,w)\\
                            \alpha_p=1}}(2j+1).}                \tag{1}
\]
All other points have multiplicity zero. Indeed, let \(P_p\)
sum the neighbors and \(s\) denote the signed scalar
\((-1)^{(p-1)/2}pI\). At a base \(Y\) prime to \(p\), the
[matrix recurrence](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md)
and [shell recurrence](quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.md)
give as formal series of measures
\[
 \begin{aligned}
 \sum_{a\ge0} T_{p^a} S_Y t^a
    &=\frac{1+st}{1-P_pt+ps^2t^2}S_Y,\\
 \sum_{a\ge0} S_{p^aY}t^a
    &=\frac{1-\alpha_p st}{1-P_pt+ps^2t^2}S_Y .
 \end{aligned}
\]
The ratio of numerators is one for \(\alpha_p=-1\)
and \(1+2\sum_{j\ge1}s^jt^j\) for \(\alpha_p=1\).
At distinct primes the matrices factor uniquely into
blocks in fixed prime order, and the scalars commute with
all blocks. Each eligible division of a vector by \(s^j\)
preserves the normalized signs. Its odd content divides
\(m\) by the norm, giving (1). In contrast, the number
of matrices giving a particular row has the analogous
weight with the row content and \(\beta_p\).

**Distinct rows.** Let \(A(x)\) count pairs consisting
of one distinct odd row \((t,b,s)\in\mathcal R_m\) and
one point \((z_0,x_0,w_0)\in S_{2^h}\) with
\(2tz_0+bx_0+5sw_0=x\). Let \(R(x)\) count points
of \(S_y\) at \(x\). Then before reduction modulo two,
\[
 \begin{aligned}
 A(x)&=\#\{u,v>0:u^2+5v^2=2N\}
       =\tfrac12\prod_{p^\nu\parallel N}\sum_{i=0}^\nu\alpha_p^i,\\
 R(x)&=\#\{z,w>0:2z^2+5w^2=N\}
       =\tfrac12\prod_{p^\nu\parallel N}\sum_{i=0}^\nu\beta_p^i .
 \end{aligned}                                                \tag{2}
\]
To see the first bijection, pull back the row over the
unique \(h-1\) binary steps of its seed. The
[dual fold](quadratic_line_radius_strip_singular_grid_cmspinoddfold.md)
gives a unique \((a,b,c)\) with \(2a^2+b^2+5c^2=y^2\)
and \(x=a+(b+5c)/2\). These are the oriented odd triples
for \(h\ge2\) and doubled odd-multiplier rows for \(h=1\).
Set \(r=(a-c)/2,\ s=(b-c)/2\). Then
\[
   x=4c+2r+s,\quad N=12r^2-4rs+7s^2,\qquad
            2N=(2r+3s)^2+5(2r-s)^2 .
\]
Take absolute values of the two last coordinates. Conversely
both positive coordinates must be odd. Choose signs \(u,v\)
with \(u=v\bmod4\), leaving two joint signs. Their squares
differ modulo sixteen since \(2N=14\bmod16\). Thus
\(s=(u-v)/4\) is odd and \(r=(u+3v)/8\) integral.
Exactly one joint sign gives \(x=2r+s\bmod4\). Recover
\(c=(x-2r-s)/4,\ a=c+2r,\ b=c+2s\).
From \(N+(2r+s)^2=16r^2+8s^2\) and \(N+x^2=2y^2\)
one has \(8c=8-2y^2\bmod16\). This gives the required
odd or even type, including \(h=1\).

For the products in (2), the fields of discriminants
\(-20,-40\) both have class number two. Their reduced
forms are \([1,0,5],[2,2,3]\) and \([1,0,10],[2,0,5]\)
respectively. Neither principal form represents seven
modulo eight. Multiplication by the nonprincipal prime
above two therefore sends each ideal of norm \(N\) to
a principal ideal of norm \(2N\), and every principal
ideal of that norm arises once. Each has two unit signs.
In the second field the first coordinate is even and
dividing the norm by two gives \(2z^2+5w^2=N\).
In either field there are four sign choices and no zero
coordinates. Taking the prime-power ideal counts gives
the displayed products.

**Common coordinates.** Every prime of \(N\) with
\((2/p)=1\) has \(\alpha_p=\beta_p\). At a prime with
\((2/p)=-1\) the norm forces \(v_p(N)=2j_p\), by
dividing out the common power of \(p\). Consequently
\[
   \boxed{\displaystyle A(x)=R(x)
       \prod_{\substack{p\mid\gcd(m,x)\\(2/p)=-1}}
          \frac{1+(1+\alpha_p)j_p}{1+(1+\beta_p)j_p}.}        \tag{3}
\]
The two supports are identical. The counts are equal
whenever the coordinate and multiplier are coprime.
All factors in the correction are ratios of odd integers.
These statements apply coordinate by coordinate before
any strike, and hence to any retained subset of a
signed address. The number of distinct active rows or
distinct active seeds is at most the active pair count.

## Uniform support bound

For \(N<2^H,\ H=332981295\), either count in (2) is
at most the product of \(\nu+1\) over primes with the
corresponding character positive. A small explicit
bound uses \(L=120120=8\cdot3\cdot5\cdot7\cdot11\cdot13\).
Either character is positive in 11,520 of its reduced
classes. At most three further prime divisors of \(L\)
are eligible. For \(p\ge(3/2)^{27}\), every increment
after the first in \(\log_2(\nu+1)\) costs at most
\((\log_2 p)/27\). The first has excess at most
\((1-(\log_2p)/27)_+\). The sum of this last decreasing
function in a reduced residue class is bounded by one
plus its integral from zero to \(2^{27}\) divided by
\(L\). For the smaller primes, all below \(L\), use
\((\nu+1)2^{-\nu/27}\le27\) by grouping exponents into
blocks of 27. Thus a positive count has binary logarithm
at most
\[
  \frac H{27}+11520+
  \frac{11520\cdot2^{27}}{27L\log2}+6(11520+3)
                          <13101238 .
\]
There are fewer than \(2^{25}\) selected offsets in one
scheduled root and fewer than \(2^{27}\) across either
whole schedule. This gives a uniform \(2^{13101263}\)
upper bound for pairs in one root. The population below
allows a much smaller probabilistic bound.

## When the common correction matters

Use the [unforced draws](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
with \(M=54999925,\ U=108648096,\ B=2^{20},\
R_0=110745323,\ C\) the odd primorial through \(B\).
Here \(y=2^{d/2}(2^{R_0+1}-Cu)\), and at every slot
the slope of \(x\) in \(v\) is \(45\cdot2^d\).
The two independent variables have lengths \(2^U,2^M\).
Every odd prime of \(m\) exceeds \(B\). We use at most
113,887,511 selected slots across all groups in either
schedule, before the optional seven strike.

For inert primes above \(B\), each of the two possible
signs of \(\alpha_p\) occupies 5,760 reduced classes
modulo \(L\). Within either sign, summing \(p^{-2}\)
over integers in those classes gives the upper bound
\[
       \sigma=5760(B^{-2}+(LB)^{-1})
\]
by the first term and an integral. Through \(2^{128}\),
the chance that one prescribed prime divides both
coordinates is bounded by its inverse square times
\(1+2^{-125}\). This factor also works jointly for two
such prime factors with repetition, by the two unit
slopes and a modulus at most \(2^{256}\). For primes
above \(2^{128}\), condition on \(u\). There are at
most \((R_0+1)/128\) such factors, each hitting \(x\)
with probability at most \(2^{-128}+2^{-M}\).
Write \(E\) for this last union bound.

The per-slot probability of an unequal count is at most
\((1+2^{-125})2\sigma+E<1.02\cdot10^{-7}\), giving
**at most 11.610 unequal slots in expectation** across
all groups. For the ratio to lie outside \([1/3,3]\)
requires two factors with repetition of the same sign.
Charge two distinct primes by \(\sigma^2/2\) and a
repeated one by \(\sigma/B^2\) for each sign. Thus
simultaneously on every subset of slots,
\[
     \tfrac13\sum R(x)\le\sum A(x)\le3\sum R(x)
\]
except with probability at most
\[
 113887511\,\big((1+2^{-125})(\sigma^2+2\sigma/B^2)+E\big)
                       <2.959\cdot10^{-7}.
\]
No hypothesis on genuine prime counts enters these bounds.

## A fractional moment of the whole support

On either schedule, over the same draws,
\[
       \boxed{\displaystyle
       \Pr\left(\sum_{\rm selected\ slots}\max(A(x),R(x))
                         >2^{240}\right)<2^{-33}.}             \tag{4}
\]
All adaptive descendants are covered by counting the slots
of every root in advance. The maximum also bounds the number
of **distinct** occupied pairs for the whole root. Slot
dependence within a draw is unrestricted.

### A shorter first estimate

Let \(X_0=2^{M-128}\) and \(\lambda_0=(\log_2 X_0)/H\).
Order the individual prime copies \((p,j)\) of \(N\),
\(1\le j\le v_p(N)\), by decreasing
\(\log((j+1)/j)/\log p\). The product of the first
copies fitting \(X_0\) has divisor count at least
\(\tau(N)^{\lambda_0}/2\). Indeed taking a fraction
\(\lambda_0\) of every copy fits the log budget, and
the sorted fractional prefix maximizes gain by exchanging
weight toward larger ratios. Rounding down loses at most
the factor two of the next copy. Therefore
\[
  \tau(N)^{\lambda_0}\le2\#\{d\mid N:d\le X_0\}.
\]
For each such odd \(d\), the CRT probabilities have
relative inflation below \(1+2^{-125}\). At \(p^e\)
split for two, the complete probability is at most
\((e+1)/p^e\) by allocating the two linear factors.
This also covers \(p\le B\), with at most two roots.
At inert primes the probability is zero through \(B\)
and otherwise \(p^{-2\lceil e/2\rceil}\). The inert
Euler multiplier is bounded by
\(\prod_{p>B}(1+2/(p^2-1))\le(1+1/B)^2\)
using \(\prod_{n>B}(1-n^{-2})^{-1}=1+1/B\).
For the split part use the larger sum
\[
 \sum_{\substack{d\le X_0\\d\text{ odd}}}
       \frac1d\sum_{r\mid d}\chi_8(r)
             \le1+\tfrac12\log X_0,\qquad \chi_8(p)=(2/p).
\]
In fact the coefficients are nonnegative and equal the
divisor counts at split-only indices. After interchanging
the two factors, each partial sum of \(\chi_8(r)/r\)
is at most one by partial summation of the periodic
character. The remaining odd harmonic sum gives the bound.
The expected number of truncated divisors is thus below
19,084,967, so the sum of fractional moments is below
\(2^{52}\). By subadditivity of the power and Markov,
\(512\lambda_0>84\) proves the first estimate.

### Using the full second interval

Now put \(X=2^{U-128},\ \lambda=(\log_2 X)/H\).
Call the part of \(N\) supported through \(B\) its
frozen part. Except with probability \(2^{-116}\)
per slot this part is at most \(2^{4096}\). Indeed,
on failure there is a frozen divisor between \(2^{4096}\)
and \(2^{4116}\) by multiplying one prime at a time.
All such primes are split and at least seven. Conditional
on \(u\) the union bound on divisibility by these \(d\)
costs at most
\[
  2\cdot2^{-4096/20}
       \prod_{7\le p\le B}\left(1+\frac4{p-2}\right)
     \le 2^{1-4096/20}\exp(4(1+\log B))<2^{-116}.
\]
Here each prime power has at most two roots, the finite
interval costs at most a factor two, and \(p^{1/20}\le2\).

Both counts in (2) are at most
\[
 D(N)=\prod_{\substack{p^\nu\parallel N\\
      \chi_8(p)=-1\ \text{or}\ \chi_8(p)=\alpha_p=1}}(\nu+1).
\]
In the previous prefix argument retain only these primes.
At inert primes group the \(2j\) copies into \(j\) pairs.
Each pair now weighs \(2\log p\) and the \(i\)-th pair
gains \(\log((2i+1)/(2i-1))\). These ratios are decreasing,
and the rounding loss for one item is at most three.
For a divisor \(d\) with even inert exponents let
\(w(d)=2^{\#\{p\mid d:\chi_8(p)=-1\}}\).
The sum of these weights over allowed divisors of a
prefix with \(j\) pairs at an inert prime contributes
\(1+2j\). Thus on a good slot,
\[
       D(N)^\lambda\le3
        \sum_{\substack{d\mid N,\ d\le X\\d\ {\rm allowed}}} w(d),
\]
where allowed divisors use just the indicated primes, even
inert exponents and frozen part \(d_0\le2^{4096}\).

For the nonfrozen part of \(d\), allocate the \(e\) required
powers at each split prime between the two lifted lines.
An allocation \(j,e-j\) forces \(p^{\min(j,e-j)}\mid x\)
and fixes \(y\) in one residue modulo \(p^{\max(j,e-j)}\)
given \(x\). At an inert prime both variables must be
divisible by \(p^{e/2}\). Impose the frozen roots on
\(x\) with \(u\) fixed modulo \(d_0\) if necessary.
More precisely, first partition \(u\) into its classes
modulo \(d_0\). Within each class the \(x\) conditions
are now fixed, with total modulus at most
\(d_0\sqrt{d/d_0}\le2^{4096}\sqrt X\le 2^{M-128}\).
For each resulting \(v\), the remaining condition on \(u\)
joins its original class by CRT to give one residue of
modulus at most \(d\le2^{U-128}\). Summing over the
original \(d_0\) classes gives at most
\((1+2^{-128})^2\) times the complete probability.
This partition matters since frozen prime powers need
not divide \(C\). The complete density is bounded by
\(d^{-1}\prod_{p^e\parallel d,\ \chi_8(p)=1}(e+1)\).

### The smaller harmonic sum

The inert Euler multiplier, including \(w\), is again
at most \((1+1/B)^2\). For the other primes we require
both \(\chi_8(p)=1\) and \(\alpha_p=1\). Put
\(s=1+1/(2\log X)\). Use the four real Dirichlet
characters on the units modulo forty given by
\(1,\chi_8,\alpha,\beta=\chi_8\alpha\), extended by
zero elsewhere. The split sum is bounded by
\[
 \sqrt{\mathrm e}\prod_{\chi_8(p)=\alpha_p=1}
                   (1-p^{-s})^{-2}
         \le \sqrt{\mathrm e}\,
            \left(\prod_{\chi} L(s,\chi)\right)^{1/2}.
\]
The factor \(\sqrt{\mathrm e}\) bounds \(d^{s-1}\)
for \(d\le X\). At the retained primes the four Euler
factors coincide, and elsewhere their product is
\((1-p^{-2s})^{-2}\) or one. The principal series is
at most \(1+1/(2(s-1))=1+\log X<2^{27}\) by the odd
integer sum. Each of the other characters has eight
positive entries per period and mean zero. Its partial
sums are at most eight and also bounded by the number
of units seen. Partial summation therefore bounds each
series by the reciprocal sum of the first eight units
\(1,3,7,9,11,13,17,19\), which is below two.
Including the inert and CRT factors gives an expected
truncated weight below \(2^{16}\).

Set the contribution of failed frozen slots to zero
temporarily. The sum of the fractional moments over
the remaining slots is below \(2^{27}\cdot3\cdot2^{16}\).
Since \(240\lambda>78.3\), subadditivity and Markov
give (4) even after adding \(2^{27-116}\) for the
discarded cases.

## Replay and implications

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddinteger.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddinteger.py)
covered 32 then 30 whole shells. All 7,184 matrix images
gave the predicted multiplicities on 5,060 target vectors,
935 with nonunit multiplicity. All 6,192 distinct row/seed
pairs matched the positive binary representations without
duplication. The two coordinate counts agreed with both
ideal products and (3) on 6,592 signed labels including
3,280 negative coordinates. Pair counts exceeded target
counts on 432 labels and fell short on 115. All 15,748
bin parities passed. The first run then failed a wheel
count because a prime-only Legendre symbol was called
on composite residues. Applying reciprocity with denominator
five and replaying passed. The longer-divisor arithmetic
was checked separately and is included in the current
script. The two full runs and additional check took
**.79 M4 CPU seconds**, .83 summed wall, peak RSS
25,083,904 bytes. No production powers, fitting, GPU or
cloud.

For the [unstruck 28-answer plan](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
at TF36 there are 6.31727–7.23562 T4-days per answer
after setup, terminal sieve, proof, independent replay
and reserve. Even \(10^{15}\) visits per second permits
fewer than \(2^{70}\) visits per answer. The full pair
list has size at least \(y/2>2^{166490645}\).
Equation (4) quantifies the sparsity of the addressed
part. Its upper bound still exceeds this visit allowance,
and it gives no procedure for locating the occupied
pairs. All probabilities here concern the unforced
draws only. No prime moments or parity throughput have
been verified by these checks.
