# Repeated prime multipliers in a single Lambert coefficient

## Protocol before testing · December 21, 2026

For the [high-power coefficient](gfn_theta_hecke.md#physical-scope-and-cost)
keep one fixed odd prime l instead of introducing fresh
primes at every level. Let \(K=2^a\) and
\(c(e)=[q^{l^{Ke}}]f_{r,s}\) for nonnegative e.
Look for an exact low-degree Newton polynomial in e,
including the 2-adic period of the resulting sequence.
If a small number of terms suffice the same table may
serve many smooth products. A long period at a single
prime would rule out a universally short Newton table.
The physical 32-bit bases allow only small e, so the
cost of a single low-order coefficient must be addressed
separately.

* Use \(A=\left(\begin{smallmatrix}T&S\\1&0\end{smallmatrix}\right)\)
  from the earlier Hecke calculation. The nth forward
  difference at zero applies the top left entry of
  \((A+I)^{Kn}\). Predict at least \(Kn-1\) units of
  weight loss, including n with many set bits. Compute
  the next graded action of \(B=T+S+1\) at primes
  3, 5, 7, 11 and 13 on the entire filtered basis
  through weight 12. In particular test the shortcut
  that the degree-two part of B vanishes on the
  \(\Delta e_j\) line for all generators. Record
  exceptions and classify any shifts of the power of
  \(\Delta\). Extrapolate a leading term only with
  a mathematical proof. Compare forward differences
  against the full matrix and against \(n(K-1)\)
  as a weaker weight control. Use K of 2, 4 and 8 and
  \(1\le n\le12\). Compare the recurrence with each
  directly fitted Hecke action, trained through q degree
  256 and checked through 1024.
* For a direct control use \(2\le r\le5\), all
  \(1\le s\le 2^{r-1}\) and the same five primes.
  Include every K above and all n with
  \(2^s l^{Kn}\le2^{19}\). Use literal odd divisor
  counts inside the odd-square convolution. Require
  every predicted zero and test sharpness and false
  positives of any proposed equality. Price a literal
  table at shift 48 using exponent arithmetic only.
  No prime labels, accelerator tests or statistical
  fitting of discovery rates.

### Extension after the first controls

The degree-two vanishing failed at 3 and 11. The fit
gave the leading map \(\Delta e_j\mapsto\Delta e_{j-2}\)
there, and zero at 5, 7 and 13. For 3 and 11 every
third n lost its leading term. For 5 and 13 the leading
term survived at every tested n. Require a small finite
certificate for the maps on \(j=2,3,4\), the only possible
shifts by the two filtrations. Independently use direct
divisor sums for these columns and isolate the pivots
through q degree 32. Check the extrapolated leading law
in the previous full panel. Require direct controls
on the n divisible by three cases as well.

For the pair 5 and 13 look at all mixed forward differences
of order u and v in the two prime exponents. If \(J+2=KL\)
with \(L\ge2\), predict degree exactly L and top part
\(\sum_{u=1}^{L-1}\binom eu\binom f{L-u}\). Predict rank
at least \(L-1\) on the first L by L array. The row
difference with f changing from zero to one should have
binary recurrence order L and exact period the smallest
power of two at least L. Require failure of these sharp
claims in some comparisons at 3 and 7 as appropriate.
Test all \(r=2,3,4\) with \(s\ge1,\ K=2,4,8\) and
\(J=2^{r-1}-s\) meeting the divisibility and size conditions.
Use the Hecke matrix recurrence to avoid large coefficients,
comparing the initial rectangle against direct convolution
whenever \(2^s5^{Ke}13^{Kf}\le2^{19}\). Check all mixed
differences on the full period. Report the applicable
physical bins and the price and limits of the rank argument.

### Residue control after the rank check

Try to retain the rank on a two-parameter family of
primitive products which all pass the same physical
32-bit sieve. Use \(D=p_0\,5^{Me}13^{Mf}\) for e and f
strictly positive and M the least common multiple of the
odd parts of the 44 cofactor indices k in
\(q=1+2^{23}k,\ q<2^{32}\). Take the first prime
\(7\le p_0<1024\), excluding 13, for which
\((2^{48}p_0)^{2^{\nu_2(q-1)}}\ne1\bmod q\)
for all q. Reject the construction if none exists.
Generate every q by trial division and verify both
exponent steps kill the odd components. A half-period
shift in e must then preserve every actual residue and
all low binary places through the predicted depth.
Test rank with strides 1, 3, 5, 7, M and 2M over the five
earlier successful panels, with starts varying over their
entire periods. Require the last even stride to lose the
full recurrence order in every case. Verify the physical
bin indices by arithmetic on the exponents only.

### Primitive-core transfer before the last replay

The selected prime is 19. Include a separate fitted Hecke
action at that prime through exponent eight. Repeat the
entire 5 and 13 table check and the odd and even stride
checks with this core. Require agreement by raw coefficient
tests wherever \(2^s (19\cdot5^e13^f)^K\le2^{19}\).
On each primitive table require at least one change at
the half-period translation in e after the large odd
stride. All statements remain conditional on the earlier
tower and Hecke proofs.

## One prime repeated arbitrarily many times

Use the [filtered Hecke action](gfn_theta_hecke.md#two-filtrations-and-the-first-hecke-action).
The argument below depends on that theorem. Work in
characteristic two with \(\Delta\) the odd-square series
and \(R_r=L_r+L_r^2\) the odd part of the Lambert block.
Let
\[
 m=2^{r-1},\quad 1\le s\le m,\quad J=m-s,\quad
 f_{r,s}=U_2^s(\Delta R_r).
\]
The leading monomial is \(\Delta e_J\) in the filtration
\(w(\Delta^p e_j)=p+j\). Here every \(p\ge1\), and \(e_j\)
is the product of \(L_i\) indicated by the bits of j
as in the [first-state calculation](gfn_theta_scalar.md#one-step-on-a-monomial).
An operator of drop d takes each monomial of weight w
to terms of weight at most \(w-d\).

For a fixed odd prime l let \(S=\sigma_l^{-1}\),
\(T=T_l\), \(B=T+S+1\). Respectively T and B have
drops one and two. Write
\[
 A=\begin{pmatrix}T&S\\1&0\end{pmatrix},\qquad
 C=A+I,\qquad C^2=TC+BI .
\]
Define \(P_n=(A^n)_{11}\). Applied before extracting
at an index u coprime to l, \(P_n\) multiplies the
requested index by \(l^n\). If \(K=2^a,\ a\ge1\), the
nth forward difference at zero in the exponent e of
\(l^{Ke}\) applies the operator
\[
 \sum_{i=0}^n\binom ni P_{Ki}
       =((A^K+I)^n)_{11}=(C^{Kn})_{11}.
\]
This uses a power of the full two by two matrix.
Repeatedly multiplying the upper left entry would lose
the terms passing through the lower component.

Put \(H_0=0,\ H_1=1,\ H_{v+1}=TH_v+BH_{v-1}\).
For \(v\ge1\), \(C^v=H_v C+B H_{v-1}I\), and \(H_v\)
has drop at least \(v-1\). Since \(C_{11}=1+T\), the
leading term of \((C^v)_{11}\) at drop \(v-1\) equals
that of \(H_v\). In particular the nth difference
has drop **at least \(Kn-1\)**. This improves
\(n(K-1)\) when \(n>1\). If \(D_0\) is odd and coprime
to l, the sequence \([q^{(D_0 l^e)^K}]f_{r,s}\) has
Newton degree at most \(\lfloor(J+1)/K\rfloor\) in e.
Indeed the nth difference vanishes once \(Kn-1>J\).
The Newton expansion uses \(\binom en\bmod2\) and is
exact by binomial inversion, including at large e.

## A degree-seven certificate

On \(\Delta e_j\), T has leading image
\(\chi_l\Delta e_{j-1}\), where \(\chi_l\) is one
for l equal to three or five modulo eight. For
\(l\in\{3,5,7,11,13\}\) the leading image of B at
drop two is
\[
         \beta_l\Delta e_{j-2},\qquad
         (\beta_3,\beta_5,\beta_7,\beta_{11},\beta_{13})
         =(1,0,0,1,0).
\]
Negative indices denote zero. Thus the proposed
vanishing for all generators fails at both 3 and 11.

To see why a finite calculation suffices, the second
filtration \(p+j/2\) cannot increase under B.
At weight \(j-1\) the only possible outputs are
\(\Delta^p e_{j-1-p}\) for \(1\le p\le3\).
The operator \(\delta=1+\sigma_3\) commutes with B and
has leading action \(\Delta^p e_i\mapsto\Delta^p e_{i-1}\)
at drop one. Applying \(\delta^{j-1-p}\) and comparing
the \(\Delta^p e_0\) coefficients reads the coefficient
in question from \(B(\Delta e_{p+1})\). All terms
of smaller weight remain below this comparison. Thus
the three columns \(j=2,3,4\) determine the claim.

Use the six output basis functions in order
\[
 \Delta,\ \Delta L_1,\ \Delta L_2,\ \Delta^2,\
 \Delta^2 L_1,\ \Delta^3 .
\]
All 64 subsets have distinct expansions through degree
seven, checked by enumeration. The following pairs
give the output q-word and subset mask for each column.
Bit k of the first number is the coefficient at k,
and bit zero of the mask is the first basis element.

| l | \(j=2\) | \(j=3\) | \(j=4\) |
| ---: | ---: | ---: | ---: |
| 3 | 2, 1 | 46, 3 | 250, 15 |
| 5 | 0, 0 | 2, 1 | 46, 3 |
| 7 | 0, 0 | 2, 1 | 46, 3 |
| 11 | 2, 1 | 44, 2 | 212, 12 |
| 13 | 0, 0 | 2, 1 | 44, 2 |

For a source g the output word is obtained by adding
the coefficients of \(g\) at \(lk,k\) and of \(Sg\)
at \(k,k/l\), omitting nonintegral indices. The signed
mark \(c=l^{-1}\) sends \(L_i\) to the Lambert sum on
denominators \(2^i\pm c\bmod2^{i+1}\), with constant
one if the least absolute residue of c modulo \(2^{i+2}\)
exceeds \(2^i\). This follows from the two marked
lifts in the [tower](gfn_theta_tower.md#a-recursion-at-every-level)
by interchanging the numerator with its complementary
class when necessary. Only coefficients through \(7l\)
are needed. The checker uses literal divisors and direct
convolution for these words.

Consequently the leading action of \(H_{Kn}\) on
\(\Delta e_j\) stays on this line. Its multiplier is
the \(Kn\)-th term of the recurrence with initial
values 0, 1 and coefficients \(\chi_l,\beta_l\).
It is one for l equal to 5 or 13, zero at 7, and
\([3\nmid n]\) at 3 or 11. The last case is the
binary Fibonacci sequence of period three. At a tie
\(Kn-1=J\), this multiplier is the actual nth difference
at any odd \(D_0^K\) coprime to l, since the only
surviving term is a multiple of \(\Delta\).

## Exact rank and recurrence constraints on two smooth exponents

Let \(D_0\) be odd and coprime to 65, and set
\[
 c(e,f)=[q^{(D_0\,5^e13^f)^K}]f_{r,s}.
\]
Assume \(J+2=KL\) for an integer \(L\ge2\).
The bivariate Newton coefficients at u and v are the
mixed forward differences at zero. For positive u and
v they apply the two operators above successively.
This follows by single-prime extraction since each
new prime is coprime to the index used at that step.
The total drop is at least \(K(u+v)-2\), with leading
multiplier one. For \(u+v=L\) this leaves exactly
\(\Delta\), whose coefficient at \(D_0^K\) is one.
All higher differences vanish. On each individual axis
the drop already exceeds J at order L. Thus the entire
degree-L part is
\[
             \sum_{u=1}^{L-1}\binom eu\binom f{L-u}.
\]
The submatrix of Newton coefficients on rows and
columns 1 through \(L-1\) has ones on the reverse
diagonal and zeros beyond it. The values on the first
L by L array have **rank at least \(L-1\)** because the
finite Pascal transforms are triangular with unit
diagonal. Any representation as a sum of functions of
e times functions of f over a binary field therefore
needs at least \(L-1\) terms on this rectangle.

The sequence \(d(e)=c(e,1)+c(e,0)\) has degree exactly
\(L-1\). With E the forward shift, \((1+E)^L d=0\)
and \((1+E)^{L-1}d=1\) identically. Its minimal linear
recurrence polynomial is exactly \((1+E)^L\), and its
least period is the least power of two Q with \(Q\ge L\).
Indeed \(X^n+1\) contains \(X+1\) to multiplicity
\(2^{\nu_2(n)}\). The period of each individual row and
column divides Q by the degree bound.

The same statements hold after any nonnegative starts
and positive odd strides in either exponent. Translation
preserves the degree and leading coefficient by the
binomial addition rule. A step of odd size M replaces a
forward difference by \((1+E)(1+E+\cdots+E^{M-1})\).
The second factor has value one at \(E=1\), so only
higher differences are added. For these translated
and rescaled arrays d refers to the difference between
their own first two columns.

## Eleven bins and all 44 sieve positions

Take the shift-48 parameters of the [single state](gfn_theta_hecke.md#physical-scope-and-cost),
\(K=2^{22}, h=100663296, r=2j-2, s=2(h-j)\).
Inside \(32966563\le j\le55532139\) exactly the eleven
choices
\[
 j=t\,2^{21}-1,\quad 16\le t\le26
\]
give the divisibility \(K\mid J+2\). Here
\[
 b=t\,2^{22}-27,\quad Q=2^b,\quad s=(48-t)K+2,\quad
 L=Q-(48-t).
\]
Thus \(67,108,837\le b\le109,051,877\). Only these
short exponents are computed.

For the [44 sieve primes](gfn_clipped.md#supply-and-independent-checks)
\(q=1+2^{23}k<2^{32}\) write \(q-1=p_q u_q\) with
\(p_q\) a power of two and \(u_q\) odd. Take M the
least common multiple of the \(u_q\), namely

~~~text
118791437077040350889302431407358275357375718794648625
~~~

Trial division gives 44 primes and \(\max p_q=2^{30}\).
The first tested prime core satisfying the protocol was
19. In particular \((2^{48}\cdot19)^{p_q}\ne1\bmod q\)
at every position. Thus for every pair of positive e,f,
\[
                D=19\cdot5^{Me}13^{Mf}
\]
has fixed odd prime support and primitive exponent vector.
The \(p_q\)-th powers of both multipliers are one
modulo q. Hence \(2^{48}D\) retains nontrivial odd-order
component and \((2^{48}D)^K+1\) passes all 44 tests.
The array rank and recurrence above apply to this entire
family by odd stride and translation.

For each of the eleven j, some pair differing by a
half-period \(Q/2\) in e has different output. Otherwise
the difference between the first two columns would have
period dividing \(Q/2\). The pair agrees at every sieve
residue because \(q-1\mid M Q/2\). It also agrees through
at least \(b+1\) low bits of D, since
\(\nu_2(5^{M Q/2}-1)=b+1\). The smallest such depth
is **67,108,838 bits**. This strengthens the earlier
large-family obstruction by keeping the prime support
fixed and the exponent vector primitive.

## Reproduction and limits

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_power_scalar.py
~~~

The [small checker](gfn_theta_power_scalar.py) tested 390
second-order columns, 14,040 matrix differences and 280
applicable leading terms. Of 445 raw one-prime differences,
145 were forced zero and 39 hit the predicted boundary.
At \(r=4,s=3,K=2,n=3\), the bit at 3 vanished while
the bit at 5 was one. The remaining 261 were below
the bound. On the mixed tables the two cores supplied
77 and ten direct checks respectively, with 76 graded
comparisons, ten sharp rank and order panels, 440
odd-stride checks and 88 failures of the same order
claim at even stride. Replacing 5 by 3 lost full order
in one of five controls, and replacing it by 7 in all
five. These checks share the earlier fitted basis.
The short certificate and literal divisor tests use
different computations. Independent proof review is pending.

The four local runs used .25, .32, .36 and .40 M4 CPU
seconds, .26, .33, .38 and .41 elapsed, peak RSS
22,528,000 bytes. Total 1.33 CPU / 1.38 elapsed. No
GPU, cloud, trained predictor or new primality labels.

Even a complete one-bit period needs at least
\(2^{67108837}\) bits in the smallest case. The
separation and recurrence bounds apply on an enlarged
family for a single Lambert summand. Its large exponent
witnesses lie beyond the physical 32-bit interval.
The full periodic filter permits cancellations among
its summands. Thus this calculation earns zero savings,
1.0000× against the [shared budget](gfn_wave_shared.md#prices-at-the-two-crossings)
of 112,759.192304 nominal T4-years at .5000883204100456
modeled discovery and proof probability, including
independent replay. The next decisive check is whether
the first few Newton differences required at physical
exponents can be computed directly without enumerating
the full period or descending through the entire
Lambert basis.
