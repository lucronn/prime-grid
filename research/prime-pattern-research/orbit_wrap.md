# Long shifts and sparse whole-modulus tests

## Protocol · 2026-12-16

The [compressed binomial probes](orbit_binomial.md) left
shifts larger than \(n\) open. Consider the [ordinary mask](eta.md)
with \(N=k2^n-1,\ n=332192807\). The prime-researcher agent
predicts that \(2^s\) cannot equal either sign of one modulo
\(N\) for \(1\le s<n(\lfloor n/28\rfloor+1)\), because
absorbing the even part of \(k\) and reducing \(s\) by the
adjusted exponent forces a small literal equality.
Check also \(a2^s+b\) for small signed coefficients.

A multi-term alternative tests \(X=\sum a_i2^{s_i}\)
for zero modulo the whole candidate, permitting either
sign and repeated shifts. Try rotating the exponents on
a circle of circumference \(n\) so all reduced terms fit
below the modulus after one common denominator is cleared.
Seek a sufficient condition using the largest gap, then
individual widths charging for the quotient differences.
If the rotated test is equivalent to a polynomial equation
in \(k\), bound the number of distinct positive integer
hits for a fixed nonzero \(X\) by the number of terms
minus one. Test sharpness by planting products of known
candidate moduli. Keep proper gcd hits and numerical
candidate-dependent arguments outside this counting claim.

* On all odd \(3\le K\le31\) and \(5\le v\le13\),
  check literal modular powers through the proposed
  order limit for \(K2^v-1\). Use the exact largest
  \(q\) with \(K^q\le2^v\). Check the coefficient
  extension for \(h=1,2,3\) and all signed nonzero
  coefficients of magnitude at most \(2^h\). Compare
  both branches to the unreduced integers. Check
  powers of two as deliberate exceptions.
* For the multi-term test use scaled \(k\le2^4\),
  \(n=32,64,128\). Use deterministic synthetic terms
  with two through eight entries, negative signs,
  repeated powers, rotations crossing zero, and quotients
  through \(n/4\). Include exact cancellations, single
  spikes and products of up to five distinct prescribed
  moduli. Require agreement with direct division on all
  admitted cases and count extra coverage from individual
  widths. Seek boundary failures when the width restriction
  is removed. Count only distinct \(k\) for each polynomial.
* At target size evaluate the symbolic range for 2, 3,
  8, 24 and 48 terms of up to 23 bits. Charge the output
  constraint even with a free evaluator. A universal order
  property earns zero separation. A bound on the size of
  a selected set alone gives no prime density estimate.
  Preserve all earlier holdouts and avoid new large
  searches, proofs or GPU work.

## A period lower bound shared by primes and composites

Absorb powers of two from \(k\) into \(v\), giving
\(N=K2^v-1\) with odd \(K\ge3\). The [ordinary sieve](dyadic_sieve.c)
removes all pure powers of two. Put \(s=qv+r,\ 0\le r<v\).
If \(2^s=\pm1\bmod N\) then \(2^r=\pm K^q\bmod N\).
For \(K^q\le2^v\), the sum of their magnitudes is below
\(N\). Equality of positive integers requires \(r=q=0\)
by parity and \(K>1\). Consequently on every TF28 input
\[
 \operatorname{ord}_N(2)\ \ge\
 n(\lfloor n/28\rfloor+1)=3941145095839403 .
\]
This is a uniform lower bound. The calculation gives the
same result on every candidate, so the absence of a hit
in this entire range has lift exactly one.

For \(0<|a|,|b|\le2^h\) and \(K^{q+1}2^{2h}\le2^v\),
the congruence \(a2^s+b=0\bmod N\) is equivalent to the
literal vanishing of
\[
 \begin{cases}
 a2^r+bK^q,&r\le v-h,\\
 a+bK^{q+1}2^{v-r},&r>v-h .
 \end{cases}
\]
Multiply first by \(K^q\), then in the second case by the
unit \(K2^{v-r}\). Both magnitudes are below \(2^{v+1}<N\).
Vanishing forces \(K^q\mid a\) since \(K\) is odd. Thus
there is no whole hit when \(K^q>2^h\) under that guard.

## Rotating a fixed sum

Let \(N_k=k2^n-1,\ 1\le k\le2^B\) and \(n\ge2\). Use a
fixed nonzero integer \(X=\sum_{i=1}^t a_i2^{s_i}\) with
nonzero signed coefficients. Remove a common shift first
if desired, since 2 is invertible. Define
\[
 b_i=\lfloor s_i/n\rfloor,\quad Q=\max b_i,\quad
 c=\max(1,\lceil\log_2 t\rceil),\quad
 L_i=\operatorname{bitlength}(|a_i|)+c+B(Q-b_i).
\]
Look for an integer shift \(0\le\delta<n\) such that
\(s_i+\delta=nu_i+r_i,\ 0\le r_i\le n-L_i\).
At most \(L_i-1\) of the \(n\) rotations fail at term
\(i\), so \(\sum_i(L_i-1)<n\) suffices. To find an
admissible cut even outside this sufficient range, try
\(\delta=-s_i\bmod n\) for every term. From any successful
placement, decrease the residues together until one is zero.

With \(U=\max u_i\) set
\[
 R(z)=\sum_i a_i2^{r_i} z^{U-u_i}.
\]
Then \(R(k)=2^\delta k^U X\bmod N_k\).
Since \(U-u_i\le Q+1-b_i\), each term in \(R(k)\) has
magnitude strictly below \(k2^{n-c}\). The sum has
magnitude at most \(k2^n-t<N_k\) for \(t\ge2\), using
the integer slack on every term. A single term is below
\(k2^{n-1}\). Therefore
\[
 N_k\mid X \quad\Longleftrightarrow\quad R(k)=0
 \quad\text{over the integers}.
\]
The rational identity \(R(2^{-n})=2^{\delta-nU}X\)
ensures a nonzero polynomial. Descartes' rule bounds the
number of **distinct positive whole hits by \(t-1\)**,
even when the exponents are enormous. One may also use
the sign changes of the collected nonzero coefficients
or the degree. The sum \(\prod_{j=1}^{t-1}(k_j2^n-1)\)
attains the bound at any prescribed distinct positive
multipliers whenever its expanded coefficients and shifts
pass the guard. Thus a short list can simply encode its
own targets.

After removing the lowest power of \(z\), let \(C\) be
the constant coefficient. The product of all distinct
positive integer roots divides \(C\) by monic division.
For \(J\) roots congruent to 1 modulo 3 we also have
\(3^J\mid R(1)\). If exactly one term supplies \(C\),
the product of the odd parts of the roots divides its
original coefficient. Every ordinary TF28 multiplier
has odd part at least 5, because it is coprime to three
and has odd part greater than one. A single 23-bit term
in that position therefore allows at most nine hits.
A coefficient of either sign times a power of two allows
none, so every nonunit gcd in that case is proper.

A fixed sum of terms \(a_i k^{d_i}2^{s_i}\) also admits
this test after replacing each shift by \(s_i-nd_i\)
and translating all shifts so the least is zero. This
uses \(k=2^{-n}\bmod N_k\). Check for an identically
zero **translated** sum before applying the root bound.
An arbitrary rule generating coefficients from the
candidate can exceed these assumptions.

## Controls and interpretation

Run the following command with the existing Python modules.

~~~sh
/usr/bin/time -l nice -n 15 python3 -B orbit_wrap.py
~~~

There were 3,884 nonzero power checks without an early
collision, plus nine pure-power exceptions. All 293,072
low and 45,056 high branch comparisons agreed with direct
division, including 3,718 literal zeros. At seed 20261216
the 1,368 multi-term inputs include cancellations, spikes
and planted roots. With a common worst width the uniform
guarantee covered 308 and the actual largest gap covered
652. Individual widths admitted 1,043, of which the code
rotated 1,000 by a nonzero offset. Of these 1,043 inputs,
52 gave zero polynomials. All 16,688 direct divisions
agreed, with 46 hits for nonzero polynomials. Fifteen
products attained the bound. At each of the three sizes
one deliberately inadmissible multiple gave a nonzero
reduction divisible by the modulus. The magnitude guard
is material.

For \(B=28\) and coefficients below \(2^{23}\) in magnitude,
at least one term has \(b_i=Q\), giving the sufficient
inequality \(t(23+c-1)+28(t-1)Q<n\). The inclusive limits
below use just that inequality, even before inspecting the
specific residues.

| Terms | Largest guaranteed shift span | Maximum whole hits |
| ---: | ---: | ---: |
| 2 | 3,941,144,763,646,595 | 1 |
| 3 | 1,970,572,381,823,297 | 2 |
| 8 | 563,020,633,064,826 | 7 |
| 24 | 171,354,019,056,388 | 23 |
| 48 | 83,854,101,499,781 | 47 |

Even if all 47 matches of one such test were proved
composite and removed for free, the yield multiplier
would be at most \(7766338/(7766338-47)<1.000006052\).
Selecting the matches for proof instead requires genuine
predictive information about the roots. The bound says
nothing about how prime-rich a chosen list is, or the
frequency of proper divisors. No change to the discovery
or verification estimate.


