# A 146-term run for the exact weighted count

The [143-bit aggregate](proth_cm58poleprobe.md) has a version using
only GCDs of consecutive integers and signed integer weights. It
removes the common totient, its valuation and every division from
the final count. Width 146 is optimal among the linear combinations
of counts below that work for arbitrary rough inputs.

The remaining sum is expensive. Each nontrivial contributing
residue supplies a proper factor, and any proper factor of a
composite label gives such a residue. The [replay](proth_cm58unitratio.py)
checks the formula at reduced sizes.

## One signed count

Take any subset of the labels
\[
 n_i=1+29(3073+6i)^2 2^M,\qquad M=332192807,\quad 0\le i<2^{26}.
\]
Discard multiples of primes through 146, already covered by the
[trial sieve](proth_cm58lowpart.md). For any remaining \(n=n_i\)
and integer \(x\), put
\[
 d_t=\gcd(n,x+t)\quad(0\le t<146).
\]
Give \(x\) weight zero unless \(\prod_t d_t=n\) and \(d_0\)
is the largest slot. Otherwise put
\[
 b=\left\lfloor\tfrac12\max\{t:d_t>1\}\right\rfloor,\qquad
 H_n(x)=(-1)^b\binom{72}{b}.
\]
The largest slot is unique. The \(d_t\) are pairwise coprime
because no prime divisor of \(n\) can divide a nonzero difference
between the offsets. The product test is equivalent to
\(n\mid x(x+1)\cdots(x+145)\).

For arbitrary integer marks \(w_i\),
\[
 \boxed{\quad\sum_{0\le x<\max_i n_i}\ \sum_{i:x<n_i} w_i H_{n_i}(x)
         \equiv\sum_{i:n_i\ {\rm prime}} w_i\pmod{2^{143}}.\quad}
\]
The empty set gives zero. One may instead take a common full
period \(0\le x<A=\prod_i n_i\) and include every label at
each \(x\). Each count then has multiplicity \(A/n_i\equiv1
\pmod{2^{143}}\) even for overlapping moduli. The shorter
version avoids constructing \(A\).

Use the [renewal weights](proth_cm58renew.md)
\[
 w_i=1+2^{27}\sum_{j=1}^4 2^{29(j-1)}(i^j\bmod67108879).
\]
The bottom 27 bits give the exact number of primes. When it is
at most four, the other fields supply their power sums for Newton
inversion. A selected label still needs a primality proof.

## Why the count works

For \(1\le z\le146\), write \(Q_z(n)\) for the number of
\(x\bmod n\) with \(n\mid\prod_{0\le t<z}(x+t)\). Put
\(\ell=\omega(n)\), the number of distinct prime factors. Each
prime power \(p^e\parallel n\) must divide one of the \(z\)
slots. It can choose its slot independently by CRT. Thus
\[
 Q_z(n)=z^\ell,\qquad C_z(n)=z^{\ell-1},
\]
where \(C_z\) imposes the largest-slot condition at zero.
Indeed rotating all slot assignments acts freely in orbits of
length \(z\), and each orbit has exactly one member with its
largest slot first. This works with repeated prime factors.

On extending a covered run, every extra slot is one. Consequently
the terms of \(C_{2j}\) containing a given anchored \(x\) are
exactly \(j=b+1,\ldots,73\). Their signed binomial coefficients
sum to \((-1)^b\binom{72}{b}\). Therefore
\[
 \sum_{x\bmod n} H_n(x)
 =\sum_{j=1}^{73}(-1)^{j-1}\binom{73}{j}(2j)^{\ell-1}
 =[\ell=1]+2^{\ell-1}73!\,{ \ell-1\brace 73}.
\]
The last equality is inclusion-exclusion for surjections, with
the Stirling number of the second kind zero below 73. The error
first occurs at \(\ell=74\), with valuation exactly
\(73+\nu_2(73!)=143\). At larger \(\ell\) it is divisible by
at least the same power of two.

Here \(n\equiv2\bmod3\) excludes even powers. If \(n=p^a\)
with odd \(a>1\), then \((p^a-1)/(p-1)\) is odd, so
\(2^M\mid p-1\) despite \(n<2^{2M}\). Thus the prime-power
indicator in this formula is exactly the prime bit on these labels.

## Two sharp precision bounds

Suppose a fixed rational linear combination of counts \(C_z\)
for a finite set of distinct positive widths \(Z\) must return
the prime-power indicator modulo \(2^{143}\) for arbitrary
inputs with prime divisors above \(\max Z\). This requires
\(a_\ell=\sum_{z\in Z}c_z z^{\ell-1}\equiv[\ell=1]\) for all
\(\ell\ge1\). In the polynomial \(P(T)=\prod_{z\in Z}(T-z)\),
write \(P(T)=\sum_k P_k T^k\). Then
\(\sum_k P_k a_{k+1}=0\), so \(2^{143}\mid\prod_{z\in Z}z\).
But \(\nu_2(145!)=142\) and \(\nu_2(146!)=143\). Thus maximum
width 146 is minimal, and at this width every even slot count
must be used. The result applies to universal rules, leaving
open specialized rules for the finite list.

Using unanchored \(Q_z\) instead would require at least seven
extra bits for clearing coefficient denominators. For any rule
\(\sum c_z z^\ell\equiv[\ell=1]\), apply it to
\(F(T)=T(T-1)\cdots(T-127)\). Then
\[
 \sum c_z F(z)\equiv-127!\pmod{2^{143}}.
\]
The right side has valuation 120. Every \(F(z)\) is divisible
by \(128!\), of valuation 127, forcing some \(\nu_2(c_z)\le-7\).
Dividing the coefficients of \(C_{2j}\) by \(2j\) attains this
bound. The largest-slot condition implements the quotient using
integer weights at the original precision.

## Remaining work and witness cost

At \(x=0\) every label contributes one. Any other contributing
\(0<x<n\) has
\[
 n^{1/146}\le d_0=\gcd(n,x)<n.
\]
In fact \(d_0\) is a unitary divisor since all other slots are
coprime to it. Both \(x\) and \(n-x\) exceed \(2^{2275293}\).
Conversely, given \(1<d<n,\ d\mid n\), start with \(a=d,\ c=n/d\).
Order them so \(a\le c\). To see if \(a\) omits a prime of \(n\),
start at \(u=a\) and iterate \(u\gets\gcd(n,u^2)\) until stable.
This saturates every prime power in its support. If \(u<n\),
it is a proper unitary divisor. Otherwise proceed as follows.

* If \(a\nmid c\), divide both by their GCD. The two quotients
  exceed one and are coprime, so saturating either gives a
  proper unitary divisor.
* If \(a\mid c\) and \(a<c\), replace \(c\) by \(c/a\), reorder
  and repeat. The product decreases and the original \(n\)
  stays a monomial in the two current integers with positive
  exponents.
* Equality would make \(n\) a proper power. This is excluded
  since any odd exponent \(r>1\) would force \(2^M\mid n^{1/r}-1\)
  by the same geometric sum, and \(n\) is nonsquare.

For a unitary split \(n=uv,\ u>v>1\), CRT gives
\(x=0\bmod u,\ x=-1\bmod v\). This has weight \(+1\).

On the screened list all factors exceed \(2^{24}\). Thus
\(146^\ell<n^{0.3}\) since \(146^5<2^{36}\).
A uniform draw modulo \(n\) has probability below \(n^{-0.7}\)
of even passing the coverage test. Over all \(2^{26}\) labels a
uniform draw modulo \(A\), or the bounded shorter sum with a
uniform \(x<\max_i n_i\), has probability below
\(2^{-232534938}\) of any hit. A faster way to sum the signed
weights without sampling or discovering factors remains open.

## Controls

* A direct scan at full width over \(149,233,149^2,149\cdot151\)
  visited 45,082 residues. Rolling integer products and the
  anchored GCD rule agreed on 21,754 covered residues with
  149 anchored representatives. Every intermediate width gave
  the predicted counts.
* A width-four common-period scan over \(17,65,145\) gave
  28,275 with marks \(3,5,7\), hence three modulo eight.
  The two composites share 5. Finite differences agreed with
  an independent Stirling recurrence through 257 distinct
  factors and the precision test also passed at 13,841,369.
* All 350 proper-divisor controls for \(149^a151^b\) with
  \(1\le a,b\le6,\ \gcd(a,b)=1\) produced nonzero two-slot
  witnesses of weight one.
* At \(M=295\), FLINT certified five prime labels and the
  factors of four semiprimes sharing 157 or 191. Their supplied
  factors generated all 589 anchored residues by CRT. The
  signed sum gave the correct count and decoding on all 511
  nonempty subsets, with a full product of 2,926 bits.
* The single-thread nice-19 replay used 0.292148 internal CPU
  seconds, 0.42 seconds elapsed and 32,407,552 peak resident
  bytes. Exploratory checks were additional. GPU use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58unitratio.py
~~~
