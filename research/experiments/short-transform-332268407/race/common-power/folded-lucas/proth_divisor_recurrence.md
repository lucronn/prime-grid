# How many composites can short recurrences identify?

**145,220 additional candidates are composite** in the
[67,108,864-member family](proth_divisor_order.md). There are
23,671,234 unresolved. Of the new exclusions, 81,261 have a solution
of the [signed equations](proth_divisor_signed.md) described by a
linear recurrence of order at most 200. The other 63,959 have an
explicit prime factor from the same calculation.

A short recurrence here is equivalent to a particular type of
factor. This made it possible to test **every** recurrence through
the chosen limit without trying its coefficients. Two independent
calculations agreed on every count and the digest. The measured
factor coverage is 0.610% of the previous survivors. Under the
selection model below, even very large increases in this limit fall
far short of the search target. [Replay](proth_divisor_recurrence.py)

## Exact criterion

Use odd \(n\equiv17\bmod24\) and \(H=(n-1)/2\). In \(\mathbf F_3\),
set \(y_1=1\), let \(y_{T(x)}=s_x y_x\) except at the return to 1,
and take \(s_xT(x)\) to be the centered residue of \(3x\).
There may be free choices on other cycles. A forward recurrence of
order \(r\) is a monic polynomial of degree \(r\) in the forward
shift that annihilates every available length-\((r+1)\) window of
\(y_1,\ldots,y_H\). Its constant term may vanish.

For \(n>18R+12\), some solution has order at most \(R\) exactly
when there is a divisor \(d>1\) of \(n\) with
\[
       e=\operatorname{ord}_d(3)\le R/2,\qquad
       -1\notin\langle3\rangle\bmod d .                         \tag{1}
\]
In the Proth family any such divisor certifies compositeness.

### Extending a finite recurrence

Write the annihilator as \(X^u U(X)\) with \(U(0)\ne0\), of total
degree at most \(R\). The tail from \(u+1\) to \(H\) extends to a
bilateral periodic sequence \(f\) satisfying \(U\). Both ends are
reversible over a finite field. The tail is nonzero since the first
power of three greater than \(u\) lies in the interval and has value
one, by the signed equations. For \(u=0\) use position 1.

Let \(E\) be the forward shift. Every sequence \(f(3x+c)\) also
satisfies \(U\), since \(U(E^3)=U(E)^3\). A reversed sequence
satisfies the reciprocal polynomial. On the three consecutive
branches of the signed permutation we obtain
\[
 f(3x)=f(x),\quad f(n-3x)=-f(x),\quad f(3x-n)=f(x)
\]
respectively on intervals where both arguments lie in the tail
and the target is not 1. Specifically, for \(a=\max(2,u+1)\)
take the integer points of
\[
 [a,H/3],\qquad [(n-H)/3,(n-a)/3],\qquad [(n+a)/3,H].
\]
Each interval has at least \(2\deg U\) points under the size
assumption. Each difference satisfies a reversible recurrence of
order at most \(2\deg U\), so all three identities hold everywhere.

The least positive period of \(f\) is coprime to 3, since otherwise
\(f(3x)\) would have a smaller period. Thus multiplication by 3 is
surjective on the period classes. The first and third identities
give period \(n\), and the second now gives oddness. The first
also gives \(f(1)=1\) from the known power of three. This is an
odd, \(n\)-periodic, multiplication-invariant solution.

### Reading its frequencies

Over an algebraic closure of \(\mathbf F_3\), expand \(f(x)\) as
a combination of \(\zeta^x\) for \(n\)-th roots of unity. They are
distinct since \(3\nmid n\). The support consists of roots of \(U\),
hence has size at most \(R\). Its coefficients are constant under
cubing, and opposite at inverse roots by oddness. Any nonzero
coefficient therefore gives two disjoint orbits of size
\(e=\operatorname{ord}_d(3)\), where \(d\) is the order of that
root. This proves (1).

Conversely choose a primitive \(d\)-th root \(\zeta\) and form
\[
 F(x)=\sum_{i=0}^{e-1}(\zeta^{3^i x}-\zeta^{-3^i x}).
\]
The two disjoint orbits imply that this function is nonzero
somewhere, say at \(x_0\). Cubing fixes the values, so they lie in
\(\mathbf F_3\). The normalized sequence \(F(x_0 x)/F(x_0)\) is
odd, \(n\)-periodic and invariant under multiplication by 3. Its
first value is one, and its frequencies are covered by a polynomial
of degree at most \(2e\) over \(\mathbf F_3\) since cubing permutes
them. This gives the claimed short recurrence. The shift \(x_0\)
accounts for the possibility \(F(1)=0\).

## Finding all witnesses at prize size

For an odd prime power \(l^a\mid d\), the order of 3 there differs
from its order modulo \(l\) by a power of \(l\). Therefore the
2-part is unchanged. If any component has odd order, that single
prime witnesses (1). Otherwise, a power of 3 hits minus one on all
components exactly when the orders have the same 2-part. In that
case half their lcm works. When the 2-parts differ, two distinct
prime factors suffice, using the lcm of their orders. Taking the
single prime or pair cannot increase \(e\).

I factored every \(3^e-1\) for \(1\le e\le100\), verified the
factorizations and checked the exact orders of the 145 distinct
prime factors above 1,619. For each trial prime \(l\), split
\(h=ab\) across two 13-factor lists. With the right products
bucketed by residue, look up \(-2^{-m}a^{-1}\bmod l\) for each
left product. Check the count separately with the two sides
reversed. Intersect the matches with the earlier sieve and verify
every remaining factor by reconstructing \(h\) directly.

| Maximum recurrence order | Previously unresolved inputs with a witness |
|---:|---:|
| 32 | 11,290 |
| 64 | 31,602 |
| 100 | 63,763 |
| 150 | 72,610 |
| 200 | 81,261 |

There were 145,633 factor incidences on 145,220 distinct inputs.
Nine of the 81,261 shortest certificates require two factors.
Six use \(2269\cdot2857=6482533\), three use
\(2269\cdot16493=37422617\), and each pair has order 84.
The sorted record SHA-256 is

    302881129d6695c03e9567169327d1dea6441744f45d3314231382f7e1e68773

In the [saved gzip archive](proth_divisor_recurrence.factors.gz),
each record is the four-byte label, one byte each for number of
factors and least qualifying \(e\) (zero if absent), followed by
the sorted factors in 20-byte fields, all big-endian. The replay
regenerates the raw records in memory. Its low-priority sweep took
9.52 seconds in one run, including the earlier sieve. A separate
implementation took 5.94 seconds, using cyclotomic factors, an
alternating partition, and direct checks of the subgroup condition.
The two digests agree. Direct linear algebra also checked 243 small
solution vectors across 41 moduli against the criterion in range.

## Is it worth increasing the order limit?

The extra factors change the size of this pool by a factor of
\(23816454/23671234=1.00613\). For a ceiling on further gains,
give an ideal filter every prime divisor of every \(3^e-1\) through
\(E=2^b\), for free. Even ignore the minus-one condition. The set
has size at most \(2^{2b}\) for \(b\ge2\), since
\[
 \log_2\prod_{e=1}^E(3^e-1)<(\log_2 3) E(E+1)/2<E^2.
\]
More generally for a fixed collection of integer bases of magnitude
at least two, with sum of binary lengths at most \(2^a\), the
corresponding size bound is \(2^{2b+a}\) for the powers minus one.

Use the shared-residue model of the [previous sieve](proth_divisor_order.md)
on further primes outside the known exclusions. Give each candidate
at most probability \(1/(l-1)\) of exclusion at a trial prime \(l\),
independently across trial primes, allowing common residues across
candidates. A label divisible by \(l\) in its multiplier survives
that trial automatically. The trial list is chosen independently of
the unknown residues. Assume a prefilter prime rate bounded by
\(p_0=5.8\cdot10^{-8}\), rounding up the previous model even after
crediting all 145,220 eliminations. As in the shared model, assign
independent labels to survivors at rates adjusted for their marginal
survival. This fixes the marginal prime rates and lets the sieve
create dependencies. It assumes the remaining selection uses only
these filter outcomes.

Put \(Z=2^{2b+a+10}\). The negative log of survival \(\sigma\)
is at most the sum of \(1/(l-2)\) over trial primes. Those above
\(Z\) contribute below \(1/1023\). Through \(Z\), the
[elementary prime harmonic bound](proth_divisor_group.md) via
partial summation gives
\[
 -\ln\sigma \le
 \ln\frac{\ln Z}{\ln1619}
   +\frac4{\ln1619}+\frac2{1618}+\frac1{1023}.
\]
The extra \(2/1618\) bounds the sum of \(1/(l-2)-1/l\) by
telescoping over all integers. The three small terms sum to less
than 0.55. Thus \(\sigma>0.57\cdot7.38/((2b+a+10)0.694)\).
The maximum modeled increase in success probability per test is
\(1/\sigma\).

| \(\log_2 E\) | Bases | Modeled enrichment below |
|---:|---|---:|
| 64 | 3 | 23× |
| 128 | 3 | 44× |
| 1,024 | 3 | 340× |
| 2,000,000 | Up to \(2^{100}\) total input bits | 659,934× |

At the [planning rate](shift_budget.json) of 2,256,001 seconds per
full test, a year allows 12 attempts plus one independent verification.
Even the last row gives \(12p_0/\sigma<0.46\) by a union bound.
This is a conditional limit on using short-order factors alone at
the assumed proof speed. Faster full tests or new information about
the surviving positions would change the budget. The numerical
sieve counts above are exact.
