# A fixed odd part and the depth of the binary section

## Protocol before the checks · December 21, 2026

Let \(G=z^{-1}\Delta T^4\) and let \(U_2\) keep only
even powers, halving their indices. Set \(L=2^{22}\),
\(S=44L\) and use the [complete product grid](gfn_rectangle.md#census-and-proof).
The physical answer for product D is
\([z^{D^L}]U_2^S G\). Test whether section depth admits
a finite-state recurrence on these **fixed** normalized
odd inputs. Give the recurrence access to the entire set of
7,650,756 values if needed. No new primality labels.

* For any fixed positive even starting depth prove that
  the vector of these bits is all zero along some infinite
  subprogression of every depth progression, also for
  increments restricted to multiples of L. Use the prime
  of odd valuation and negative Pell coordinate test.
  Require a finite bound on the number of exceptional
  depths in the constructed subprogression. Price any
  claimed finite recurrence obstruction only within
  its true quantifiers.
* For nearby even depths use \(q=65537\). Predict that
  at \(S-16,S+16\) every entry has q as a divisor and
  the two sets of possible nonzero entries are disjoint.
  Count both sets by a join at q squared. Verify every
  survivor directly. Compare to exponents \(S+8,S+48\)
  and test overlapping square exceptions after advancing
  by the full period. For each sign check 64 by 64
  input pairs directly. Test all \(2^{16}+1\) available
  q-square phases at spacing 32 by cyclic counting or
  bounding the total mass. Report if the minimum number
  of exceptions is positive. Compare with the
  [odd first arms](gfn_theta_first_slice.md), allowing
  the full grid of valid odd parts at nearby section
  depths, with no implicit assertion about widths.
* If a whole zero can be forced cheaply, prove it.
  Alternatively try a finite CRT construction with
  independent odd primes r and \(p=2^a r+1\), \(6\le a\le22\),
  for which two has order \(32r\). Require every
  remaining exceptional D to receive a simple strike,
  also if its D is divisible by a proposed guard.
  Check the prime and order certificates, CRT periods,
  and all resulting q-square exceptions directly.
  Reserve this part until the observed exception count
  is known. Reject a construction with overlapping
  moduli or a surviving double hit.
* On smaller powers \(L=4,8,16\) compare the normalized
  section coefficients by explicit parity of circle
  representations, factor counts and a recurrence test.
  Include physical-style odd inputs, primes, composites,
  nontrivial square hits and a failure without the
  exponent restriction. Keep the last power for transfer.
  Stop at 1.5 M4 CPU seconds. No cloud or GPU jobs.

## Follow-up protocol after the Fermat census

The minimum of 74 square exceptions rules out a zero
certificate by this one prime. Build the explicit CRT
example there using a sieve through two million and
grouping by odd part r. Predict that the common depth
needs fewer than 1,024 binary digits. Charge the work
of creating it, avoid every bad double lift, and
keep the result separate from nearby depths.

For a much larger restriction, use auxiliary primes
\(p=1+2^{23}r\) with r prime, \(2^{61}<r<2^{62}\).
Take \(r=1+2^{31}m\) with odd m starting just above
\(2^{30}\). Check a Proth witness for r and a single
order witness for p. Require the order of two modulo r
to exceed \(2^{58}\), the order modulo p to contain r,
and a nontrivial lift of the latter at its square.
Stop at the first 32 passing primes or 20,000 candidate
odd m. Group x and y by the vector of Legendre symbols
at these p. Predict disjoint axis signatures so that
**each** fixed product D has a p with \((D/p)=-1\).
Compute the number of missed products for prefixes.
Cross-check sample signs by direct powering. Test the
order and lift logic on small constructed auxiliary
primes at powers four and eight, including a failure
on square-sign products. If the cover succeeds,
deduce a lower bound on an invertible binary linear
recurrence reaching the physical depth as well as
the weaker statement with an unrestricted transient.
Check explicitly which aggregate masks inherit it.
The combined CPU limit for all stages remains 1.5 seconds.

The first 20,000 odd m produced 14 guards, leaving
466 products. Keep the same criteria, increase the
cutoff to 60,000 odd m, and stop at 32 passing guards.
Require zero misses for the full-grid result. This
extension follows the incomplete first run.

### Tightening the periodicity claim before the last controls

Preserve *all* prime exponents of the initial nonsquare
by making the later norm congruent to it modulo its
square. Predict no exceptions at any positive multiple
of the resulting shift, and a zero of at least second
order in the divisor count modulo four. Test the
cofactor statement on small odd D with norms below
10,000 by modular exponentiation. Test common periods
on all binary shift recurrences of lengths one through
six, including a pure delay violating a claim before
the transient. Verify that removing a single boundary
coordinate suffices for the depth changes of 16 and 48.

## Fixed inputs and periodicity in the depth

For an even integer \(d\ge2\) define
\[
   h_D(d)=[z^{D^L}]U_2^dG,\qquad
   N_D(d)=1+2^d D^L=1+X^2,\qquad
   X=2^{d/2}D^{L/2}.
\]
Here D is an odd product on the actual grid. The identity is
literal. Removing the entire common power gives
\([z^{D^L}]U_2^S G\), rather than a coefficient of G at
the smaller index. The answer is \(\tau(N_D(d))/2\bmod2\)
by the circle formula. The norm is a nonsquare, and each
prime divisor sees a square root of minus one. For any
fixed binary weights take \(H(d)=\bigoplus_D w_D h_D(d)\).

**For any positive period P and any even starting depth
\(d_0\ge2\), there is a multiple T of both P and L for
which every entry vanishes at every depth \(d_0+jT\),
\(j=1,2,\ldots\).** This includes the physical start \(S\)
and applies with the same T to all masks.

To see it, write \(N_D=N_D(d_0)\), and take
\[
 T=PL\operatorname{lcm}_D\big(\operatorname{ord}_{N_D^2}2\big).
\]
Then \(N_D(d_0+jT)\equiv N_D\bmod N_D^2\). Its quotient
M by \(N_D\) is an integer coprime to \(N_D\).
If M were square, both norms would have the same
squarefree kernel q greater than one. Both would give
integer solutions of \(x^2-qy^2=-1\) with positive
coordinates. Their **different** values of \(\nu_2(x)\)
exclude this. Indeed in the order \(\mathbb Z[\sqrt q]\)
all positive solutions come from odd powers of the least
unit above one. The generator has norm minus one since
a negative unit exists. Its real coordinate A is even,
because all its odd powers have odd real coordinate
when A is odd. In the expansion of any odd power, the
real part divided by A is odd. This is the
[Pell valuation argument](gfn_theta_raw_tail.md#prime-core-and-pell-depth)
in the integral order, including when \(d_0=2\).
Consequently M and \(N_D\) are coprime nonsquares.
Their divisor counts are both even and the later ordinary
bit is zero. Preserving the entire initial norm removes
the possible exceptional depths from the preliminary
single-factor argument.

It follows that **no nonzero value at the physical point
belongs to a periodic tail in section depth**, for even
a single fixed scalar H. The conclusion holds also if
only depths \(d=sL\) are used. If H had period P in s,
choose T divisible by \(PL\) and compare s with
\(s+T/L\). In particular a reversible finite-state
system, or an invertible linear recurrence over a finite
field, computing all later depths cannot return one at
the start. A homogeneous binary recurrence of order R
for the consecutive raw depths beginning at zero enters
its periodic regime no later than index R. This follows
by stabilizing the image of its R-dimensional transition
matrix. Thus \(H(S)=1\) requires \(R>S=184549376\)
for that model. For a start at d equal to two subtract
two from this lower threshold. If the recurrence is
only for consecutive s with \(d=sL\), the corresponding
threshold from zero is just 44. A delay register can
output one and then vanish, illustrating the transient
exception. No claim about an isolated input or a
recurrence truncated at that input follows.

The qualitative witness need not be economical. At
the physical depth,
\[
 T/(PL)\le\prod_D N_D^2<2^{2\cdot7650756\cdot333192697}.
\]
This argument uses no factorization algorithm to find
the target bit. It gives no useful generic time for
generating the order or evaluating the distant point.

### An unconditional statement for whole sections

For arbitrary odd t consider
\([z^t]U_{D^L} U_2^dG\), \(d\ge2\).
The series restricted to odd coefficients are linearly
independent as \((d,D)\) ranges over distinct depths and
odd products, even on any unbounded fixed odd class of t
modulo a power of two. In a finite collection put
\(m_i=2^{d_i}D_i^L\) and fix target i. For each other j
choose a distinct prime \(\ell_j=3\bmod4\) avoiding
\(m_i m_j(m_j-m_i)\), and prescribe t modulo its square
so that \(\ell_j\parallel 1+m_j t\). The target remains
nonzero modulo \(\ell_j\). Combine these choices with
the dyadic restriction by CRT. The resulting progression
of \(1+m_i t\) is primitive, so Dirichlet's theorem
gives a prime one modulo four. Its positive odd-even
circle count is one. Each off-target norm has an inert
prime to odd order, so gives zero. This realizes each
singleton on auxiliary odd t. The proof does not force
t to be an ordinary Lth power, nor does it yield a
nonzero value at the required t equal to one.

## A finite obstruction on true powers

The following quantitative statement does use true
integer powers with exactly the same odd D. Let P be
positive. For a given D suppose a pair of certified
primes r and \(p=2^{23}r+1\) from the list below
satisfies \(r\nmid P,\ p\nmid P,\ (D/p)=-1\).
Then for some \(0<j<2^{64}\),
\[
                h_D(S+jLP)=0.
\]
Indeed \(2^L\bmod p\) has order r. It lies in that
subgroup since \((2/p)=1\), and the nonidentity check
is below. As \(D^{Lr}=-1\bmod p\), the element
\(-D^{-L}\) belongs to the same subgroup. There is a
unique \(0\le j_0<r\) making
\((2^{44+j_0P}D)^L=-1\bmod p\). The two choices
\(j=j_0+r,j_0+2r\) preserve the strike but differ by
the multiplicative factor \(2^{LrP}\) at its lift.
This is not one modulo \(p^2\), by the test
\(2^{p-1}\ne1\bmod p^2\) and \(p\nmid P\).
One of them is a simple strike. Both have \(j<3r<2^{64}\)
and depth at least \(Lr\), which exceeds the sufficient
[Pell bound](gfn_theta_raw_tail.md#prime-core-and-pell-depth)
by many orders. For instance \(p<2^{85}\) gives
\(\log_2\epsilon_p<2^{42}(85+2/\log 2)<2^{49}\)
using the elementary class number estimate. The
required \(\nu_2(X)\) would exceed \(2^{82}\).
This proves existence within that horizon. An explicit
base-step scan through \(2^{64}\) choices is unnecessary
for the proof and would be expensive.

### Certificates on the whole grid

For \(m=2^{30}+1+2i\) take \(r=2^{31}m+1\).
The [checker](gfn_theta_fixed_section.py) requires one
base among 3, 5 and 7 to give minus one to exponent
\((r-1)/2\) modulo r. Every prime divisor would exceed
\(2^{31}>\sqrt r\), proving primality. For p require
\(2^{p-1}=1\bmod p\) and
\(\gcd(2^{2L}-1,p)=1\). The order at every prime
divisor then contains r, already above \(\sqrt p\).
Thus p is prime as well and the order of \(2^L\) is r.
The lift check above is explicit. To ensure
\(\operatorname{ord}_r 2>2^{58}\), test that no odd
prime divisor of m can be dropped from \(r-1\) in the
exponent, and that \(2^{(r-1)/16}\ne1\bmod r\).
The order contains both m and \(2^{28}\).

Compute the Legendre sign of each axis coordinate by
factoring only the small odd y and using reciprocity
at the underlying small primes. Compare the first
eight still active coordinates per axis and stage by
direct powering at p. Remove a cell from the witness
search as soon as the x and y sign vectors differ.
This certifies \((D/p)=-1\) for **some** guard,
without testing any physical prime label. The first
20,000 odd m produced 14 guards, missing 466 products.
The extended search reached 32 guards on candidate
41,542. The uncovered counts for the first 23 were

~~~text
3825168 1910886 955609 477537 238654 119269 59716
29993 15079 7498 3742 1892 935 466 239 116 56 33
19 9 2 1 0
~~~

The last needed pair was \(r=2305974888332001281\),
\(p=19343919396060932601806849\).
Thus the quantitative result holds for every D whenever
P has none of the 46 listed guard factors. This includes
periods smaller than \(2^{61}\), and even one common
multiple of all possible periods of binary linear
recurrences of order at most \(2^{58}\). In the latter
case every odd prime divisor of a period divides some
\(2^i-1\) with \(i\le2^{58}\), by factoring the
invertible part of the characteristic polynomial
over the binary field. Repeated factors add only a
power of two. Both guard orders exceed that threshold.
The bound on j is relative to P, which itself can be
extremely large.

If any physical bit is one, fix that entry and choose
its j for a given P. For the resulting pair of
multiplier inputs the difference matrix is nonzero.
From the [first-slice character bounds](gfn_theta_first_slice.md#both-calculations-ask-the-same-first-question),
at least .07661713430 or .08372283732 of the
respective first queries change, with the same j
for every query. The later power is outside the
original width. This is a shorter relative witness
than the order product, at the price of a restriction
on P and a statement about a fraction of masks.

## Two nearby sections and an explicit common zero

Take \(Q=65537\). Every x and y is a unit modulo Q.
In particular the right interval is strictly between
Q and \(2Q\) and the larger x are primes. Write
\(C(a)=(a^{65536}-1)/Q\bmod Q\). Then
\[
 \begin{aligned}
  D^L&\equiv1+64Q(C(x)+C(y))\pmod{Q^2},\\
  2^{16+32j}&=(Q-1)^{1+2j}
       \equiv-1+(1+2j)Q\pmod{Q^2}.
 \end{aligned}
\]
Consequently Q divides **every** norm at these depths,
and it is simple except when
\[
      C(x)+C(y)=(1+2j)/64\bmod Q.
\]
For all depths here above \(S-49\) a simple strike
forces the ordinary bit to vanish, again by the
Pell bound. The exceptional cells are disjoint over
the Q phases. The [checker](gfn_theta_fixed_section.py)
multiplies the two frequency polynomials at radix
\(10^7\), in decimal arithmetic with 14Q digits of
precision and exact nonnegative coefficients below
the radix. Folding once modulo \(z^Q-1\) gives all
counts. They sum to 7,650,756. The minimum is 74,
attained first at residue 47,614, and the maximum
is 169. No phase empties the board by itself.

| Depth | Residue | Possible nonzero cells |
| --- | ---: | ---: |
| \(S-16\) | 50,174 | 121 |
| \(S+16\) | 48,126 | 137 |
| \(S+48\) | 46,078 | 140 |
| \(S+16+32Q\) | 48,126 | 137 |

The four rows each passed a separate direct
64 by 64 check and direct powering at every listed
exception. At \(S+8\) Q does not divide any norm.
The final entry repeats all the exceptions, as a
control against continuing the disjointness claim
through a full period. The first three boards each
admit a sparse evaluation using only the listed
cells. **At S itself Q divides no norm**, so this
reduction cannot be transferred to the actual bit.

Every fixed D has a proved zero at one of
\(S+16,S+48\), and also one at \(S-16,S-48\).
Dividing d by L in the base logarithm, the largest
relative scaling is \(2^{48/L}\), at most
\((1-.694\cdot48/L)^{-1}\). The endpoint gaps on
each axis individually suffice to absorb this factor
after deleting its last entry for the positive sign
or first entry for the negative sign. Thus if any
physical entry is positive one can choose the sign to
retain it and use the [boundary exclusion argument](gfn_theta_first_slice.md)
on the first query. At least .02208457723 and
.02443556228 of the respective first masks change
in width at one fixed nearby d, even though here
\(d/L\) need not be integral. The two depths agree
modulo 16, so a binary Newton formula of degree below
16 in raw depth d cannot represent such a query on
the comparison domain. These are actual sections of G
at fixed \(D^L\), distinct from changing an ordinary
integer multiplier and raising it to L.

### Making all 74 residual bits vanish

Start with the minimizing phase, imposing
\(j=(64\cdot47614-1)/2\bmod Q\).
For \(p=2^a r+1\le2000000,\ a\ge6\), keep odd prime
r and prime p with two of order \(32r\) and
\(2^{p-1}\ne1\bmod p^2\). A sieve checks both
primes and the order follows from
\(2^{16r}=-1,\ 2^{16}\ne-1\bmod p\).
The odd subgroup of order r contains every \(D^{-L}\)
for \(p\nmid D\) since \(a\le22\). The residues
\(-2^{16+32j}\) enumerate this subgroup exactly once
over \(j\bmod r\). Group the remaining products by
the needed j, leaving nonunits for other primes.
In increasing \((r,p)\) order select the largest group
at each step, breaking ties toward the least j.
Require p and r distinct from Q and from every
previous p and r. Combine the selected residues
by CRT. The 74 cells need 26 such primes with largest
626,177. For each selected guard, changing j by
the combined period \(Q\prod r\) breaks all but one
possible double lift modulo p. All p exceed 74 so
75 consecutive trials suffice. The first representative
already had all 74 simple strikes on direct replay.

The entire fixed grid therefore has ordinary bit
zero at the **235-bit section depth**

~~~text
47349280340920280419264586678884566509747815368156785264094254827949904
~~~

The certificate uses only the phase counts and the
listed small modular powers. This distant depth
is neither S nor a multiple of L.

## Controls, cost and next test

The small direct circles and trial divisor counts
agreed on 64, 24 and eight cases at powers four,
eight and sixteen, with 11, four and three odd
answers. Seven square strikes at five survived the
first-order congruence control. In every panel a
positive simple strike at five occurred at depth
two, showing the need for the height condition.
At small guard primes 41 and 113 the order test
gave 76 possible strikes and 76 square-sign misses.
All 7,148 lift tests gave precisely one double lift
per eligible D. The norm-square preservation control
passed 69 cases with 27 direct nonsquare cofactor
checks. All 5,460 seed and mask combinations through
binary memory six entered a cycle dividing the
claimed common period after the permitted transient.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_fixed_section.py
~~~

The final low-priority Apple M4 run used .40 CPU /
.42 elapsed seconds, peak RSS 35,307,520 bytes.
Including the smaller checks and the incomplete
first signature list the four runs used 1.12 CPU /
1.21 elapsed seconds, peak RSS 36,519,936 bytes.
No training, new physical outcomes, GPU or cloud
work. These results await independent review.

The original [23-call price](gfn_theta_balanced.md#conditional-price-and-checks)
still allows 1,133,684.234 seconds per equal-cost
reply after the slower proof, retries, replay and
setup. No value at the requested depth became cheaper
to read. Credit 0% time saved, 1.0000× against the
[124,636.58 T4-year projection](gfn_rectangle.md#matched-cost-results).
The difference between a finite prefix and a true
recurrence is essential. The next test is whether a
bounded identity valid only near S can transfer the
sparse neighbor values to the one missing depth,
while including its correction terms and any
necessary exceptional cells.
