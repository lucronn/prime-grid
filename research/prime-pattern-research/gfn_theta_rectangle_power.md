# Ordinary integer powers in the multiplicative sections

## Protocol before the checks · December 21, 2026

Take \(L=2^{22},\ K_0=2^{44},\ X=(DK)^{L/2}\) with
the [physical products](gfn_rectangle.md#census-and-proof).
The old [shifted witnesses](gfn_theta_rectangle_sum.md)
used arbitrary n near \(K_0^L\). Require \(n=K^L\) for
an ordinary positive integer K instead.

* Check the exact power spacing. Predict every positive
  ordinary bit on the physical rectangle has prime core
  q with \(X+Y\sqrt q\) itself the fundamental unit.
  Use the [Pell valuation and Poisson argument](gfn_theta_raw_tail.md#prime-core-and-pell-depth)
  but remove the Euler factor at three, and also at five
  on the panel \(5\nmid D\). Require the resulting bound
  to force \(q\ge2^{49}\) everywhere and \(q\ge2^{50}\)
  on the second panel. Check the constants by outward
  inequalities and a second numerical evaluation. Test
  failure of dropping the five-divisibility condition.
* For small powers four and eight screen even bases prime
  to three, with X at most 100,000. Compare literal prime
  exponents with the ordinary parity, fundamental negative
  Pell coordinate and predicted signs. Require a failure
  of fundamentality outside the height range on a general
  X. Use small prime q with the specified signs to compare
  the analytic estimate with numerical L values from the
  finite even-character log-sine formula.
* For \(p=167772161\) search K of the form
  \(2^{44}\pm 2^a j\) with \(1\le j\le1024\) at every
  \(1\le a\le44\), keeping K positive. For each sign and
  stride require two different lifts at \(p^2\) per
  residue of \(K^L\bmod p\). Determine the largest
  stride allowing both directions within the physical
  width using the worst inward half-width, and the
  full shift-preserving one-sided prefix needed at a
  equal to 44. Verify directly against the alternative
  root on a complete set of 40 engineered residues.
  Reject any claimed zero on inadequate coverage.
* Keep the full matrix, singleton and unconditional zero
  claims separate. Charge all required evaluations,
  proofs and replay. No new target primality labels or
  physical powers. Use a tiny low-priority local run.

For the negative direction near the full stride, fewer
than 40 positive K can exist. Record incomplete directions
as such and require full coverage in each direction
actually used for a zero witness. The one-sided control
at a equal to 44 uses only the plus sign.

## What changes at an ordinary power

Write \(O_D(K)=[z^{1+(DK)^L}]\Delta T^4\) for even K.
The desired input is \(K_0=2^{44}\). The relative gap
from \(K_0^L\) to the next ordinary power is at least
\(L/K_0=2^{-22}\) by the binomial theorem. The previous
auxiliary interval of relative width \(2^{-800000}\)
contains **no** ordinary powers. Also every prime divisor
of \(1+(DK)^L\) is one modulo \(2L\), so neither the
small designated primes nor the inert guards of the
previous singleton construction can occur.

There are three surviving restrictions. A positive bit
at the target has a prime core above a stronger explicit
threshold. At each physical D an ordinary power forcing
zero exists on both sides of the target with many low
bits fixed. On an unbounded interval simultaneous zeros
of all 7,650,756 entries exist in every residue class
of the even multiplier. None of these implies that a
particular unknown position has a positive bit.

## Prime cores at the target

If \(O_D(K_0)=1\), the divisor parity forces
\(X^2+1=qY^2\) with q prime, since all primes are one
modulo four and \(X^2+1\) is a nonsquare. By the
[negative Pell identity](gfn_theta_raw_tail.md#prime-core-and-pell-depth)
\[
  X+Y\sqrt q=(A+B\sqrt q)^m,\qquad
  m\text{ odd},\quad \nu_2(A)=\nu_2(X)=92274688 .
\]
Here \(\epsilon=A+B\sqrt q\) is the fundamental unit
of norm minus one and both coordinates are positive.
If \(m\ge3\) then \(X\ge4A^3+3A\), impossible since
\(X<2^{166596349}\). Hence **m is one**. In particular
\(\log_2\epsilon>\log_2 X>166096400\) by the
[physical endpoint widths](gfn_rectangle.md#census-and-proof).
The same argument works at shift 48 using its larger
2-adic valuation and the same lower height.

Write \(\chi=(\,\cdot\,/q)\). Since \(D K_0\) is
prime to three, \(qY^2=2\bmod3\), so \(\chi(3)=-1\)
by reciprocity. Likewise \(\chi(5)=-1\) when \(5\nmid D\),
and \(\chi(5)=1\) when \(5\mid D\). This extra information
allows smaller upper bounds for the regulator.

### Removing known negative signs before the Poisson split

Take \(P=3\) or 15, where every prime dividing P has
negative sign. Use \(c=\varphi(P)/P,\ b=\prod_{p\mid P}(1+1/p)\)
and let w be the number of prime factors of P. Set
\(\delta=(c/2^w)^2\). With the [same Gaussian sums](gfn_theta_raw_tail.md#extending-the-bound-through-46-bits),
\[
 S(t)=\sum_{n\ge1}\chi(n)e^{-\pi n^2 t/q},\qquad
 T(v)=\sum_{n\ge1}e^{-\pi n^2 v},
 \qquad S(t)=t^{-1/2} S(1/t),
\]
one has
\[
 bL(1,\chi)=\frac1{\sqrt q}\int_0^\infty
               \sum_{d\mid P}S(d^2t)\frac{dt}{\sqrt t}.
\]
This follows termwise in the finite d sum by changing
variables in the convergent split integral. The sum
inside is exactly the theta sum with all n sharing
factors with P deleted, by the signs of those primes.

Below \(\delta\), reflect each term separately and take
absolute values. Its contribution is bounded by
\[
 \frac1{d\sqrt q}\int_{1/(d^2\delta)}^\infty
               T(u/q)\frac{du}{u}\le\sqrt{\delta}
\]
using \(T(v)\le1/(2\sqrt v)\). This part costs at
most c. Above \(\delta\), bound the absolute values
of the restricted coefficients by one before applying
inclusion and exclusion. The result is at most
\[
 \sum_{d\mid P}\frac{\mu(d)}d
               A\left(\frac q{\delta d^2}\right),\qquad
 A(Q)=\int_{1/Q}^\infty T(v)\frac{dv}{\sqrt v}.
\]
For \(Q\ge1\), the Gaussian reflection used previously
gives
\[
 A(Q)=\tfrac12\log Q-1+Q^{-1/2}+E(Q),
      \qquad 0\le E(Q)<2/57 .
\]
In fact the error is the sum of
\(\int_1^Q T(v)\,dv/v\) and
\(\int_1^\infty T(v)\,dv/\sqrt v\), bounded by
\(2\int_1^\infty T(v)dv\). The \(Q^{-1/2}\) terms
cancel since \(\sum\mu(d)=0\). The constant minus one
cost cancels the reflected bound. Keeping the upper
error only at positive Möbius signs yields
\[
 bL(1,\chi)<
 c\left(\tfrac12\log q+\log(2^w/c)
       +\sum_{p\mid P}\frac{\log p}{p-1}\right)
   +\frac{2}{57}\sum_{\substack{d\mid P\\\mu(d)=1}}\frac1d .
\]
All logarithms here are natural. For P equal to three
the bound on L is
\(\frac14\log q+\frac34\log3+1/38\).
For 15 it is
\[
 \tfrac16\log q+
       \tfrac13\left(\log(15/2)+\tfrac12\log3+
                          \tfrac14\log5\right)+4/171 .
\]

The class number formula bounds \(\log_2\epsilon\)
by \(\sqrt q L(1,\chi)/(2\log2)\). At \(q=2^{49}\)
the first bound gives 159,877,761 bits rounded up,
and at \(q=2^{50}\) the second gives 164,310,996.
Even using \(.693<\log2<.694,\ \log3<1.099,\)
\(\log5<1.610,\ \log(15/2)<2.015,\ \sqrt2<1.415\)
gives less than 161 million and 165 million respectively.
The bounds increase with q. Thus a positive ordinary
bit forces **\(q>2^{49}\)** throughout and
**\(q>2^{50}\)** when \(5\nmid D\). Every prime
divisor below the applicable cutoff must have even
multiplicity. No new census to these depths is assumed.

## Finite zeros on genuine powers

For any even K and odd D, the [simple Pell bound](gfn_theta_raw_tail.md#prime-core-and-pell-depth)
already excludes a prime core less than \(2^{32}\).
Indeed \(\nu_2(X)\ge2^{21}\), whereas the regulator
bound there is below \(2^{15}(32+2/\log2)<2^{21}\).
Hence just one exact first power of
\(p=167772161=40L+1\) forces \(O_D(K)=0\).

The [checker](gfn_theta_rectangle_power.py) proves p
prime by trial division. Every physical D is a unit
since both axes are smaller than p. The nonzero Lth
powers modulo p form a group of size 40 containing
minus one. In each direction enumerate \(K_0\pm2^a j\)
and keep two distinct \(K^L\bmod p^2\) for each of
the 40 classes modulo p. For any D, use the pair
with class \(-D^{-L}\). Both candidates have the
divisor p and at most one can have its square. Thus
one of the two gives a **proved zero**. This is a
cover of positions, allowing different K for different D.

| Stride exponent a | Required plus prefix | Required minus prefix |
| ---: | ---: | ---: |
| 1 | 194 | 265 |
| 30 | 252 | 208 |
| 31 | 164 | 241 |
| 32 | 227 | 200 |
| 33 | 187 | 267 |
| 44 | 181 | No positive K |

At a equal to one the change of \(\log_2(K^L)\)
is below .000183 in either direction by
\(-\log(1-u)\le u/(1-u)\) with \(u=530/2^{44}\).
At a equal to 32 at least one whole prefix lies within
the original width in \(D K\). Indeed the two
available margins sum to
\((D_{\max}-D_{\min})K_0\), and
\[
 2 D_{\max}\,227\cdot2^{32}
      \le (D_{\max}-D_{\min})K_0 .
\]
This is the largest stride exponent passing that
particular two-sided sufficient check. **If a physical
entry is one**, any representation of its ordinary bit
on the even K in this width by the binary Newton basis
\(\binom{K/2}{j}\bmod2\) requires degree at least
\(2^{31}\). All lower terms depend only on
\((K/2)\bmod2^{31}\) by Lucas, but the actual one
and a proved zero agree through those bits. A basis
in K itself requires degree at least \(2^{32}\).
The varying K probes can change the base valuation
and the available proof algorithm. This claim is about
the actual coefficient at these arguments. It gives
no lower bound for a reader specialized to \(K_0\).

## Whole rectangles on unbounded ordinary powers

For every even K class modulo an arbitrary fixed period
the all-zero vector on the **entire** rectangle occurs
at arbitrarily large ordinary powers. Refine the class
to fix K modulo three as well. Each \(1+(DK)^L\)
then has the same nonzero residue r modulo three since
every D is prime to three. For each D choose a fresh
prime \(p_D\equiv1\bmod 2L\) and \(p_D\equiv-r\bmod3\),
avoiding the period and products, by Dirichlet's theorem.
Choose \(K\bmod p_D\) making \((DK)^L=-1\). Of the
lifts modulo \(p_D^2\) exactly one retains the higher
divisibility by the nonzero derivative. Choose another
and combine by CRT. Every designated first power has
cofactor two modulo three, a nonsquare, hence zero
ordinary parity. Consequently an exact periodic sum
on all even K for any fixed binary weights must vanish
identically. The construction gives no short common K.

For the reverse singleton direction one can impose the
same zero guards except at the desired d, avoiding all
prime factors of \(d^L-D^L\) when choosing the other
guards. Fix the class modulo a power of two to that
of \(K_0\), and fix K prime to three. On the resulting
progression \(K=a+bt\), the polynomial
\(1+(d(a+bt))^L\) is irreducible over the rationals
by affine substitution into a cyclotomic polynomial.
It has no fixed prime divisor. At primes dividing b
the restrictions avoided a forced target hit, and at
any other prime one may take K zero modulo that prime.
The Bunyakovsky conjecture would give infinitely many
designated primes and thus full independence on these
unbounded ordinary powers. This implication is
conditional. The previous Dirichlet singleton proof
on linear indices does not supply it.

## Checks and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_theta_rectangle_power.py
~~~

The fourth and eighth powers gave 31 and two ordinary
ones among 106 and six inputs, respectively. All direct
circle counts matched the prime exponent rule. Ignoring
five-divisibility gave six wrong signs. At \(X=268\),
\(X^2+1=17\cdot65^2\), but the fundamental coordinate
is four, showing the need for the height condition.
The Gaussian bounds matched their unsimplified sums
and all 38 small log-sine checks, including 18 with
both signs. The next integral bit threshold failed
each sufficient estimate. Of 88 directional prefixes
80 covered the group and eight were incomplete. In
all 3,200 engineered cases a lift making the first
choice a square hit left the second hit simple.

The single low-priority Apple M4 run used .25 CPU
and .25 elapsed seconds, peak RSS 16,809,984 bytes.
No GPU, cloud or new physical prime labels. The analytic
bounds and the finite obstruction await independent
review. They do not evaluate an unknown weighted
rectangle at \(K_0\). Credit 0% savings and 1.0000×
against the [earlier matched model](gfn_rectangle.md#matched-cost-results)
of 124,636.58 T4-years including proof and replay.
The remaining question is whether the common zero
construction can be localized to the physical width
for whole weighted blocks, or whether another identity
can read one scalar directly at the isolated power.
