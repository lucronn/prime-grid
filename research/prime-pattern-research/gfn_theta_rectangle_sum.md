# Multiplicative sections near the physical shift-44 rectangle

## Protocol before testing · December 21, 2026

Use the [complete rectangle](gfn_rectangle.md#census-and-proof),
\(L=2^{22},\ S=44L\), and the ordinary coefficient
\(F_D(n)=[z^{1+D^L n}]\Delta T^4\). The desired scalar
at \(n=2^S\) is the sum over \(D=xy\) with arbitrary
binary row and column weights. Test whether the two
commuting sums of multiplicative section operators collapse
to a short linear basis on a common neighborhood of that n.

* Fix the least prime y on the right and vary x over
  the entire left axis. Separately fix the least x and
  vary every y. For each target product d seek one
  auxiliary \(n=2^S+t2^{17000000}\) with
  \(0<t2^{17000000}<2^{S-800000}\) on which that
  coefficient is one and all 2,765 others on the axis
  are zero. Choose \(1+d^L n=P u^2\) with a small
  prime P one modulo eight, square modulo d, and
  \(P\nmid u\). Require an explicit bound on u and
  the complete CRT cost. These are existence proofs
  for auxiliary indices. Keep all actual labels unknown.
* First impose divisibility of u by the odd Fermat
  primes 3, 5, 17, 257 and 65537 that are units on d.
  For an off-target product D this forces any valuation
  one of \(D^L-d^L\) there. Seek either one inert prime
  or two distinct split primes with this valuation.
  Add odd primes through 193 if necessary. Check the
  finite residue pairs with binary sets and an independent
  direct subrectangle. If some pairs remain uncovered,
  assign private inert primes between 450,000 and
  600,000 and solve one local square condition per pair.
  Reject the claim on any missed pair, unavailable lift,
  missing prime P or inadequate interval bound.
* On disjoint small rectangles with L equal to four
  and eight, compare the operator sum to literal circle
  enumeration for all binary weights. Compare witness
  logic to the parity formula. Test a false unshifted
  multiplication rule, and show why just one split
  prime to exponent one cannot force zero. Do not
  price a speedup for a reduction in operator calls
  alone. Use a single low-priority CPU and no physical
  powers, prime labels, GPU or cloud calculations.

## The multiplicative reduction and its limitation

Set \(G=z^{-1}\Delta T^4\) and let \(U_a\) keep the
coefficients at multiples of a, dividing their indices
by a. Then **one ordinary rectangle answer** is
\[
 [z^{2^S}]
 \left(\sum_x b_x U_{x^L}\right)
 \left(\sum_y c_y U_{y^L}\right)G .
\]
Indeed \(U_a U_b=U_{ab}\) even without coprimality.
The shift must precede both operators. Omitting it
always gives zero at the physical even index. This
identity involves just 5,532 axis operators, but it
does not make their intermediate series cheap to read.

Two finite claims hold on the narrow common domain
\[
       2^S<n<2^S+2^{S-800000},\qquad 8\mid n .
\]
Fix \(y=96517\) and take all x, or fix \(x=409237\)
and take all y. In either case, for **every** low
class of n modulo \(2^{17000000}\) consistent with
the domain, the vector of 2,766 values \(F_D(n)\)
takes each singleton pattern and the all-zero pattern.
In particular each axis requires 2,766 independent
functions in any linear representation valid throughout
the domain, even after fixing those low bits.

For a second consequence take any nonempty binary sum
on one of the two axes. As a function of the integer
\(t=(n-2^S)/8\) over this finite interval, its degree
in the Newton basis \(\binom{t}{j}\bmod2\) is at least
\[
                       2^{16999997}.
\]
All lower terms are periodic modulo that power of two
by Lucas' theorem. The same low class contains both
answers, contradicting such periodicity. Even the
additional restriction to **dyadic integer Lth powers**
can preserve both answers. Choose \(n\equiv2^{4L}
\bmod 2^{4L+24}\) by fixing the low class. Its odd part
is one modulo \(2^{24}\), hence an Lth power in the
2-adic integers by the successive square map on
\(1+4\mathbb Z_2\). These indices are auxiliary.
Neither claim requires a witness n to be an ordinary
integer Lth power. A reader specialized to the lone
value \(n=2^S\) can escape both restrictions.

## Finite certificates for the two axes

For odd \(M=1+D^L n\) the coefficient counts positive
even-odd representations modulo two. A prime three
modulo four to odd exponent gives zero by the
sum-of-two-squares theorem. On nonsquares without this
obstruction the count is
\(\prod_{q\equiv1\bmod4}(1+\nu_q(M))/2\), by the
usual signed representation formula, with eight
orientations for each positive even-odd pair. Two
distinct split primes to odd exponent therefore force
zero, and \(M=P u^2\) with \(P\equiv1\bmod4\) prime
and \(P\nmid u\) forces one.

Write the designated D as \(d=fa\), where f is the
fixed prime on the other axis and a varies. Put
\(m=d^L\). Choose a prime \(P\equiv1\bmod8\) between
one million and 1,100,000 which is a square modulo
every prime dividing d. The [checker](gfn_theta_rectangle_sum.py)
proves all the ordinary small primes by a sieve and
tests the residue symbols. For any allowed low residue
r put \(s=17000000\) and require
\[
  Pu^2\equiv1+mr\bmod m2^s,\quad u\equiv1\bmod P,
  \qquad n=(Pu^2-1)/m.
\]
The odd prime roots lift by their unit derivatives.
The right side divided by P is one modulo eight and
so has a dyadic square root. This chooses one class
of u modulo \(m2^sP\) and gives the required low
bits of n.

For another position \(D=fb\) we have
\[
       1+D^L n=1+(b/a)^L(Pu^2-1).
\]
Impose \(u=0\bmod q\) at each of the common guard
primes q prime to d. Then \(q\parallel a^L-b^L\)
forces \(q\parallel 1+D^L n\). Checking this for all
pairs needs only two small residue lists per q.
Set \(c=2^{\nu_2(q-1)}\), which divides L on the list.
For units, \(a^L=b^L\bmod q\) is equivalent to
\(a^c=b^c\bmod q\) by the cyclic group order.
When these agree, raising to \(L/c\) preserves the
valuation of the difference since q is odd. Group
the cth powers first modulo q and then modulo its
square. The symmetric difference of the two groups
marks the exact first powers for the chosen row.
Nonunits never contribute an exact first power.

With just the five odd Fermat primes, 92 and 2,470
ordered pairs remain unguarded in the two tests.
Adding odd primes in order through 193 leaves zero
and 66. The first family needed 40 guards in total
and the second used 45. The first \(32\times32\)
block on each axis was checked by direct powers at
every guard. The lists used 12 and 41 different
target primes P, respectively, with largest values
1,001,041 and 1,007,681.

The 66 remaining ordered pairs require at most five
private guards per target. Choose distinct inert primes
q above 450,000 and below 600,000 with
\[
              u^2=(1-(a/b)^L)/P\bmod q
\]
a nonzero square. The checker found all such primes
within the first 18 probes per target. Between the two
lifts u and \(u+q\), the off-target values have distinct
residues modulo \(q^2\) by the unit derivative, both
zero modulo q. Choose the one giving valuation one.
Every added guard is compatible by the Chinese
remainder theorem. Primes used for one singleton
certificate can be reused for other certificates.

### Height of the witness

The complete modulus in u is below
\(m2^{s+21+45\cdot17+5\cdot40}=m2^{17000986}\).
The [endpoint bound](gfn_rectangle.md#census-and-proof)
gives \(m<2^{148643321}\). The available interval
between the two positive square roots from the bounds
on n has width greater than
\[
       \frac{\sqrt{m}\,2^{S/2-800000}}{4\sqrt P}
               >m2^{17153000},
\]
by rationalizing the difference, since \(S=184549376\).
It contains a representative of the chosen class.
This proves the finite claims without constructing
target-size roots. For the zero vector, assign a
distinct inert prime q larger than the axes to each
of the 2,766 products and impose \(1+D^L n=q\bmod q^2\).
For example the interval 450,000 to 600,000 has more
than 2,766 such primes by the same sieve. Including
the low bits, the modulus in n is below
\(2^{s+40\cdot2766}\), much shorter than the available
interval. The all-zero vector also exists in every class.

## Unbounded extension and checks

On an **unbounded** progression one can isolate all
7,650,756 products at once. For a designated d, take a
distinct inert prime q for each other D, avoiding all
divisors of \(dD(d^L-D^L)\) for that pair. Impose
\(1+D^L n=q\bmod q^2\) and the chosen low class. For
the resulting progression \(n=n_0+Kj\), the value
\(1+d^L n_0\) is coprime to \(d^L K\). Dirichlet's
theorem gives infinitely many primes in that progression
of designated values. This proves linear independence
on the unbounded domain without a corresponding
short-interval assertion for the whole rectangle.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_theta_rectangle_sum.py
~~~

At fourth and eighth powers the 80 scaled binary masks
agreed with direct circle enumeration. Dropping the
shift changed 16 answers. At \(d=5,\ L=4,\ P=41,\)
\(u=669,\ n=29360\), the designated entry is one and
the \(D=7\) entry zero, with three to exponent one
there. The successful entry has 41 to exponent one,
showing why a lone split guard does not suffice.

The two Apple M4 replays used .51 CPU seconds and
.53 elapsed seconds total, peak 28,377,088 bytes. The
calculation requires no new prime labels, GPU, cloud
or target-size powers. A separate argument review checked
the odd guards, lifting at the prime factors of d, the
2-adic square condition and the witness width against
the total modulus. These certificates constrain linear bases
and low-degree interpolation on the shared shifted
series. The exact scalar and nonlinear sharing remain
open. Credit 0% saved, 1.0000×, against the
[same-rectangle model](gfn_rectangle.md#matched-cost-results)
of 124,636.58 T4-years with its stated premium, screening,
proof and replay assumptions. A more specific test would
use cancellations imposed by the exact n power before
applying either axis sum.
