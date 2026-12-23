# Can a rotation replace part of Miller's power?

## Protocol before the replay · December 23, 2026

The [GRH comparison](mersenne_miller_depth.md) leaves one long
power chain even if we know which base to use. Try dividing the
odd exponent by the Mersenne exponent itself. For an odd prime
$p$, set $M=2^p-1$, $d=(M-1)/2$, $D=d/p$. Require a coprime
base raised to $D$ to be a signed power of two modulo $M$.
Check whether this is a stronger screen and whether the
shorter exponent shortens the proof.

* Exhaust the units and nonunits for odd prime exponents through
  13. Compare against ordinary Miller, enumerate the actual
  rotation targets, and check the count by a separate group
  calculation. Include a composite that separates these screens,
  a sign error, and a nonunit. Then repeat the earlier prime-base
  set for every odd prime exponent through 127. Count the extra
  composite candidates rejected, allowing the original early
  stop. A single passing base gives only a necessary condition.
* For $p=334424399$, bound the depth of a fixed exponent test
  against signed rotations, even granting GRH. Also price
  ordinary positive addition chains for the quotient and its
  multiples, keeping work and depth distinct. Test the digit
  period and weight bounds exhaustively at small sizes. Check
  the target by integer bounds and an independent calculation.
  Retire this route if the depth improvement is below 0.01%
  even before charging extra products, additional bases or proof.
* Use public arithmetic controls and one low-priority CPU
  thread. Keep the full-size candidate untested and the same
  delivery budget. No screening holdouts or device allocation.

### Extra check before the digit replay

For $L=p-1$ and $x=tD\bmod d$, predict that the bit differences
of $3x\bmod d$ and $x$ give a minimum signed representation
of $2x$ on a circle of length $L$. At the target, the order of
2 modulo $p$ appears to be $L/2$, an odd number. This predicts
exactly $2(\lfloor p/3\rfloor-\lfloor p/6\rfloor)=111474800$
nonzero terms for every $t$ coprime to $p$. Test the minimum by
shortest paths for every residue at lengths 2 through 13, and
by a separate carry minimization at the small prime exponents.
Check both cosets by streaming binary expansions of fractions
with denominator $p$. Include a broken wrap and a multiple of
$p$ as controls. Compare the price of signed digits with the
optimistic allowance from fewer squarings.

## A stricter test with a shorter exponent

For $p=334424399$, replacing the Miller exponent by $D$
can save at most **29 squares** versus shifted Miller in a
binary loop. Even optimal signed digits then require at least
**111,474,799** multiplications or divisions by the base after
initialization. This comparison grants the same base to both
methods. It concerns this power computation, with no estimated
GPU speedup.

Fermat's little theorem gives $p\mid d$. For a prime $M$,
the nonzero residues form a cyclic group of order $2pD$.
The subgroup $H=\{\pm 2^i:0\le i<p\}$ has order $2p$, since
2 has order $p$. Thus every unit $a$ must satisfy

$$
a^D\bmod M\in H.
$$

Testing the canonical residue takes a bit count. It must have
one bit set or one bit clear in the $p$ positions. Raising it
to $p$ gives $\pm1$, so every pass implies an ordinary Miller
pass. Any failure certifies compositeness unconditionally.
Under Dirichlet GRH we could use the same sufficient base cutoff
as Miller. A single passing base still leaves the proof open.
[Witness bound and subgroup argument](mersenne_miller_depth.md)

For example, $M_{11}=2047=23\cdot89$. Base 11 gives
$11^{1023}\equiv-1$ but $11^{93}\equiv1385$, which fails the
bit count. Among all 1,936 units the number of passes drops
from 242 to 22. Base 3 already rejects 2047 in either test.

More generally, suppose $p^2\nmid d$, as checked by modular
powering at the target exponent. With $k$ distinct prime
divisors of $M$, exactly $1/p^{k-1}$ of the Miller passes
survive. Indeed 2 has order $p$ in each prime-power component.
Each component's cyclic unit group therefore has $p$ roots of
unity of order dividing $p$. All belong to the image of the
$D$-th power map because $\gcd(p,D)=1$. Negation preserves the
image since $D$ is odd. Miller accepts $2p^k$ image elements,
allowing independent rotations in the components with one common
sign. The new test accepts $2p$, enforcing a common rotation.
The fibers have equal size. This count is for uniform units.
It does not give the frequency of misleading passes at base 3.

## How much can an exponent shrink?

For a fixed exponent $E$ required to send **all** units of a
prime $M$ into $H$, necessarily $D\mid E$. Apply the requirement
to a generator modulo $M$ and use that the quotient by $H$ has
order $D$. The same conclusion follows if one common exponent
must work for all bases through the classical GRH bound, assuming
GRH, because those bases generate the unit group. Comparing
$a^u$ and $a^v$ up to a signed rotation is the same condition
with $E=u-v$. This argument leaves base-dependent choices open.
[Bach, 1990](https://doi.org/10.1090/S0025-5718-1990-1023756-8)

Multiples $tD$ give necessary conditions for primes. The
implication back to Miller above uses $t=1$. For $p=11$ the
mixed square root $622$ fails Miller and passes at $t=2$.

Write $L=p-1$. Since $2^{L-29}<D<2^{L-28}$ at this target,
a multiplication circuit constructing a positive power $tD$
from exponent 1 needs at least $L-28=334424370$ layers,
even with parallel products. This follows by doubling the
maximum possible exponent per layer. A fused square with a
free multiplication by $a$ or $a^{-1}$ can reach at most
$2^{j+1}-1$ after $j$ steps from exponent 1. The minimum is then
at least 334,424,369 squares, against 334,424,398 in shifted
Miller. The optimistic reduction is below 0.000009%. An ordinary
binary expansion of $D$ attains that square count but also uses
167,189,981 multiplications by the base after its leading bit.

## Signed digits and the two orbits

Let $x=tD\bmod d$ be canonical and $p\nmid t$. Reduce exponents
of two in any signed expansion modulo $L$, since $2^L=1\bmod d$.
Let $y=3x\bmod d$. The minimum number of signed powers of two
needed to represent $x$ modulo $d$ equals the number of positions
where $x$ and $y$ differ.

To see this, add $x$ to its one-place left rotation using
end-around carry. Take the initial carry to be the integer part
of the sum of the two canonical operands divided by $d$, so
the last carry equals the initial one. At a mismatch the rotated
bit plus the incoming carry is 1. The outgoing carry is therefore
the original bit, so the next position agrees. Thus the digit
differences $y_i-x_i$ give a circular nonadjacent expansion
of $2x$, equivalent to one of $x$ by rotation.

For minimality, in an ordinary signed expansion we can cancel
opposites and carry repeated equal bits. The minimum weight $f$
satisfies $f(2m)=f(m)$ and
$f(2m+1)=1+\min(f(m),f(m+1))$. Adjacent values differ by at most
one, so the even child of an odd argument is always optimal.
This proves finite nonadjacent minimality, with the unit case
taken directly. Now repeat the circular difference pattern $j$
times to obtain a finite nonadjacent expansion. Repeating any
competitor produces an integer differing by $C(2^{jL}-1)$
for a fixed integer $C$. Correcting that difference costs at most
$2f(C)$ terms independently of $j$. Divide by $j$ and take
the limit to obtain circular minimality.

The digits of $x$ are one length-$L$ period of the fraction
$(t\bmod p)/p$. For each remainder $r$, the corresponding bits
of $x,y$ compare $r/p$ and the fractional part of $3r/p$
against $1/2$. They differ precisely on

$$
(p/6,p/3)\ \cup\ (2p/3,5p/6)
$$

in remainder coordinates. Here the order of 2 modulo $p$ is
$L/2=167212199=7\cdot11^3\cdot131\cdot137$, certified by
removing each prime divisor from the proposed order. It is odd,
so negation interchanges the two cosets. Each coset is traversed
twice and the interval union is symmetric under negation.
The mismatch count in either case is exactly

$$
W=2(\lfloor p/3\rfloor-\lfloor p/6\rfloor)=111474800.
$$

For $t=1$, $3D<d$ so the ordinary difference expansion of
$2D$ gives this same weight without wrap after dividing by two.
Every signed binary loop with $p\nmid t$ thus needs at least
$W-1$ extra base operations. To repay them with 29 saved squares,
each would have to cost under $2.602\cdot10^{-7}$ of one square
on average. This ratio gives the break-even price.
If $p\mid t$, a nonzero $tD$ already has magnitude at least $d$.

## Reusable intermediate powers

For ordinary positive addition chains, binary weight is at least
$W$ because any expansion is also a circular signed expansion.
Schönhage's inequality then gives at least

$$
\left\lceil\log_2 D+\log_2 W-2.13\right\rceil
=334424395=p-4
$$

products for $D$ or a positive multiple with $p\nmid t$.
These are total products, including squares. Compare with
334,424,396 square-minus-two updates in the
[shortened Lucas–Lehmer proof](mersenne_ll_endpoint.md).
The operations have different costs, and the lower bound gives
no chain attaining it. [Schönhage, 1975](https://doi.org/10.1016/0304-3975(75)90008-0)
· [Altman, Theorem 1.6](https://arxiv.org/pdf/1409.1627)

There is also an elementary bound allowing both products and
quotients of earlier powers at unit cost. Write $A$ for maximum
absolute exponent, $V$ for largest ordinary signed weight so far,
using the minimum weight per exponent, and $b=\log_2(4/3)$. After discarding zero and
redundant powers, split the chain into blocks each starting
with a doubling followed by $k$ non-doublings. Sign changes may
be free. With $F_1=F_2=1$, a block increases $A$ by a factor
at most $F_{k+3}$ and $V$ by at most $F_{k+2}$. Immediately
after doubling the two largest magnitudes are bounded by
$2A,A$, and the two largest weights by $V,V$. Every later
non-doubling adds at most the two largest previous values for
each bound. Equal absolute exponents would double or cancel.

The product $F_{k+3}F_{k+2}^b$ is at most $2^{k+1}$. For $k=0$
there is equality, and each successive ratio is
$(1+1/z)z^b$ for $z=F_{k+3}/F_{k+2}\in[3/2,2]$. This is increasing
on the interval and equals 2 at its right endpoint. Consequently
$AV^b$ from the initial value 1 grows by at most $2^j$ after
$j$ operations ending at a block boundary. This gives at least
$\lceil\log_2 D+b\log_2 W\rceil=334424381=p-18$ total operations
for the same exponents, even with division. Both work bounds
concern formal exponent chains, leaving identities exploiting
a particular residue outside their scope.

## Replay and decision

Run `python3 mersenne_miller_rotations.py` with Python 3.10 or later.
The [replay](mersenne_miller_rotations.py) checked all 10,403
residues across the five small moduli, then 17,140 prime-base
pairs. The only removed prime-base pass was $(p,a)=(11,11)$.
The first witness was identical for each of the 19 composites.
All bases passed for the 11 primes. An independent FLINT run
using explicit sets of signed residues and a sieved base list
reproduced the result.

All 16,368 shortest-path distances and 1,715 separate signed
carry minima agreed. Dropping the wrap broke 7,260 distances.
The interval count held for all 956 tested multipliers covered
by the full-order or odd half-order condition. Outside it, 658
multipliers gave different counts. Two streamed half-periods
gave full binary weights 167,189,982 and 167,234,416. A separate
GMP computation recovered the first from the low end by solving
$pX+1=2^{L/2}$ in blocks of 65,536 bits and duplicating the
period. The main and independent runs took 0.61 and 0.25 CPU
seconds on one Apple M4 thread, with peak resident size below
46 MB each. These are checks of exponents and small inputs.

Retire the common rotation test as a speed shortcut. It tightens
the residue condition while leaving nearly the full power chain.
The GRH bound still concerns witness selection. The target
primality question and campaign estimate remain open.
