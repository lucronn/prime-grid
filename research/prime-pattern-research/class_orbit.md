# A short relation at the prime above two

## Protocol · 2026-12-16

On the [TF28 block](eta.md) put
\(k=2^v a,\ a>1\) odd, \(e=n-2+v,\ Q=2^e a,\ N=4Q-1\).
Let \(\alpha=(1+\sqrt{-N})/2,\ P=(2,\alpha)\),
and \(A=(a,\alpha)\) in \(R=\mathbb Z[\alpha]\).
The relation \(P^e A=(\alpha)\) is available before
any test. An even-order class proves compositeness.
Can the relation expose one cheaply? Try a second
principal relation of small determinant, a direct walk
to a class equal to its inverse, known perfect powers,
genus characters and lifts of the order at two.

* Derive a finite lower bound on the first return of
  \(P\). For \(m=qe+r\) write a generator of
  \(P^r\bar A^q\) in the basis \(2^r,\alpha\). Use the
  resulting positive binary form and a short congruence
  in its cross term. The exploratory calculation with
  64 surplus bits covered the first nine possible values
  of \(q\). Reproduce each case for every eligible odd
  \(a<2^{28}\), including multipliers beyond the actual
  sieve. Quantify the cost for a direct walk and the
  scope of a bound that counts steps.
* For \(5\le n\le13,\ 1\le k\le\min(64,2^n-2)\)
  check the orbit against independent lifting to the
  modulus \(2^m\). Verify the exact order by removing
  each prime factor of \(m\), enumerate all reduced form
  classes when \(N<2^{15}\) and check their parity and
  divisibility. Include pure powers of two, perfect
  powers other than squares and nonfundamental orders.
  Check \(P^e=\bar A\), the lower bound for \(a>1\),
  and extract a proper factor at each nontrivial
  ambiguous form. For \(g=\gcd(e,\{v_p(a)\})\) verify
  the order-\(g\) construction directly. Include the
  exploratory example \(9727=71\cdot137\) with order 19.
* For cost and yield use \(n=9,11,13,15,17,19\),
  \(1<k\le127,\ k=1\bmod3\), odd. Remove perfect powers
  of \(2^nk\) and apply trial division through 64.
  These are controls on an exact screen and overlap
  earlier small probes. No training, fitted cutoff or
  new holdouts. Compare the complete walk, the walk
  stopped after 64 steps per candidate, testing every
  survivor and trial division through 997. Send every
  unresolved case for a Lucas proof with U replay.
  Record how often the first genus obstruction, a factor
  three or five modulo eight, already accounts for a
  rejection. Compute this diagnostic from separate
  full trial factorizations and charge it to the audit.
  All methods must retain every prime. Report full tests,
  lift over uniform, recall, steps and times. Reject a
  search improvement if the walk cannot reject anything
  at the affordable target depth. No use of an odd
  order to certify primality.

Keep the multiplier 19-bit and cyclotomic holdouts
untouched. Use a low-priority local core only.

## What information the relation gives

All ideals here are proper invertible ideals in the
order of discriminant \(-N\), including when this
discriminant is nonfundamental. Primes dividing \(2a\)
are prime to the discriminant and split by
\(\alpha^2-\alpha+Q=0\). At a prime \(p\mid Q\)
only the ideal \(P_p=(p,\alpha)\) divides \((\alpha)\),
since \(\alpha+\bar\alpha=1\). Thus
\[
 (\alpha)=P^e A,\qquad
 A=\prod_{p^f\parallel a} P_p^f,\qquad P=P_2.
\]
For every \(d\mid Q\) the product of the corresponding
prime ideal powers is \((d,\alpha)\), by index or by
reduction of the defining polynomial.

Put \(g=\gcd(e,\{v_p(a):p\mid a\})\), taking \(g=e\)
when \(a=1\). The ideal \(J=(Q^{1/g},\alpha)\) gives
an element of **exact order \(g\)**. Its \(g\)-th power
is \((\alpha)\). A smaller positive power would have a
generator of norm less than \(Q\). But
\[
 \operatorname{Nm}(x+y\alpha)
 =(x+y/2)^2+Ny^2/4\ge Q\quad(y\ne0),
\]
and an integer generator cannot have unequal valuations
at the two primes over any \(p\mid Q\). When \(g\)
is even, \(4Q\) is square and the earlier algebraic
sieve has already removed the input. For \(a=1\)
the order of \(P\) itself is exactly \(e\). All pure
powers of two have been set aside at target.

For every remaining input, the known relation is
primitive at two. Its presentation on \(P\) and the
\(P_p\) gives \(\mathbb Z^{\omega(a)}\oplus\mathbb Z/g\),
by Smith normal form. In particular the relation allows
the trivial 2-primary image. It also allows a nontrivial
2-primary image of \(P\): in a cyclic group of order
\(2^{h+1}\), take \(P=2^h\), with \(h=\min_{p\mid a}v_2(f_p)\).
Use an index attaining the minimum to cancel \(eP\)
and send the other generators to zero. This statement
concerns the known presentation. The actual class group
has additional relations.

### Lifting at two

Replacing the order by \(\mathbb Z+2^j R\) does not
by itself repair this one equation. To use ideals prime
to two, replace \(P^{-1}\) by \(B=(\alpha+2)P^{-1}\)
of odd norm \(Q/2+3\) for \(e\ge2\). Then
\[
 A B^{-e}=(\delta),\qquad
 \delta=\alpha/(\alpha+2)^e.
\]
Here \(B\) is integral since \(\alpha+2\in P\).
At two the two local coordinates of \(\alpha\) are
\(z,1-z\), where \(z(1-z)=Q,\ v_2(z)=e\). The local
coordinates of \(\delta\) are units with ratio
\[
 \frac{a(3-z)^e}{(1-z)^2(1+z/2)^e}
 \equiv a3^e\bmod 2^{e-1}.
\]
The kernel of extension of proper ideal classes to \(R\)
consists of ratios of the two unit coordinates modulo
\(2^j\), since the suborder forces the coordinates to be
equal there and global units are diagonal. Equivalently
one can patch the two lattices just at two, as in the
[order calculation](quaternion_product.md). This kernel
is a finite 2-group. If the original class group is odd,
every class has a unique odd-order lift. The corrections
from the displayed principal relation to a relation on
odd-order lifts have coefficients \(-e,f_p\). At least
one is odd, so the corresponding power map in the kernel
is bijective. Every right hand side is possible in that
equation, compatibly at every depth. Further independent
relations could constrain the corrections.

## First possible return

Let \(m=\operatorname{ord}([P])=qe+r,\ 0\le r<e\).
We have \(m\ge e\) by the norm bound. The integral
ideal \(P^r\bar A^q\) is principal. Its generator is
\(-2^r u+y\alpha\), since \(P^r=(2^r,\alpha)\). Neither
\(u\) nor \(y\) can be zero. An integer cannot generate
the one-sided ideal, and a multiple of \(\alpha\) would
contain the wrong primes at \(a>1\). Taking norms gives
\[
 a^q=2^r u^2-uy+2^{e-r} a y^2
 \ \ge\ 2^r+2^{e-r}a-1,\qquad
 a^q\ge(2\sqrt Q-1)|uy|.
\]
The first inequality follows from
\(u^2+y^2-2\ge |uy|-1\) for nonzero integers.
In particular \(a^{2q-1}>2^{e+1}\) for \(Q\ge4\).
This already yields a quadratic lower bound in \(e\)
for fixed \(a\).

Take \(E=332192805,\ B_0=2^{28}\). Since \(e\ge E\)
and \(a<B_0\), the least possible quotient is
\(q_0=5932015\). For \(q_0\le q\le q_0+8\) write
\(a=B_0-d\). From \(1-d/B_0<2^{-d/B_0}\) obtain
\[
 0<d< B_0\frac{28(2q-1)-E-1}{2q-1}.
\]
The bound on \(|uy|\) and \(a^{2q-1}<B_0^{2q-1}\)
give \(|uy|<2^b\) for \(b=28q-(E+29)/2\).
Both \(r\) and \(e-r\) are at least \(E-28q\),
which exceeds \(b+64\). Hence \(a^q=-uy\bmod2^{b+64}\).
The [integer check](class_orbit.py) covers all 23,418
possible pairs of \(q\) and odd \(d\) with moduli of at
most 291 bits. The minimum floor log base two of the
distance to zero minus \(b\) in each group was
55, 54, 53, 49, 53, 51, 48, 50, 52. No pair is possible.

Therefore \(q\ge5932024\). Since \(r>e-28(q-1)\)
for these \(q\), uniformly on the entire ordinary block,
\[
 m\ge 1970575857983482.
\]
Every principal \(P^i A^j\) has \(m\mid i-ej\).
A second relation with smaller absolute determinant
is a multiple of the first. This argument only bounds
exponents and determinants, not addition-chain length.

## Detecting even order and measuring the cost

A prime \(N=7\bmod8\) gives odd class number, for
example by [the optimal count](quaternion_product.md)
and [its primitive parity](quaternion.md). An even
order suffices to reject. In reduced primitive form
coordinates \([a_0,b_0,c_0]\), a class equals its
inverse if \(b_0=0,\ a_0=b_0\) or \(a_0=c_0\), using
the usual nonnegative boundary. This follows by
reducing the form with negated middle coefficient.
The first is impossible for odd discriminant. The
principal class has \(a_0=1\). Every other such
class gives a proper factor:
\[
 N=a_0(4c_0-a_0)
 \quad\text{or}\quad
 N=(2a_0-b_0)(2a_0+b_0).
\]
Thus the direct walk stops with a factor after \(m/2\)
steps when \(m\) is even, and returns to the identity
after \(m\) steps otherwise. Odd order can occur on
composites. For the TF64 survivor \(9727=71\cdot137\),
\(1273^2+9727\cdot7^2=2^{21}\). The corresponding
primitive element has norm \(2^{19}\), so \(P\) has
order 19 by nonprincipality and primality of 19.

The first genus obstruction is also elementary. If
\(p\mid N\) is three or five modulo eight, reducing
the norm of a generator of \(P^m\) modulo \(p\) gives
\(2^m=(x+y/2)^2\bmod p\), forcing even \(m\).
The [Pell representation](pell.md) tests the all-factor
condition by primitive representability. The symbol of
two modulo the entire candidate is always positive and
the factorwise diagnostic below uses known factors.

### Reproduction

Run [python3 -B class_orbit.py](class_orbit.py).
The form \([a_0,b_0,c_0]\) represents the ideal with
basis \(a_0,(b_0-1)/2+\alpha\). Multiply that lattice
by \(P\). If \(a_0\) is even and \(b_0=3\bmod4\)
the product has content two, leaving
\([a_0/2,b_0,2c_0]\). Otherwise double the leading
coefficient, choosing the middle coefficient among
\(b_0,b_0+2a_0\) that is one modulo four and makes
the last coefficient integral. These conditions follow
by multiplying the two bases, or by lifting the root
of \(s^2+s+Q\) associated with \((a_0,s+\alpha)\).
Reduce after each step. The alternative calculation
lifts the even root directly to \(2^m\) by Newton
iteration and reduces the resulting lattice once.

All 540 cases passed the order, relation, genus and
torsion checks, including 110 nonfundamental orders and
60 pure multipliers. The 28,615 steps gave 377 proper
factors. The construction produced 54 even and 37
nontrivial odd torsion examples. All 344 reduced-class
counts agreed on parity and divisibility by the order.
These are deterministic checks, with overlapping
inputs across exponents.

The timed comparison had 48 survivors with 32 primes
among 126 odd multipliers. Uniform testing, TF997,
64 steps and the complete walk sent 48, 34, 45 and
40 inputs to full tests. All retained all 32 primes,
with lifts 1, 1.412, 1.067 and 1.200. Times including
generation, common sieve, proofs and independent replays
were 0.000276, 0.000490, 0.001004 and 0.010100 seconds
respectively. The capped and complete walks took 2,776
and 36,155 steps. Of the eight rejections, five had
an obstructing genus sign and three went beyond it.
Every small label was checked separately by trial
factorization. On Apple M4, Python 3.14.6, the final
run took 0.26 s wall, 0.25 CPU and 23,330,816 bytes
peak RSS. The exploratory run also used 0.25 CPU seconds.

At target, the first possible ambiguous step is
985,287,928,991,741. Even reaching that point for
the 7,766,338 TF28 inputs inside the existing
20,632,909-second selection budget would require over
\(3.70\cdot10^{14}\) form steps per second. The full
walk can be much longer. The 64-step version has
**exactly unit lift** there. Fast exponentiation or
a direct jump to a prescribed far position is a
different cost model. The [uniform projection](eta.md)
remains 325,150 T4-years through one replay, before
retries and overhead.
