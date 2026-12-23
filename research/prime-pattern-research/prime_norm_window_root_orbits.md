# Cubic orbits for the ninth root

## Protocol · 2026-12-20

Start from the [paired boundary](prime_norm_window_boundary_pairs.md).
Work in characteristic two with constant-one odd roots.
Try to construct \(Z=A(q(R))^{1/9}\) without reverting a
theta series. Put \(R_0=R\) and
\(R_{j+1}=(1+(1+R_j)^{1/3})^3\). Predict that
\[
 Z_J=\prod_{0\le j<J}(1+R_j)^{1/3^{j+3}}
 \quad\text{has}\quad
 \operatorname{ord}_0(Z+Z_J)=3^J.
\]
Test whether the orbit can be collapsed into a small
algebraic field. Predict exact degree \(3^{2J+1}\) for
\(Z_J\) at every \(J\ge1\), and test whether the infinite
series is algebraic by a binary-kernel argument.

* Use 1,024 coefficients at the origin. Independently
  transport the triangular and square series by triangular
  elimination. Compare every orbit, the product and the
  backward cube-root recurrence. Check all visible first
  errors, including the empty product. Substitute ordinary
  cubing for the orbit or remove the last factor as controls.
* Form \(P=Z^{72}/(1+R)^3\) from the new product. Check the
  contracted answer against direct signed enumeration at
  all 1,024 indices and 36 masks with translates, tags
  and repetitions. Drop the fractional shift as a control.
* At \(R=1\), explicitly expand at depths one through three
  using a local parameter with \(1+R=t^{3^{2J+1}}\).
  Check the initial terms of all radicals and the product,
  and check the predicted reduced denominators by exact
  rational arithmetic through depth 64. For the binary
  kernel, check the first nonconstant position of the
  residue-one square subsequences through depth 12.

Reject any failed identity or insensitive control. Price a
dense coefficient prefix and a dense field basis against
the existing annual transfer allowance. These tests use
fixed formal series, zero training or holdout labels and
one low-priority offline M4 thread, at most two CPU seconds.
No production tests, GPU or cloud.

### Joint-mask refinement after the first replay

Before a second replay, strengthen the field test to the
actual finite XOR. At \(R=1\), predict that the largest
surviving target alone controls the leading term and the
full \(3^{2J+1}\) denominator survives every nonempty tag
bit. At the origin, predict first error \(3^J\) on each
such bit. Use the same 36 tagged masks, including repeats,
and every visible depth. Build the entire shifted series
independently for the exact prefix and each truncation.
Verify the local valuation formula by rational arithmetic
for every contributing target. Reject on a mismatch.

## Result

A forward cubic orbit constructs the common ninth root
without power-series reversion. The smallest exact
algebraic field containing this particular truncation
has degree quadratic in its precision. The same lower
bound survives the full high multiplier and every
nonempty shifted XOR. Even an exact binary linear
representation of one such algebraic series needs at
least \(2\cdot9^J\) dimensions. These are full-series
bounds. A selected coefficient at finite precision
could still be cheaper.

## Constructing the orbit

Use \(A(q)=\sum_{n\ge0}q^{n(n+1)/2}\) and the
[boundary identities](prime_norm_window_boundary_pairs.md)
\[
 K(q)=\sum_{n>0,\ 3\nmid n}q^{n^2},\qquad
 1+R(q)=(1+K(q))^3,\quad R(q^3)=K(q)^3,\quad
 A(q)^3=(1+R(q))A(q^3).
\]
The substitution \(q\mapsto R(q)\) has linear term \(q\).
Use \(R\) as the free variable and denote the inverse by
\(q(R)\). The protocol's orbit satisfies
\(R_j=R(q(R)^{3^j})\), with initial term \(R^{3^j}\).
For \(V(R)=A(q(R))\) this gives
\[
 V(R_j)^3=(1+R_j)V(R_{j+1}),\qquad
 Z(R)=V(R)^{1/9}=Z_J\,V(R_J)^{1/3^{J+2}} .
\]
Since \(V(R)=1+R+\cdots\), the omitted unit has first
nonconstant coefficient one at \(3^J\). This proves the
first-error claim, including \(J=0\).

For a dense prefix of length \(N\), use the least \(J\)
with \(3^J\ge N\). The forward product uses \(O(N)\)
working bits for coefficient arrays. Each rational power
reduces to a binary exponent modulo the least power of
two above or equal to \(N\), by Frobenius. With binary
polynomial multiplication cost \(\mathcal M(N)\), this
takes \(O(\mathcal M(N)\log^2 N)\) work for all stages.
Alternatively, store the orbit and evaluate backward from
the final unit one via the recurrence for \(V\), taking
two more cube roots at the end. Newton doubling for a
unit cube root uses the invertible derivative \(X^2\).
With standard fast series arithmetic, this costs
\(O(\mathcal M(N)\log N)\) work and \(O(N\log N)\) bits
for the stored orbit. These costs construct only \(Z\).

## A local degree calculation

Work over algebraically closed constants and take any
extension of the valuation \(v(1+R)=1\) at \(R=1\).
Writing \(h_j=(1+R_j)^{1/3}\) gives
\(1+R_{j+1}=h_j+h_j^2+h_j^3\).
The first term has strictly smallest valuation, so
\[
 v(1+R_j)=3^{-j},\qquad
 v(Z_J)=\sum_{j=0}^{J-1}3^{-2j-3}
      =\frac{9^J-1}{24\cdot9^J}.
\]
For \(J\ge1\) the reduced denominator is \(D=3^{2J+1}\).
The numerator after extracting the factor eight is prime
to three. Any element with valuation of denominator \(D\)
has degree at least \(D\), since its first \(D\) powers
starting at one have distinct valuations modulo integers
and are linearly independent over the rational field.
Conversely \(R_1,\ldots,R_{J-1}\) cost at most \(J-1\)
cubic adjunctions, and
\[
 Z_J^{3^{J+2}}=\prod_{j=0}^{J-1}(1+R_j)^{3^{J-1-j}}
\]
lies in that field. Multiplying the upper bounds gives
\(3^{J-1}3^{J+2}=D\). This proves exact degree.

## The whole shifted query

Set \(P_J=Z_J^{72}/(1+R)^3\) and use
\(U=C(R)(1+R)^{-1/3}\) as in the boundary note. For
one tag bit let \(T\) contain the targets surviving
parity cancellation, \(t_*=\max T\), and define
\[
 B_J=\sum_{t\in T} R^{t_*-t} Z_J U P_J^{t+2/9}
    =U\sum_{t\in T}R^{t_*-t}
        (1+R)^{-3t-2/3} Z_J^{72t+17}.
\]
The exact version \(B\) uses \(Z\). Its coefficient at
\(t_*\) is the requested bit. At the origin the difference
in each odd power of \(Z\) starts at \(3^J\). The shift
leaves just the largest target contributing there. Hence
\(\operatorname{ord}_0(B+B_J)=3^J\).

The trace \(C(R)=\sum_{x^3=R}(1+x)^{-1/3}\) is algebraic.
At \(R=1\) the three roots of the cubic specialize to
distinct cube roots of unity. Only the one tending to one
has a pole in its summand. Its \(1+x\) has valuation one.
Thus \(v(C)=-1/3\), \(v(U)=-2/3\). Also
\(v(P_J)=72v(Z_J)-3=-3/9^J\). The shift in \(R\)
is a unit at this place, so the valuations of the summands
strictly decrease with \(t\). The leading term is unique,
and
\[
 v(B_J)=(72t_*+17)v(Z_J)-3t_*-4/3.
\]
Its denominator is still \(D\) for \(J\ge1\), because
\(3\nmid72t_*+17\). This argument covers arbitrary finite
nonempty parity supports. An empty support gives zero.

### Linear binary sections

The same valuation gives an exact-state lower bound.
For \(Y=B_J\) or \(Z_J\), the valuations of
\(Y^{2^e}\) are distinct modulo integers for
\(0\le e<2\cdot9^J\). Indeed the order of two modulo
\(3^{2J+1}\) is \(2\cdot3^{2J}\), since an exponent
giving one must be even and \(v_3(4^m-1)=1+v_3(m)\)
by lifting the exponent. These Frobenius powers are
linearly independent over \(\mathbb F_2(R)\).

Consider a finite binary-section representation of the
whole series, and take the rational span \(W\) of its
state series. Each state satisfies
\(f=(\Lambda_{2,0}f)^2+R(\Lambda_{2,1}f)^2\).
Consequently \(W\) is contained in the rational span of
the squares of its basis. That span has at most the same
dimension, forcing equality. Thus \(W\) contains all
successive squares of \(Y\). Already at \(J=21\) the
required \(2\cdot9^{21}\) dimensions exceed \(2^{67}\).
This concerns exact closure at arbitrary index. A bounded
path through a truncated representation need not instantiate
the full space.

### The limit

The exact \(Z\) is transcendental over \(\mathbb F_2(R)\).
Otherwise \(q(R)=R(1+R)^3/Z^{72}\) would be algebraic,
as would its compositional inverse \(R(q)\) by exchanging
the variables in a polynomial relation. The cubic equation
would then make \(K(q)\) algebraic. By Christol's theorem
its coefficient sequence would have finite binary kernel.
But the subsequences \([q^{2^j n+1}]K\) have unbounded
first positive nonzero index. For \(j\ge3\), odd solutions
of \(a^2\equiv1\bmod2^j\) are \(a\equiv\pm1\bmod2^{j-1}\)
by factoring \((a-1)(a+1)\). The smallest allowed
\(a>1\) is \(2^{j-1}-1\) or \(2^{j-1}+1\), as at least
one is coprime to three. Thus \((a^2-1)/2^j\) tends to
infinity. This contradicts finiteness. The exact \(B\)
is a nonconstant polynomial in \(Z\) with nonzero
algebraic coefficients and distinct powers, so it too
is transcendental for every nonempty support.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_root_orbits.py
~~~

The [replay](prime_norm_window_root_orbits.py) matched
7,168 orbit bits, all seven first errors through degree
729, 1,024 independently enumerated signed levels and 180
nonempty tag bits. Ordinary cubing, omitting the last
factor and dropping the fractional shift changed 542, 148
and 516 bits respectively. At \(R=1\) the first three
product orders in the scaled parameter were \(1,10,91\)
on scales \(27,243,2187\). All 64 rational denominator
checks and ten binary-kernel checks passed. After the
refinement, 1,260 joint first errors and 1,080 joint
valuation checks passed. The two offline M4 runs used
0.43 CPU seconds and 0.49 wall seconds in total, with
20,709,376 bytes peak RSS. Direct signed enumeration
provides a small independent output check. The local
degree claims use the proofs above, without a separate
physical implementation.

At \(t_*\ge3636\cdot2^{332192808-18}\) a correct dense
prefix requires \(J\ge209590323\). The logarithm base two
of the field degree lower bound there exceeds 664,385,606.
Even the dense prefix alone exceeds \(2^{332192801}\)
coefficient bits against the annual \(2^{67}\) allowance.
There was no model fitting, inference or candidate testing.
The [calendar](prime_norm_window_radix.md) still has
19,018,314.47 seconds for 23 exact answers or 5,766,536.54
for 75, including preparation and decoding after reserving
proof and independent replay. The respective conditional
discovery floors .50002740 and .50047482 require those
answers on time and Dirichlet GRH. The
[direct estimate](prime_norm_window_reciprocal.md) stays
about 138,222 years for half odds on one T4 with a concurrent
M4 thread. A next test would restrict the orbit to just
the prescribed finite binary paths and propagate a
transposed coefficient functional through the cubic
roots, counting the distinct intermediate functionals
before charging a speedup.
