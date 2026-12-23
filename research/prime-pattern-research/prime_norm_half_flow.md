# Two-coordinate parity differences with a common norm argument

## Protocol · 2026-12-19

The [rational kernels](prime_norm_half_quotient.md) are functions
of the single norm argument \(E(r,s)=2r^2+r+24s^2+9s\).
The [exact pole obstruction](prime_norm_half_poles.md) leaves
open a difference identity holding only after reduction modulo
two. Try two rational potentials, each also a function of
\(E\), with arbitrary coefficients chosen after seeing the
entire input. Require only integral values on the evaluated
points. Use the sum of degrees of all individual numerators
and denominators as the metric, with a representation cost
reported separately.

* Test spatial isolation of all representations under either
  three-row law using just the common dyadic congruence and
  the independent row anchor interval. Count all nonzero
  displacements through sup distance below \(2^{34000002}\).
  Include two points of one label, any different slots and
  coincident labels. Target probability below \(2^{-900000}\)
  for failure. Verify the displacement congruence and the
  loss of two bits on all miniature dyadic graphs through
  modulus 64, with unequal valuations and an omitted term
  as controls.
* Translate the identity horizontally by \(L=2^{34000000}\)
  and add it to the original modulo two. Use the [local
  degree count](prime_norm_half_quotient.md) to bound how
  many norm residues can carry a changed edge. Bound the
  number of pairs of adjacent edge origins at fixed norm
  residues in all six possible directions. Test whether a
  path can carry parity from a single isolated jump to
  another jump or to the boundary. Aim for total degree
  above \(2^{16999996}\) without requiring a rational identity
  away from the grid.
* Check all six direction counts at powers of two through
  64. At side lengths 4 and 8 try every exceptional norm
  set of size up to two, comparing the allowed path vertices
  to the exact residue counts. Test connected components,
  isolated pairs of outgoing edges from one origin, a
  degree-one translated edge rule, wraparound and jumps
  near a boundary. Use a fixed small signed box to check
  all vector masks on a short progression with collisions.
  No fitted data, production grid or accelerator.

### Refinement from independent review

Use a path prefix of \(L-1\) edges to avoid an endpoint
loss. Orient each pair of distinct origins canonically.
For the common long translation also average over the
whole block-and-residue choice, testing distance
\(2^{58310880}\) and the same risk target.

## Result

For either TF25 three-row law, except with probability
below \(2^{-947545}\), the two-coordinate representation
below requires **total degree above \(2^{16999997}\)**
for every nonzero component of the pointwise answer.
For the [long translation](prime_norm_half_bases.md),
the degree bound rises to **\(2^{29155436}\)** with
failure probability below \(2^{-900002}\). These results
do not use GRH, independence of primes or a rational
identity off the finite grid.

Take \(k=166096420\) and the full signed rectangle
of the [quotient read](prime_norm_half_quotient.md).
Let \(E(r,s)=G(r)+H(s)\), where \(G(r)=2r^2+r\)
and \(H(s)=24s^2+9s\). Take an arbitrary binary
combination \(f\) of the point indicators
\([E(r,s)=A_i]\) at the actual normalized labels
\(A_i=(N_i-31)/32\). Equal contributions may cancel.
Consider the identity at the grid points only
\[
 f(r,s)=P(E(r+1,s))-P(E(r,s))
             +Q(E(r,s+1))-Q(E(r,s))\pmod2 .               \tag{1}
\]
Allow \(P,Q\) each to be a sum of ordinary univariate
rational functions, individually defined and integral
over the 2-adics at all evaluated arguments. Let \(D\)
be the total of their numerator and denominator degrees.
The coefficients and weights may use the full input.
The restriction is that both potentials use a **single
common scalar argument**, the same quadratic norm at
their respective grid points.

## Spatial separation of the entire support

Write \(M=2^{d-4}\) with \(d\ge117521799\).
All labels have \(N_i+1\) equal to \(2^d\) times
an odd number. Hence the normalized \(A_i\)'s all
agree modulo \(M\). The signed first-coordinate
interval has length \(2^{k-2}\) and the second
length \(2^{k-3}\). Every true point is farther
than \(2^{k-14}\) from the edges because
\(N_i<511\cdot 2^{2k}/512\).

Suppose two distinct true points have displacement
\((u,v)\) with sup norm below \(2^a<M\). They
may belong to the same label. The odd difference
quotients of \(G,H\) force both coordinates nonzero
with the same valuation \(j<a\). Write \(u=2^j u_0\),
\(v=2^j v_0\). The first point satisfies
\[
 u_0(4r+1)+v_0(48s+9)+2^j(2u_0^2+24v_0^2)
                         =0\bmod M/2^j .                  \tag{2}
\]
For the common norm residue, \(s\) is uniquely
determined by \(r\bmod M\), and this map preserves
dyadic distance. Subtract (2) for two possible
starting points. The \(4u_0\) term has exactly two
fewer powers of two than the \(48v_0\) term when
the first-coordinate difference is nonzero modulo
\(M\). Thus \(r\) lies in at most one class modulo
\(M/2^{j+2}\) for the exponents here.

There are at most
\[
        2^{2k-5-2(d-4)+j+2}
\]
possible first points in the box per displacement.
There are \(2^{2a-2j}\) displacements at that
valuation. At fixed slope and optional translation
a specified first point determines at most one
anchor in its named slot. The second slot need
not be named at all because (2) used only the
common residue. Sum over \(j\), charge at most
\(2^{23}\) starting slots, and divide by \(2^{k+400}\).
This gives failure probability below
\[
              2^{k-2d+2a-371}\le 2^{-947545}
                       \qquad(a=34000002).                 \tag{3}
\]
Alternatively freeze the three anchors and slope
but allow all common translations. Each point
determines at most one translation in the slot.
Divide by the [translation count](prime_norm_half_occupied.md)
above \(2^{2k-d-8}\) instead. The bound becomes
\[
              2^{2a-d+37}\le2^{-900002}
                       \qquad(a=58310880).                 \tag{4}
\]
Repeated labels at one point cause no difficulty
since the support is a set after binary reduction.

## A path forced by one changed bit

Put \(L=2^{a-2}\), and take any point \(p\) at
which \(f=1\). Compare (1) with its translate by
\((L,0)\) on the intersection of the grids. The
new right side is the divergence of
\[
 \widetilde P(r,s)=P(E(r+L,s))-P(E(r,s))\pmod2
\]
and the analogous \(\widetilde Q\). Place an
undirected horizontal edge from \((r,s)\) to
\((r-1,s)\) when \(\widetilde P=1\), and a
vertical one from \((r,s)\) to \((r,s-1)\) when
\(\widetilde Q=1\). Call \((r,s)\) the origin
of either such edge. Include the boundary edges
required for (1).

The odd vertices in the interior are exactly the
support of \(f(r+L,s)+f(r,s)\). By (3) or (4),
\(p\) is odd and every other odd vertex is at
distance at least \(L\) from \(p\). In fact the
copy of \(p\) lies at distance \(L\) and the
other original points are at least \(4L\) away.
The external boundary is farther still. In a
finite graph the component of an odd vertex
has another odd vertex. Therefore there is a
simple path from \(p\) with at least \(L\)
edges before it can terminate at another odd
vertex. Keep the first \(L-1\) edges. All the
distinct vertices in this prefix are distinct
modulo \(L\) in the two coordinates together,
since every nonzero difference has sup norm
at most \(L-1\).

By the [local polynomial degree lemma](prime_norm_half_quotient.md)
there are at most \(D\) residue classes of the
scalar argument modulo \(L\) on which the parity
of either potential can change. For a nonzero
quotient, both local degrees zero force constant
numerator and denominator valuations, hence
constant parity on its integral evaluations.
Zero summands are immaterial. Both translated
evaluations have the same norm modulo \(L\).
So **every edge origin on the path has norm
in a set of at most \(D\) residues**.

### Adjacent origins

Two consecutive edges with different origins
have those origins separated, up to sign, by
\((1,0),(0,1)\) or \((1,-1)\). The following
bounds count possible starting residues
\((r,s)\bmod L\) at a fixed ordered pair of
norm residues.

| Offset | Norm difference | Maximum count |
|---|---|---:|
| \((1,0)\) | \(4r+3\) | 4 |
| \((0,1)\) | \(48s+33\) | 16 |
| \((1,-1)\) | \(4r-48s+18\) | 4 |

In the first two cases the difference fixes the
specified coordinate up to the given multiplicity,
and the other is unique by the odd difference
quotient. In the third, \(r=12s+c\bmod L/4\).
For each of the four lifts to modulus \(L\),
\(G(12s+c')+H(s)\) has odd difference quotient,
so at most one \(s\) works.

Orient each distinct-origin transition by the
table. No unordered origin pair repeats on the
simple path, since each origin can serve only its
two outgoing edges and those must be consecutive
if both occur. Thus there are at most \(24D^2\)
transitions. At least \(L/2\) origins are needed
for \(L-1\) edges, giving
\[
               L/2-1\le24D^2,\qquad
                       D>2^{(a-2)/2-3}.
\]
The independent prime-researcher audit supplied
the longer path prefix, canonical orientation
and enlarged translation count. At one bit per
degree, even the smaller dense representation
would exceed \(2^{16999930}\) years at 320 GB/s.
The proof does not price a sparse high-degree
description. It also leaves open potentials
depending separately on both coordinates, where
the exceptional residue set need not be a small
list of norm levels. The [conditional schedule](prime_norm_half_quotient.md)
still lacks a priced full-size rectangle sum.

## Replay and controls

Run [prime_norm_half_flow.py](prime_norm_half_flow.py)
with the [low-priority runner](prime_norm_half_jump.md).
All 435,200 displacement comparisons passed. The
1,456 occupied displacement classes all failed
the one-bit stronger uniqueness test, and dropping
the first quadratic term gave 7,680 errors. The
six signed directions covered 32,736 comparisons.
All 48 small exceptional sets passed the adjacent
origin checks over 382 components, including 288
isolated origins carrying two edges. The rational
edge control gave 19 changed origins and 16,800
correct divergences, with five boundary cases.
The 128 mask panels had eight cancellation cases,
94 isolated sources and 290 nearby controls.
The run used .37 M4 CPU seconds, .44 wall seconds
and 33,947,648 bytes peak RSS. These are finite
identity checks with no fitted prime rates.
