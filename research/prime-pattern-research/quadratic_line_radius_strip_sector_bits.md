# Choosing angular cells with some digits of the start hidden

## Protocol · 2026-12-18

On a [fixed square-step window](quadratic_line_radius_strip_square_budget.md)
call one low residue pair and one sector of the
[octant computation](quadratic_line_radius_strip_octant.md)
a cell. Test whether an algorithm can find even
one contributing point if it selects cells with
all but 256 consecutive bits of the start known.
Allow any choice of the hidden block within the
low 110,730,928 bits, arbitrary side information
of 32 further bits per start, and adaptive
point-count replies. Charge partial classes
at the population edge. Target an upper bound
below .01 for \(2^{67}\) cell visits, including
127 windows. State the observation model precisely.
No restriction is placed on which primes occur.

* Prove a single-line bound across every completion
  of the hidden block. At each slot intersect
  that line with a radial interval and a dyadic
  square congruence. Prove the root-class bound
  including even squared direction length and
  singular roots. Test the general square-root
  projection on all targets modulo powers through
  \(2^{12}\). Check the dependence on span and
  hidden-bit position by finite integer counts.
* At \(a=7,\ P=1,7,35\) build the actual
  populations by independent square residues.
  For lengths 1, 2 and 4 and all dyadic blocks
  of at least two completions within \(D/192\),
  check every occupied cell against the enlarged
  annulus. Include full and partial classes,
  noncontiguous starts, repeated hits, signs,
  and verify that a single square-root class
  or a uniform root-count assumption can fail.
  One low-priority thread, small integers only.

Before running, distinguish three models of
advice. Arbitrary 32 bits for each start with
predetermined per-window visit budgets, 32 bits
overall with fully adaptive allocation, and
32 private bits per start with joint adaptive
allocation. For the third, charge a union over
127 possible selected windows even if the
result misses .01. Also test hiding 264 bits or
retaining only 29 advice bits in that model.
For the toy geometry check the box inequality
for every enclosing span, then collinearity of
the actual points within each occupied cell.
Plant a repeated line if the small populations
do not exhibit one naturally.

## One line for every completion

Let \(k\le2^{16}\) and fix the cell in the
[octant construction](quadratic_line_radius_strip_octant.md)
using \(n=\lceil(D+24(k-1))/W\rceil\).
A legal start \(t\) ranges over \(J=H-k+1\)
consecutive integers from zero. Reveal its bits
outside a fixed block of \(h\) positions starting
at bit \(j\) counted from zero, where
\(j+h\le110730928\). There are at most \(T=2^h\)
completions in arithmetic progression of step
\(2^j\). Denote their span by \(s\). We have
\(s<2^{110730928}<D/192\) by the [size bounds](quadratic_line_radius_strip_square_budget.md).

Enlarge the annulus to contain the full range of
every one of these windows. This increases the
bound on the scaled sector box ratio by at most
\(8s/(nW)<1/24\). Its previous upper bound was
\(1/3\), so the box still meets at most one
lattice line. The **same** line works whatever
the hidden block, even if the smaller individual
annuli use different reduced bases. The physical
direction \(e\) is an integer multiple of \(W\)
in both components. Put \(A=\|e\|^2,\ v=v_2(A)\)
and \(A_o=A/2^v\). As \(W\) is odd, \(W^2\mid A_o\).

## Projected square classes

Fix a single slot offset. With origin \(o\)
on the line and \(P=e\cdot o+A r,\ r\in\mathbb Z\),
\[
 P^2=A\|o+re\|^2-\det(e,o)^2 .
\]
For admissible points at that offset the squared
norms differ by multiples of \(8W^2 2^j\). Thus
\(P^2\) is fixed modulo \(2^{j+3+v}\). Relative
to any one solution \(P_*\), at least one of
\(P-P_*,P+P_*\) is divisible by
\(2^b,\ b=\lceil(j+3+v)/2\rceil\), by the
valuation of their product. This works for
zero and highly divisible targets. Each of the
two possible classes is also fixed modulo \(A\).
Its spacing is therefore at least
\[
 \operatorname{lcm}(A,2^b)
  =A_o2^{\max(v,b)}
  \ge\sqrt{A\,A_o\,2^{j+3}} .
\]
The squared projections range over an interval
of length at most \(A\,8W^2 2^j(T-1)\).
The projections themselves lie in two intervals,
each of length at most the square root of that
quantity, even when the lower end is negative.
Dividing by the spacing gives at most \(\sqrt T\)
gaps per interval per class. Thus **a cell has
at most \(4+4\sqrt T\) points per offset** across
all completions. The same argument with the
actual number of completions also works. An
independent prime-researcher checked the spacing
including the possibility of an even squared
length. No shortest-vector primitivity modulo
two is needed.

## What the selection bound permits

The following model allows arbitrary mathematical
preprocessing of the visible bits, the progression,
other fixed data and independent coins. Each
probe selects a cell and returns its count or
parity in the window, or any subset of that
window. A zero-point probe supplies the same
empty reply for all compatible hidden bits.
Additional data from computing a line or its
endpoints that depend on the hidden bits must
be included in the stated advice. Charge a final
untested cell guess as a probe. The claim concerns
obtaining a point by this selection method.
Direct use of the full start in a new arithmetic
identity is outside the model.

Discard the last possibly incomplete block of
\(2^{j+h}\) starts. Across 127 starts its total
probability is at most \(127\cdot2^{-150}\),
since \(J>2^{172105339-1}\). Otherwise each
completion is conditionally uniform given the
revealed bits. The chance of hitting any point
by a preselected cell is bounded by
\[
      p_h=\frac{2^{16}(4+4\sqrt T)}T .
\]
No distribution of actual primes enters. Until
a first hit, all replies are empty. Fix the
coins and follow this empty path for each
possible advice string. A union over its probes
and all strings bounds any adaptive first hit.

With \(Q=2^{67}\) probes and \(r\) advice bits
overall, this costs \(Q2^rp_h\) plus the edge
term, even with adaptive division of the work
among all 127 windows. The same bound holds
with \(r\) bits per window and prescribed
per-window budgets summing to \(Q\), when the
advice for each window depends only on its own
hidden bits and the public data. Fix the other
windows before summing each individual budget.
If allocation can use all 127 private messages,
grant the entire budget to each possible window
in that argument and sum. This costs a factor
of 127. With \(r\) directly revealed additional
digit positions per window chosen in advance,
each conditional class instead has size \(T/2^r\).
Then the first bound applies even under adaptive
allocation.

| Hidden bits | Advice bits | Shared advice or fixed budgets | Private advice, adaptive budgets |
| ---: | ---: | ---: | ---: |
| 256 | 32 | <.000489 | <.062012 |
| 256 | 29 | <.000062 | <.007752 |
| 264 | 32 | <.000031 | <.003876 |

The first two columns describe each hidden
block. The .01 target is missed by the upper
bound for 256 hidden bits with 32 private bits
and adaptive allocation. The charge of \(2^{67}\)
probes exceeds an entire 365 days of one-bit
visits at 320 decimal GB/s. This rules out
the specified partial-digit selection routes
as a source of frequent hits.

## Replay

The [finite check](quadratic_line_radius_strip_sector_bits.py)
covered 8,190 dyadic targets through twelve
bits. Of these 1,359 needed both signs, and
350 had more than four individual roots.
A positive-square census of 33,919 labels
found 35,587 points. Across the tested window
widths and hidden blocks it checked 267,130
classes, 99 partial, and 1,351,077 occupied
cell and class combinations. Of these 303,036
had repeated occurrences. There were 936
returns at a different physical point.
All enlarged box inequalities, collinearity
and per-cell bounds held. The M4 run used
1.26 CPU seconds, 1.35 wall seconds and
79,839,232 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_sector_bits.py
~~~
