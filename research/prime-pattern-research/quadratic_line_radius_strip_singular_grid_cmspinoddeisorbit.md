# How much can be inferred from the coarser grid counts?

## Protocol · 2026-12-19

On the exact [banded grids](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
parameterize the canonical low tuples by the
[two norm-one generators](quadratic_line_radius_strip_singular_grid_cmspinoddeistorus.md).
Test four levels of possible aggregation.

* Check the local representative, a two-bit parity
  weight on the full orbits, the generator orders,
  the four-term recurrence at each parent and the
  full translation rank on grids with odd total.
  Cross-check the exact inputs by the reflected
  norm product. Never replace a lift by a solution
  of only the modular equations.
* Within each fixed low target, compare all fine
  tables as binary vectors across the high inputs.
  A higher rank than on reduction rules out linear
  recovery from the coarser table alone. Look for
  unequal child tables with identical parent vector
  to test even arbitrary deterministic refinement.
* On the production draw derive a rank bound using a
  set of pivot columns, the probability of an odd
  grid, and a uniform hit bound on the chosen columns.
  Include a fixed block of consecutive levels. Require
  an explicit statement of which computations the
  rank estimate addresses.
* Use the exact integer outputs to count sparse
  intermediate states on the small grids. Price
  bottom-up traversal including the cost of locating
  the occupied leaves. Do not treat sparse input as
  available for free.

Use exhaustive \((K,d,s,b)=(7,4,3,1),(8,5,3,1),
(9,6,3,1)\) at all widths \(2\le l\le d\) and
a separate \((10,6,4,2)\) confirmation with more
address choices and bands. Also compare the complete
eight-bit family at \(d=4\) to expose high-word
variation within one low target. Reject any universal
identity on one counterexample. All are controls
of exact arithmetic. Use one low-priority local core
and make no production powers.

Include \(K=10,d=4,s=3,b=1\) as a denser transfer
control with 128 high inputs per low target and 32
canonical positions. Test the full translation
matrix on the first odd grid at each width per family.
Check each parent on every grid by generating its own
coordinate table at that precision. For a fixed low
target, give the coarser method the fine low target
as well. Compare linear ranks and count repeated
parent patterns with multiple distinct refinements.

## Exhaustive refinement checks

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisorbit.py) generates canonical
tuples in the physical annulus and reconstructs
each twelve-element orbit. It compares the complete
position multiplicities with the independently
generated [reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
All 31,899 integer contributions over 1,264 grids
agreed. The low representative appeared exactly once
per orbit, and the two-bit weight summed to one
modulo two. There were 641 odd grids. All children
reduced by the four-term sum to the table recomputed
at the parent precision. On each sampled odd grid the
translate rank was \(2^{2l-3}\) as predicted.

For the finite comparison the public low target
is \(y_0\bmod 2^l\), which also fixes the signed root
modulo \(2^l\). At each \(l=3,\ldots,d\) make a
matrix of the parent vectors and another of the fine
vectors for each such target. The ranks in the table
are sums over those target and width blocks. A conflict
is one parent pattern in a block with at least two
distinct fine vectors. Active counts the nonzero
coordinates of the fine vectors across these levels.

| \(K,d,s,b\) | Grids | Parent ranks | Fine ranks | Conflicts | Active |
|---|---:|---:|---:|---:|---:|
| 7,4,3,1 | 16 | 15 | 26 | 4 | 278 |
| 8,5,3,1 | 32 | 65 | 85 | 9 | 1,245 |
| 9,6,3,1 | 64 | 193 | 224 | 17 | 3,960 |
| 8,4,3,1 | 64 | 46 | 93 | 27 | 1,090 |
| 10,4,3,1 | 1,024 | 72 | 288 | 228 | 15,662 |
| 10,6,4,2 | 64 | 187 | 224 | 20 | 10,424 |

In the denser \(K=10,d=4\) family at \(l=4\), every
one of the eight targets reached rank 32 on its 128
high inputs. The parent ranks summed to 64, the fine
ranks to 256, and 212 parent patterns had ambiguous
refinements there alone. There were 305 conflicts
over all six families. This rejects any deterministic
refinement valid on the entire test domain given only
the parent parity vector and the fine low target.
The examples do not test an algorithm reading the
remaining high words.

## Rank with substantial high information exposed

Use \(l=49966882,\ m=2^l,\ s=14,\ b=3,\ qB=2^{17}\)
and the whole unstruck [banded population](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md).
Give the public input the low center modulo \(m^2\),
the extra 9,000,000 center and 300,000 norm bits,
the leading 80,000 bits in each start interval,
and both residues modulo three. For each public input
make a binary matrix with the remaining completions as
rows and the \(2^{2l-3}\) canonical prefixes as columns.
Each entry records the parity of actual hits there.
Let \(r\) be its rank. Average with the actual public
probabilities, allowing the basis to depend on the
entire public input.

Choose a column basis for each matrix. Each nonzero
row has a one in at least one chosen column. By the
[edge estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeishighwords.md) any good chosen
column has conditional hit probability below
\(12qB/m^2\). A hit in any excluded pair costs at
most \(2^{-339}\) in the original law, charged once
after averaging. Thus
\[
   \Pr(\text{nonzero row})\le 2^{-339}
                    +\frac{12qB}{m^2}\mathbb E r .            \tag{1}
\]
The [multiplicity estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeisgridmass.md)
gives a lower bound \(2^{-22.3}\) on the left
unconditionally. Under Dirichlet GRH the probability
of a unique credited prime and no false or exceptional
mark is at least
\[
 .00122867875-.00058841221-.00022264181-2^{-87}
       >.0004175
\]
by the grid first, ordered-pair, false and exceptional
bounds. On that event even the total parity is one.
The [exact rational calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.py)
gives .0004176247522 rounded down for this lower bound.
Consequently
\[
       \mathbb E r>2^{2l-43}\quad\text{unconditionally},
       \qquad \mathbb E r>2^{2l-32}\quad\text{under GRH}.
\]

For example, suppose the entire fine profile is
reconstructed by binary linear combinations of the
parent profile \(h\) levels earlier and some further
bits. Permit arbitrary functions of the high inputs
to supply those bits and count a constant if used.
The matrix of outputs has rank at most the number of
input columns. At \(h=21\) one therefore needs on average
more than \(2^{2l-43}-2^{2l-45}\) further bits. At
\(h=15\) the conditional bound is \(2^{2l-32}-2^{2l-33}\).
The argument concerns linear output reconstruction.
A sparse encoding with nonlinear access, and the
single scalar sum of the columns, are separate problems.

## Locating the sparse entries

If every contributing prefix were already supplied,
one could toggle its ancestors using the two cyclic
coordinates. Even a direct path per integer contribution
costs at most \(l-1\) coordinate updates from level
\(l\) through level two. The [shell mean](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
is about \(5\pi^2 qB/36\) contributions per grid,
so at the stated width this means about \(9.0\cdot10^{12}\)
updates per grid before any path sharing. Each coordinate
also has an address. For just the scalar, the parity of
the supplied contributions needs no ancestor updates.

Conversely suppose each trial chooses a prefix and
receives its actual hits or an empty reply. Give it
the public input above and \(a\) further bits of advice
per grid. Fix all other draws and random coins. For each
advice value any first hit must occur along the path
of empty replies. By union over the prefixes on these
paths and (1)'s same good-column bound, for \(J_0\)
attempts per grid on \(n\le4096\) independent draws,
\[
   \Pr(\text{any hit})\le
     n J_0 2^a\,\frac{12qB}{m^2}+2^{-339}.
\]
In particular a method needing a hit with probability
one half even at 4,096 grids requires
\(J_0 2^a>2^{2l-34}\). The same proof charges the
total number of individual prefixes covered by queries
on sets if every reply on a truly empty set is fixed.
An aggregate algorithm with a cheap way to inspect
a large set can have very different cost.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisorbit.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B - <<'PY'
from quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch import moments
from fractions import Fraction
a, b, c, _, e = moments(14, 3)
print([float(n) for n in (a,b,c,e,a-b-c-e)])
assert a-b-c-e > Fraction(4175, 10**7)
assert e == Fraction(1, 1<<87)
PY
~~~

The table replay used **.74 M4 CPU seconds**, .76 wall
and 27,344,896 bytes peak RSS. The exact rational
check used **.09 M4 CPU seconds**, .11 wall and
29,704,192 bytes peak RSS. These are arithmetic
controls with no trained predictor or production-sized
test. The high rank does not give a lower bound for
direct scalar extraction.
