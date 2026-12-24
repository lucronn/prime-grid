# Cubic orientations and input powers in the forward tree

## Protocol · December 23, 2026

The binary [opposite orientation rule](gfn_skip_wings_range.md)
uses a reciprocal that is squared. For a cube, test choosing
the reciprocal by long division of inverse orientation bits by
three. Separately test introducing the seven degrees of the
octet input scale through a subset of forward-tree inputs.
The following checks precede the new source replay.

* Enumerate all input vectors on a short finite ring with a
  primitive terminal root. Compare all three incoming remainders,
  both inverse orientations when feasible and every admissible
  natural-prefix length in the test with literal ordered cubes
  and division checked by multiplying back.
* On the seven physical prefix fields use the two public
  radices and roots of the required physical order. Try both
  natural and opposite high levels. Record seed and changed
  root counts, and check the carry-weight alternative as a
  separate algebraic control.
* Require zero discrepancies for admissible choices. Require
  failures from the old square orientation or a damaged
  remainder, and from omitting a necessary seed or root change.
  Track the same-type joins near the terminal and the price
  of any forced same-type top levels. Distinguish the logical
  counts from physical root traffic, exchanges and signed
  scheduling. Use one low-priority host thread, public
  arithmetic fixtures and no device compilation or paid compute.

## Result

[Replay](gfn_discovery_trit_orientation.py) passed all 8,072
short transforms and 176 subtrees at physical root orders.
The square orientation control failed on 22 of 22 designated
subtrees. The cubic rule below permits opposite orientations
through most of the tree. It also gives a way to propagate
the input powers from a subset of the input words when the
carry emits unweighted values.

## Cubes require a different orientation

At \(X^m=\beta=w^2\) take the two ordinary child inputs
\(A\pm wB'\) from \(A+X^{m/2}B'\). Write S for the inverse
orientation, P for the forward orientation, each zero or one.
For \(P=1\) evaluate \(B'\pm w^{-1}A\). These inputs are the
ordinary ones multiplied by \((\pm w)^{-1}\).

The invariant for an incoming remainder \(r\in\{0,1,2\}\)
is that the entire subtree returns the desired answer times
\(\beta^{-r}\). For a selected S compute

\[
  2r+S=3P+r',\qquad 0\le r'<3.
\]

Give both children remainder \(r'\). Cubing multiplies their
forward scales to the third power. The subsequent division by
the linear polynomial \(B-X\) is linear, so after the recursive
returns the two scale factors are
\((\pm w)^{-3P-r'}=(\pm w)^{-2r-S}\).
For the two child answers u and v use

\[
 \begin{array}{c|cc}
  S&\text{low half}&\text{high half}\\ \hline
 0&(u+v)/2&(u-v)/(2w)\\
 1&w(u-v)/2&(u+v)/2 .
 \end{array}
\]

Both rows give the ordinary return times \(\beta^{-r}\).
An unnormalized inverse can defer the factors of two.
Start at \(r=0\). For the last two levels the bit strings
00, 10 and 01 for \(r=0,1,2\) respectively ensure
\(4r+2S_1+S_2\equiv0\bmod3\). The alternative 11 works at
zero. The leaves can now use the [signed cubic terminal](gfn_discovery_trit_reverse.md)
without an extra scale. The square shortcut takes P equal
to the parent's S. This leaves the wrong power of a child
root in the cube, as the damaged replay confirms.

## Propagating input powers from unweighted words

Let \(c_i=B^{i\bmod D}\). All split strides are multiples
of D. At any butterfly let the plain and weighted inputs carry
scales \(c_i^a,c_i^b\) with \(a,b\in\{0,1\}\). Replace the
weighted root f by \(f c_i^{a-b}\). Both outputs now inherit
the plain input's scale. This holds with either orientation,
including the reciprocal root when \(P=1\).

Choose a depth h. Split the input indices into \(2^h\) contiguous
intervals of length \(n/2^h\). Along each path through the first
h levels, read the h values of P as a binary interval index,
most significant bit first. Preweight the union of these intervals.
Every position at depth h then inherits its degree scale.
Subsequent roots can use their ordinary values. For fixed P this
union is necessary for this particular propagation rule because
a changed weighted root cannot change the coefficient on the
plain input.

Choose S zero at the root, then choose S as the low bit of the
group index until the final two levels. For every h ending before
those levels the S strings represent the integers from zero
through \(2^{h-1}-1\). Long division shows that the P strings
are their integer quotients by three. The first
\(\lceil 2^{h-1}/3\rceil\) intervals suffice. Alternatively,
forcing all first h inverse flags to zero leaves only the first
interval. This second choice increases the number of like-arm
joins.

| h | Alternating seed intervals | Changed root groups | All-natural seed intervals | Changed root groups |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 1 | 3 | 1 | 3 |
| 3 | 2 | 3 | 1 | 7 |
| 4 | 3 | 9 | 1 | 15 |
| 5 | 6 | 9 | 1 | 31 |
| 6 | 11 | 15 | 1 | 63 |
| 9 | 86 | 21 | 1 | 511 |

Each root group counts a node and one nonzero change of exponent
\(a-b\). For the alternating octet with \(h=4\) the seed needs
\(3/16\) of the input words or \(21/128\) if the unit degree
can be skipped. At most 63 additional logical roots per field
are needed across those four levels. At eight bytes per encoded
root, seven such tables take 3,528 bytes before physical
duplication, signs and padding. The corresponding scalar charge
at three units per product is 3.4453125 units per trit across
seven fields. This compares to 21 for one extra product on
every word. Broadcast, branch and issued-lane counts depend on
the actual column permutation.

The [coset carry](gfn_discovery_trit_coset.md) offers another
choice when changing the output layout is possible. In each
nonrotation S row center all six constants after multiplying by
\(c_i\), including the level coefficient. Recompute the paired
constant for every row. The dot product is then congruent to
\(R c_i(a\sum_j w_jT_j+\ell T)\) modulo q, with the same
centered weight bounds and product count. For octets, seven
fields, three trit multipliers and seven additional degree
variants, six 32-bit weights and one 64-bit paired constant
per row add 4,704 bytes before padding. Selecting the rows by
degree may cost additional loads. Once the carry is fixed to
ordinary unweighted output, the partial scaling rule instead
uses only the forward tree. Changing the final inverse constants
alone cannot restore weights lost inside the sums used for
division. For instance, a raw sum of degrees zero and one
requires relative weights 1 and B before the correction.

## Limits of the signed schedule

The choice of two fixed closing bits can give identical S flags
to siblings at both final levels. The first like-arm join is
already included in the [terminal bounds](gfn_discovery_trit_reverse.md).
For the next like-arm join the [scalar recurrence](gfn_discovery_trit_narrow_price.py)
uses \(2\max(p,w)\) in place of \(p+w\) for the plain and
weighted radii. Apply the same change where the upper levels
force matching orientations. Discard every radius at least
\(2^{31}\). The script recomputes the minimum remaining plain
fold count, including the first and last corrections, under
these scalar assumptions.

| q | D | Original recurrence | Alternating cube | First five S zero |
| ---: | ---: | ---: | ---: | ---: |
| 1,103,626,241 | 8 | 12 | 12 | 14 |
| 1,102,053,377 | 4 | 12 | 13 | 14 |
| 1,102,053,377 | 8 | 12 | 12 | 14 |
| 1,099,431,937 | 8 | 10 | 11 | 13 |
| 1,095,761,921 | 4 | 11 | 11 | 13 |
| 1,095,761,921 | 8 | 10 | 11 | 13 |
| 1,092,616,193 | 4 | 11 | 11 | 13 |
| 1,092,616,193 | 8 | 10 | 11 | 13 |
| 1,091,043,329 | 8 | 10 | 11 | 13 |
| 576,716,801 | 4 | 6 | 6 | 7 |
| 576,716,801 | 8 | 6 | 6 | 7 |

These are inverse-only counts under the scalar envelope.
The fixed fields in the [existing price model](gfn_discovery_trit_coset_price.py)
use a separate whole-transform allowance. Integration still
requires the actual forward and inverse fold schedule, root
delivery and the register exchanges that route each logical
pair. The [binary wing layout](gfn_skip_wings_address.md)
hardcodes a different relationship between the two flags.
The arithmetic counts give no device timing credit.

## Controls and reproduction

The replay used all 625 vectors over the field of order five
in each of \(X^4=1\) with scalar terminals and \(X^4=-1\)
with two-word terminals. The first checks pure cubing because
\(B^4=1\) for every nonzero B there. The second checks division
by \(2-X\). The field of order 17 contributes all 256 sign
corners at \(X^8=-1\) with two-word terminals. The oracle
enumerates ordered triples in the original variable and
multiplies the decoded quotient back by \(B-X\).
The 44,576 checked short coefficients included 1,240
rejections of a flipped first orientation, 1,000 rejected
missing seeds and 1,000 rejected missing root changes.

At the physical terminal root orders the replay checked
four split levels on sparse vectors with twelve nonzero entries
at both public radices. All 18,432 original-variable comparisons
passed, with 44 of 44 failures detected for each of the three
faults. The square control used fully preweighted inputs to
isolate the orientation. All 336 independent scaled carry rows
also agreed. An initial replay caught a sign error in the
last-bit lookup. The closing bit now uses \(-2r\bmod3\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_trit_orientation.py
~~~

The final replay used 1.13 CPU / 1.15 wall seconds and
77,840,384 bytes peak RSS on one low-priority host thread.
Earlier pilot and source checks were additional.
