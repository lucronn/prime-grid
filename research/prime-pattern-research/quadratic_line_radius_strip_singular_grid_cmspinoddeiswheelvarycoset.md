# Signed theta, pure dilation and group-price controls

## Protocol · 2026-12-19

Use the [complete signed masks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycomplete.md) and
[pure dilation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarypure.md) in a miniature at
\(D=16,\ H=512,\ n=2,4,8\). Take a center in the
first short interval obeying the class modulo \(6D\)
and the quadratic-character wheel at 5, 7 and 11.
For the affine layout take both offsets zero or one.
For the pure dilation take the odd integer
\(H/(2n)+1\). Enumerate every node of every tree, not
just visited ones. Derive the actual indices independently
of the clip by summing a complete quadratic coset of
integer shifts. Compare ordinary divisor parity with the
integral eta coefficient via signed pentagonal and odd
triangle series. On pure root queries compare the
positive odd squares. Omit the negative half as a
control. Include symmetric duplicate rows.

Check the CRT cardinality, exact complete-bin products
in an affine integer lattice with nonunit gap, repeated
outputs, the polynomial-box determinant argument up
to degree three, and the straight geometric mask at
zero and positive slope. Verify the subset identity
and actual decoding on every miniature binary word.
Check the sixth and eighth order polynomial inequalities
and the directed Euler-factor price in the companion
[price routine](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryanchor.py). Price a new pure
dilation with independent groups at 1.23026 to 1.23027
times \(10^{-7}\) and no center debit, assuming its
pair argument and the stated budgets. Compare a direct
single-input trace-four search at that rate under the
fixed straight progression's uniform draws. No expensive
powers or production-size test.

## Result

The [miniature replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycoset.py) used 30
admissible residues modulo 385 and center 25,168,207.
The 15 signed rows included three with repeated values.
All 125 nodes agreed with the complete cosets both as
integer root sets and by parity at 43 different eta
inputs. All three pure roots gave precisely the required
positive odd square set. Dropping the negative half
changed 35 parities. The toy pure scale is odd. The
actual power of two can be absorbed by multiplying
the coefficient of the square by its square, so no
oddness hypothesis on the original root is used.

The interpolation check enumerated the full residue
boxes at index sets \((1,4),(0,1,3),(0,1,2,3)\).
Every modular image had the predicted multiplicity.
Integral divided differences accepted exactly the
1,767 image points and rejected the other 19,194.
The gap-three product count matched all 144 prime
tuples across three translations. All 160 geometric
masks agreed, including zero slope. On all 128 binary
words the odd-subset identity held, and all 112 words
containing an odd group decoded to a mark in three
replies.

The conservative pure-dilation calculation gives
.49201824444024905 for four groups and **.5078100842440403**
for five. The [directed wheel calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest.md)
tightens the latter. At most 23 replies suffice including
bisection, and 8,126,464 root positions are planned.
If an acquisition explicitly visits only the root
positions once, the entire allowance comes to 1.9212
to 2.1673 T4 seconds per position, including every
later query and validation. Explicitly repeating visits
on the longest path raises the total to
\(2^{23}-1=8,388,607\). The average allowance for a
full 23-answer path is 678,817–765,758 seconds per
answer. No bound on time per *individual* answer is
needed if the sum and reliability budgets hold.

For comparison, for the [straight progression](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarystraight.md)
use fresh independent intercepts and a single slot
per attempt. There is ample distinct supply. The
explicit GRH error and distance losses fit the rate
interval \([1.23026,1.23027]\cdot10^{-7}\) using
the tighter wheel enclosure. Taking the ceiling of
\(\log(.5)/\log(1-p)\) gives 5,634,106 to 5,634,152
attempts. At **half** of the [paired proof price](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
per attempt plus one successful replay, 75 days and
two hours, this projects to **663,822–842,331 T4-years**.
This is a work comparison for the trace-four test
applied directly. It assumes the projected operation
rates at every test and omits any generation or retry
overrun. The [earlier deeper screen](quadratic_line_radius_strip_singular_grid_shortscan.md)
has the better direct projection of 202,324–232,570
T4-years. The pooled probability accounting assumes
that a reader replaces nearly all these individual
tests. Its timing is unknown.

Run the linked script with \(\texttt{python3 -B}\)
on one low-priority thread. Apple M4, Python 3.14.6,
.21 CPU and .26 wall seconds, peak 37,273,600 bytes.
