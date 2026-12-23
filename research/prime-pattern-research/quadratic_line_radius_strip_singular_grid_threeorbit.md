# Odd residue orbits of the power-of-two tree

## Protocol · 2026-12-19

Normalize the [power-of-two tree](quadratic_line_radius_strip_singular_grid_tree.md)
by \(2^{1-k}\) at odd modulus \(q=3^m\) and
keep the ordinary coordinates at two. First
track the XORs for every square class modulo
9 and 27, then refine them by all square
classes modulo 16 and 32. Use the same
computation at 81 as a fresh check if the state
work fits the small local budget. Compare the
projected words with direct divisor counts at
\(k=1,\ldots,7\) and \(8,\ldots,11\).

Predict a nonzero normalized orbit at nine,
eventually of period dividing six, and at
27 one dividing eighteen. Test whether each
extra dyadic bit costs at most a doubling of
the projected period. Reject on one disagreement.
Derive the exact minimal binary recurrence
from a dependence of **complete** state vectors
followed by projection. Do not extrapolate an
early observed period. Limit the first run to
small state spaces, one low-priority thread,
no production powers and no cloud or GPU.

The first run rejected period eighteen at 27.
At nine, refine the projected period-two
prediction to preperiod \(2^{s-3}-1\) at fresh
depth six. Also track \(\chi_4(w)w\) instead
of its square for a sign refinement, where
the sign makes the result one modulo four.
Test the same period bound at nine. Determine
the exact long period at 81 by polynomial
arithmetic, and check its proper prime
divisors. Keep the previous direct controls.

Apply the certified recurrences to \(n=dq_0\),
\(d=59,61,\ q_0=11260861,11260877,11260889\).
Compute all four trace corrections to count only
the positions of exact order \(n\). Check this
calculation independently at \(n=15,33\) by
removing actual trace images from the direct marks.
Use the normalized square classes at 81, the
joint depth-five square classes at 27 and the
joint depth-six signed classes at nine, together
with every earlier lower-depth control. Ask whether
each target has at least two odd exact-order cells
at 81, and whether a particular dyadic class can
lose all its odd cells at 9 or 27. Require every
high-argument jump to use modular arithmetic only.

## Exact short recurrences

Write \(n=2k+1,\ A=2^{n+2},\ k\ge1\). For
positive \(w<\sqrt A,\ (w,6)=1\), retain the mark
\(f(A-w^2)=\tau(A-w^2)/2\bmod2\). Normalize at
the odd prime only. The two outputs in this note
record the XORs of these marks in the following
cells:
\[
 \begin{aligned}
   U&=2^{1-k}w\bmod q,\qquad q=3^m,\\
   i&=(w^2-1)/8\bmod R,\qquad R=2^{s-3},\\
   \text{square}&:\ (U^2,i),\\
   \text{signed}&:\ (\chi_4(w)U,i).
 \end{aligned}
\]
Here \(\chi_4(w)\) makes \(\chi_4(w)w=1\bmod4\).
Both are invariant under negating \(w\). At \(s=3\)
there is no dyadic restriction on the square.
The binary forward shift is denoted by \(Z\).

At nine and \(s=3\), the nonzero **normalized
square classes alternate**:
\[
              \{1,7\}\quad(k\text{ odd}),\qquad
              \{4,7\}\quad(k\text{ even}).
\]
Multiply by \(4^{k-1}\) to obtain the actual
classes. For \(s=3,4,5,6\) the exact minimal
polynomials at nine are
\[
        Z^{R-1}(Z^2+1)\quad\text{and}\quad
        Z^R(Z^4+1)
\]
respectively. Thus the square outputs are
period-two from \(k=R\) and the signed outputs
period-four from \(k=R+1\). The signed prediction
of period two failed. The calculation proves
these specific depths and leaves the general
dependence on \(R\) open.

At 27, even without a dyadic restriction the
period is **14**, rejecting the proposed period
dividing eighteen. For the following recurrences
hexadecimal bit \(j\) denotes the coefficient of
\(Z^j\), including the top bit. The preperiod
counts initial outputs to discard starting with
\(k=1\). The full rank counts independent vectors
before terminal projection.

| Odd modulus | \(s\) | Output | Full rank | Minimal polynomial | Preperiod | Period |
| ---: | ---: | --- | ---: | --- | ---: | ---: |
| 9 | 3 | square | 4 | 0x5 | 0 | 2 |
| 9 | 3 | signed | 6 | 0x22 | 1 | 4 |
| 9 | 4 | square | 9 | 0xa | 1 | 2 |
| 9 | 4 | signed | 9 | 0x44 | 2 | 4 |
| 9 | 5 | square | 18 | 0x28 | 3 | 2 |
| 9 | 5 | signed | 18 | 0x110 | 4 | 4 |
| 9 | 6 | square | 35 | 0x280 | 7 | 2 |
| 9 | 6 | signed | 35 | 0x1100 | 8 | 4 |
| 27 | 3 | square | 16 | 0x151 | 0 | 14 |
| 27 | 4 | square | 33 | 0x2a2 | 1 | 14 |
| 27 | 4 | signed | 33 | 0x44404 | 2 | 28 |
| 27 | 5 | square | 66 | 0x4150 | 4 | 28 |
| 81 | 3 | square | 304 | 0x115155401001541411441 | 0 | 268,435,454 |

For example, the unsubdivided normalized word
at 27 has
\[
             Y_{k+8}=Y_{k+6}+Y_{k+4}+Y_k.
\]
Its first eight supports are
\(\{1,25\},\{7,10,13,19\},\{4,10,13,25\},
\{1,4,10,13,16,22\},\{13,16,19,22\},
\{1,4,7,10,13,22\},\{1,16\},\{4,7\}\).
These supports give the full sequence without
another tree traversal.

### Why the finite calculation is a proof

Use one basis vector for every triple of residues
\((a,b,c)\) modulo \(q\,2^{s-1}\), taken up to
independent signs. For the unsigned output at
\(s=3\) omit the factor at two. Let \(l\) be one
modulo the binary factor and \(1/2\) modulo \(q\).
Start from \((2,3,1)\) and take both children
\[
       l(2b,\ 3c+\delta a,\ c-\delta a),
                       \qquad \delta=\pm1 .
\]
Negating one coordinate either permutes the
children or changes signs of their coordinates.
The output of one node is the pair of contributions
from \(b+a,b-a\), applying the square or signed
projection to the odd component and reading \(i\)
from the binary component. This output too is
independent of coordinate signs. Squaring a lifted
odd representative changes the square by a multiple
of \(2^s\). The [tree bijection](quadratic_line_radius_strip_singular_grid_tree.md)
therefore makes this finite linear map exact, with
the extra power \(l^{k-1}\) already accounting for
normalization. Every representation of a given
position contributes to the same output cell.

At the odd modulus the linear step factors into
a swap of \(a,b\) after summing the two rotations
of \((a,c)\). Indeed on the plane the matrix
\((a,c)\mapsto((a+3c)/2,(c-a)/2)\) has cube
minus the identity. Its inverse gives the other
child up to signs. Write \(J=R_0+R_0^{-1}\) on
the signed quotient, with the sum interpreted on
the two-element orbit of the orientations. Although
one rotation alone needs a choice of signs, the
sum descends and \(J^2=J\) by cancellation of the
two identity terms. The finite computation below
uses both children directly.

Form successive binary vectors \(V_0,V_1,\ldots\)
starting at the root and stop on the first linear
dependence, say of degree \(b\). Processing even
unseen coordinates by assigning a new index as
needed appends zeros to earlier vectors. This is
exact elimination on the reachable part. Applying
the same map to the relation proves it at every
shift. The output vectors \(Y_1,Y_2,\ldots\)
inherit the relation. Extend them to length \(2b\)
and eliminate on the columns
\((Y_{j+1},\ldots,Y_{j+b})\), \(0\le j\le b\).
Any dependence now gives \(b\) consecutive zeros
for the corresponding output combination, hence
zeros forever by the inherited recurrence. The
first such dependence is the minimal polynomial.

For \(Z^vP(Z)\) with \(P(0)=1\), the preperiod is
exactly \(v\), and the period is the order of
\(Z\bmod P\). At 81 the degree-80 result is
the square of \(\mathtt{0x177e1079969}\).
Successive gcds with \(Z^{2^j}+Z\) on the
remaining cofactor find factors of degrees
1, 3, 9 and 27. The replay checks that a proposed
multiple \(2\prod_j(2^j-1)\) gives the identity
modulo the full polynomial, removes every redundant
prime divisor and checks that each final prime
division fails. This gives \(2(2^{27}-1)\).
A requested high index uses binary powering of
\(Z\) modulo the minimal polynomial. Its coefficients
select the initial words to XOR.

## Exact orders at six target heights

Take \(d=59,61\) and \(q_0=11260861,11260877,11260889\),
with \(n=dq_0\). To get the actual row first undo
the normalization by multiplying the odd coordinate
by \(2^{(n-3)/2}\) for signed outputs, or \(2^{n-3}\)
for squares. Use the [trace deletion](quadratic_line_radius_strip_singular_grid_order.md)
identity on each row separately. XOR its ordinary
table with those of heights \(e=1,d,q_0\) pushed
by \(V_{n/e}(W,2^e)\). At height one the only
mark is \(W=1\). The lift from one adds back the
intersection of the two proper lift sets. All
prime factors of these multipliers are outside
seven modulo 24, so no mark toggles. For the
square outputs the trace squared depends only on
\(W^2\). For signed outputs choose the representative
that is one modulo four, which pins the sign at
three as well. The traced sign modulo four depends
only on this binary representative. Thus a single
lift per odd cell suffices, even for maps with
collisions. These calculations use the quadratic
quotient with \(2^e\) reduced before multiplication.

The odd-side trace alignment can also be expressed
independently of the source height. With the
alternative coordinate \(U'=2^{(1-e)/2}W\) for
source height \(e\), the lift of odd length \(r\)
acts as
\[
          L_r(U')=2^{(1-r)/2}V_r(U',2),\qquad
          L_rL_t=L_{rt}.
\]
This follows by scaling both roots of the quadratic.
Their ratio \(\xi\) is a norm-one unit in the
unramified quadratic ring at three because the
discriminant is two modulo three. Its order divides
\(4\cdot3^{m-1}\), by reduction at three followed
by successive cubing. The squared lift
\(2(\xi^r+\xi^{-r}+2)\) thus depends on \(r\) only
up to sign modulo that order. The unsquared formula
has period dividing \(8\cdot3^{m-1}\), since each
root squared and divided by two is \(\xi\) or its
inverse. At \(e\ge3\) the trace preserves the sign
modulo four. At \(e=1\) the code uses the direct
binary trace as well.

The following are **physical** residues, with all
proper lifts removed. The first count is over the
whole square table modulo 81. The other two columns
select \(w^2=1\bmod32,64\) respectively, and list
only cells whose parity is odd.

| \(d\) | \(q_0\) | Count at 81 | \(w^2\bmod27\) at 32 | \(\chi_4(w)w\bmod9\) at 64 |
| ---: | ---: | ---: | --- | --- |
| 59 | 11260861 | 13 | 4, 13, 19, 22 | 2, 4, 5, 7 |
| 59 | 11260877 | 11 | 1, 7, 22, 25 | empty |
| 59 | 11260889 | 17 | 1, 7, 13, 16 | empty |
| 61 | 11260861 | 17 | 4, 7 | 1, 4, 5, 8 |
| 61 | 11260877 | 11 | 7, 10, 13, 16, 22, 25 | 2, 4, 5, 7 |
| 61 | 11260889 | 15 | 1, 13, 22, 25 | 2, 4, 5, 7 |

All unsigned classes in the last column are even.
Sign selection there matters, and still loses every
odd answer at two of the heights. Each middle list
has at least two entries. The earlier size inequality
loses at most one label per base \(d\) across the
three heights. The 84 odd cells at 81 therefore
give at least **82 distinct prime cores** with
marks in band, and the 24 at \(27\times32\) give
at least **22**. These are separate bounds on
overlapping populations. Distinctness follows
from the exact order and uniqueness at fixed
order. A core can be far smaller than the
corresponding label because of a square cofactor.

## Replay, limitations and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_threeorbit.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_threeorbit.py)
agreed with the independent root sieve at all
143 combinations of row and output, through
\(k=11\). All 26 direct proper-lift deletions
at \(n=15,33\) agreed after correcting an initial
scale error. The initial code undid one extra
factor of two in the odd coordinate and failed
the first toy deletion. The successful run used
.30 M4 CPU and .32 wall seconds, peak 31,506,432
bytes RSS. The first two recurrence runs used
.13 and .15 CPU, and the failed extension .10.
Total .68 CPU and .74 summed wall seconds. There
was no training, cloud, accelerator or large power.
Independent reproduction of the target outputs
is open.

The [original proof costs](quadratic_line_radius_strip_singular_grid_tree.md)
are 171.47–220.19 projected T4-days on the 59 side
and 177.29–227.65 on the 61 side, including replay.
After the 75-day reserve the larger side leaves
62.35–112.71 days for generation, sieve, recovery,
other tests and retries. A fixed residue in the
last column still has more than \(2^{332195370}\)
positions before the proof condition: take one
valid progression modulo \(9\cdot64\) up to
\(2^{\lfloor(n+2)/2\rfloor}\) and delete all
proper lifts by the earlier bound. The chosen
small dyadic classes are far coarser than the
221,464,153 or 228,971,412 bits required in the
two trace plans. No prime yield or improvement
on the [direct model](quadratic_line_deep.md)
of 252,934–253,125 T4-years follows from these
counts. A next test is to prove when the projected
period-two behavior at nine survives arbitrary
dyadic refinement, then use the normalized trace
alignment to cancel the high-order terms.
