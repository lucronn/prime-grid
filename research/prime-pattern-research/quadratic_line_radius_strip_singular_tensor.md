# A carry tensor with both low endpoints fixed

## Protocol · 2026-12-19

For the [single coefficient](quadratic_line_radius_strip_singular_port.md)
impose both low endpoints, bottom one and top minus
five modulo \(2^k\) for a \(k\)-bit prefix. Keep all carry labels
at the cut before higher binary digits. Test whether
its exact matrix product ranks remain small as the
odd ternary height grows. Use the
[signed digits](quadratic_line_radius_strip_singular_reverse.md)
directly over the binary field.

* Predict that the ranks across a vertical split of
  the low-prefix tensor grow with prefix length even
  with both residues fixed. Reject a uniform cap of
  16 upon finding a larger exact rank. Try prefixes
  of three through eight bits, then fresh nine bits.
  Check whether row and column spaces stabilize with
  period two and use an exact repeat to extend the
  result to full odd height when possible.
* Compare ranks with direct carry enumeration at tiny
  heights and prefixes. Check the final scalar by
  direct Lucas composition at small imposed endpoints,
  including zero and one. Test the actual 48-bit
  prefix at small heights if the widths permit.
  Reject on any mismatch. Use one low-priority local
  thread and no production powers.

After finding period-two stabilization and full right
spaces through nine bits, test a pivot argument. At
\(N=2^{k-3}\) predict rank at least \(2N\) whenever
the left and right edge counts reach \(N,N-1\).
Test this in the measured range. Also run the
remaining bits following the 48-bit prefix on the
small odd heights against the independent Cartier
section recursion.

## A rank bound with both low endpoints imposed

For the main [pure-power query](quadratic_line_radius_strip_singular_port.md)
let \(H=209590315\), \(a=L-5\) and \(b=M+1\).
Compute \([X^a]\phi_{3^H}(X)^b\) by the
[signed carry recursion](quadratic_line_radius_strip_singular_reverse.md).
After \(k\) low bits, \(3\le k\le48\), put
\[
        Q=2^k,\qquad N=Q/8,\qquad
        b\bmod Q=1,\qquad a\bmod Q=Q-5 .
\]
Retain the parity tensor on all \(H+1\) carries that
will enter the next binary column. Group consecutive
carry labels from the bottom through \(c_{d-1}\) as
rows and the remaining labels as columns. For every
odd height \(H\) and \(N\le d\le H-N+1\) the rank
of this binary matrix obeys
\[
                   2N\ \le\ {\rm rank}\ \le\ 4N .
\]
The proof uses the exact fixed endpoints above. At
**29 bits** the rank is therefore at least
**134,217,728** at **75,372,589 consecutive cuts**
of the requested height. This concerns an intermediate
state in a bit-at-a-time algorithm that represents the
whole carry tensor as a matrix product along the height.
It leaves algorithms that jump past this prefix, use
the remaining high bits early or apply implicit factors
without expanding their bond spaces open.

### Carry tensor and upper bound

For each edge \(i\), sum the first \(k\) bits of its
two digits into a signed word pair
\[
     p_i=3v_i-u_i,\qquad q_i=v_i-3u_i,\qquad
     0\le u_i,v_i<Q,\quad u_i\mathbin{\&}v_i=0 .
\]
Here \(p_i\) is the upper and \(q_i\) the lower
partial order. Set \(p_0=1\). The tensor entry at
\(c_0,\ldots,c_H\) counts modulo two all choices with
\[
    q_i=p_{i-1}-Qc_{i-1},\quad 1\le i\le H,\qquad
    p_H=Q-5-Qc_H .
\]
These are exactly the carries remaining after the
low bits have been consumed. Negative partial orders
are allowed since higher digits have yet to enter.
The local signed word pair uniquely determines its
two input words.

At the cut after \(d\) edges the previous constraints
leave one state index \(p_d\). Necessarily
\[
            -Q<p_d<3Q,\qquad p_d\equiv3^d\bmod8
\]
because \(p_i=3q_i+8u_i\). The \(4N\) signed
representatives give a matrix product description.
For fixed incoming carry label \(c\), a transition
sends the basis vector at \(p\) to the sum of the
upper endpoint vectors of the edge with \(q=p-Qc\).
At the terminal end, select the coordinate prescribed
by \(c_H\). Factoring the flattened matrix through
this space proves the upper bound. Conversely every
exact matrix product along these carry labels has at
least the flattening rank on its corresponding bond.

### Lower bound by ordered pivots

Fix a word of incoming carry labels. Its state vector
is indexed by signed upper endpoints. Suppose the
least index with odd coefficient is \(p\). Choose the
next carry so that \(q=p-Qc\) is either

* the positive representative in \((0,Q)\), or
* the unique negative representative in \((-3Q,0)\)
  divisible by three.

The second exists since the three negative lifts
have distinct residues modulo three. All endpoint
indices are odd. The next signed upper endpoint \(p'\)
satisfies
\[
        p'=3q+8u=(q+8v)/3\ \ge\ \max(3q,q/3).
\]
The positive lift attains equality uniquely with
\(u=0,v=q\), and the negative lift with
\(u=-q/3,v=0\). Both choices obey the disjoint mask.
Every larger old endpoint gives a strictly larger
\(q\) for the same carry label, hence a strictly larger
lower bound. The new least coefficient is therefore
one even after all cancellations. Its index modulo
\(Q\) is respectively \(3p\) or \(3^{-1}p\).

Starting at any odd seed \(s\), after \(j\) edges
the possible least residues include
\(s3^{2i-j}\), \(0\le i\le j\).
The order of nine modulo \(2^k\) is \(N\) since
\(v_2(9^{2^t}-1)=3+t\), by repeated squaring.
Once \(j\ge N-1\), all \(N\) residues of the
prescribed class modulo eight occur. With \(s=1\)
and \(j=d-1\), append either choice of last lift.
This produces \(N\) distinct positive and \(N\)
distinct negative least indices. Rows with distinct
least indices are independent.

For the other side reverse the edges and replace
each pair \((p_i,q_i)\) by \((-q_i,-p_i)\), just
swapping \(u_i,v_i\). In the boundary case \(d=H\)
the hypothesis forces \(N=1\), and the terminal
label already selects each of the four signed
coordinates separately. Otherwise the reversed initial seed is
five, since the first reversed lower endpoint is
\(-p_H=5-(1-c_H)Q\). Internal labels reverse order.
After \(H-d\ge N-1\) edges every admissible residue
for the least reversed index \(z=-q_{d+1}\) occurs.
Its residue modulo eight is \(5\cdot3^{H-d}\),
equal to \(-3^d\bmod8\) for odd \(H\).
Now the free label \(c_d\) gives \(p_d=Qc_d-z\).
For any desired signed \(p_d\) in the cut space,
choose a least \(z\) in the matching residue and
put \(c_d=(p_d+z)/Q\). This lies in \([-1,5]\).
The resulting column has its greatest supported
index at that \(p_d\). Thus the column space on the
right is the entire \(4N\)-dimensional signed-index
space. Multiplication by this side preserves the
left rank, proving the claim.

## Finite calculations

The [implementation](quadratic_line_radius_strip_singular_tensor.py)
forms the two alternating local transition families,
then propagates binary row spaces from the bottom
and column spaces from the top. At each edge take
the span of all seven carry images of a basis. If
a space equals the space two steps earlier, the
subsequent spaces repeat with period dividing two.
Equality uses elimination on the union of both bases.
The rank at the split is the rank of the matrix of
pairings between the two propagated bases.

At height 209,590,315 the center cuts are
\(d=104795157,104795158\). The period columns give
the earliest detected starting edge count on each
side for this exact two-step repetition.

| Prefix bits | Left period starts | Right period starts | Odd cut | Even cut | Upper bound |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1 | 0 | 2 | 4 | 4 |
| 4 | 2 | 1 | 6 | 8 | 8 |
| 5 | 3 | 2 | 12 | 16 | 16 |
| 6 | 4 | 2 | 28 | 32 | 32 |
| 7 | 5 | 4 | 56 | 64 | 64 |
| 8 | 5 | 4 | 120 | 128 | 128 |
| 9 | 6 | 4 | 240 | 256 | 256 |

The cap of 16 failed at six bits. Fresh nine bits
also reached the upper bound on the even cut. The
odd deficit \(2^{\lfloor(k-1)/2\rfloor}\) fits the
seven measured prefixes, with no general proof used.
At \(k=48\), \(N=2^{45}\) exceeds the target height,
so the pivot theorem does not imply this pattern
continues through all 48 bits.

### Scalar checks and remaining work

For an independent low-prefix calculation, start at
zero carries. For each input bit pair \((b_i,a_i)\)
and each choice of one digit per edge, subtract the
digit vector of bottom, interior differences and top
from the current carries plus \((b_i,0,\ldots,0,a_i)\),
and halve if integral. XOR equal outcomes. Processing
all bits of \(a\) suffices when \(1\le b\le a\)
because all full path orders increase and the two
words of every edge are bounded by its upper endpoint.
Read the all-zero carry coefficient at the end.

At heights 1, 3 and 5, direct binary updating matched
all 27 flattening ranks at prefixes 3, 4 and 5.
For each height and \(k=3,4,7\), use \(b=1,1+2^k\)
and the first six \(a\ge3^H b\) with \(a=-5\bmod2^k\).
All 108 scalar answers matched independent normalized
series powers, with 56 ones. The degree of these
controls is at most 96. With the full 48 prescribed
bits the small heights gave the following states.

| Height | Nonzero carry words | Ranks from bottom to top | Completed answers | Ones |
| ---: | ---: | --- | ---: | ---: |
| 1 | 0 | 0 | 8 | 0 |
| 3 | 29 | 2, 6, 2 | 8 | 2 |
| 5 | 582 | 2, 8, 18, 12, 3 | 8 | 2 |

For those answers use \(b=1+2^{48}t\),
\(a=2^{48}(3^Ht+s)-5\) with \(t=0,1\) and
\(s=1,2,3,4\). Retain the shared prefix state,
apply the remaining bits separately and compare
the scalar with the [Cartier recursion](quadratic_line_radius_strip_singular_cartier.py).
All 24 agreed. These are coefficient controls.
The production wheel, scale and upper bits of the
center construction impose additional constraints.

## Cost

Run `/usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_tensor.py`.
The final M4 run used 1.11 CPU seconds, 2.63 wall
seconds and 39,452,672 bytes peak RSS. All three
runs totaled 2.54 CPU seconds and 8.95 summed wall
seconds with the same peak. No production powers,
training, GPU, cloud or primality tests.

At 29 bits even one dense binary matrix between
two adjacent bonds of the proved size takes at
least \(2^{54}\) bits, or 2 PiB. This estimate only
applies to dense storage. The direct sparse transition
construction examines \(3^{29}=68{,}630{,}377{,}364{,}883\)
signed digit words. Exactly 9 of the 27 low triples
have \(q=1,3\bmod8\), with four possible preceding
signed lifts each. Across both phases, storing one
32-bit carry and column code per nonzero entry would
use \(16\cdot3^{28}\) bytes, about 333 TiB. The
same local families repeat across the height.
Implicit application or a different representation
can avoid these explicit arrays.

No production time estimate for the subsequent
columns and final readout follows. The original
budget of 238,684–253,599 seconds per weighted-plan
answer includes the separate 90.23–101.97 T4-day
proof and independent replay reserve in its annual
calculation. A decisive test is to restrict the
carry pairing by the higher bits before forming
the low-prefix tensor. Many independent low-prefix
states could act identically on that restricted space.

