# Summing affine runs before the scalar trace test

## Protocol · 2026-12-19

Use the [two-dimensional cyclic transfer](quadratic_line_radius_strip_singular_grid_cmcycle.md).
Diagonalize the constant-weight plus letter. Collapse each
run of pluses after a minus to one matrix, preserving the
wraparound at the starting point. Test a scalar recurrence
for a palindromic composition of the word length and compare
its answer on every signed address through height nine at
depths zero through seven. Hold heights ten to twelve for
confirmation. Compare with the open tree at five and
both previous cyclic transfers. For arbitrary words
through length nine compare the exact cyclic run expansion
with the original three-dimensional trace, including
rotated words starting in a plus run. Reject on any mismatch.
Use a missing wraparound and a sorted run list as controls.
Test an explicit pair that is indistinguishable by local
sign counts yet differs in its target residue.

At the lag-22 target test a separate necessary condition
for long affine runs. Work only at 1,024 bits. Drop every
run state multiplied by a power of the contracting ratio
with exponent at least 1,024. If at most 257 positions
remain in shorter runs and there are at most 129 mirrored
pairs of runs, the surviving scalar should have bounded
height in a quadratic ring. Multiply by a common denominator
and try to exclude the entire class by one congruence
using the first 1,024 known bits of the requested root.
Check a small version directly on nontrivial passing and
failing residues. Count the part pruned and price the
remaining formula at 8.77995 T4-days per answer. No prime
labels, fitting, full-size powers or accelerators.

### Multiscale check after the 1,024-bit test

The height filter excluded the prescribed class.
Next test all palindromic compositions with at most
four mirrored pairs, without a restriction on the total
short length. Use five values \(M=16\cdot5^i\) for
\(i=0,\ldots,4\), with precision \(2M\) and maximal
short length \(M-16\). Require strict rejection at
each scale. The induction below should then rule out
every one of these compositions at the production
height. Use doubling to lift the quadratic root and
compare with the single-bit lift at low precision.

## A cyclic run formula

Use the previous spin letters \(A_-,A_+\). Write
\[
 \beta=b^2/5=-b-2,\quad \beta^2-\beta+4=0,\quad
 c=a/b=(1-\beta)/2,\quad
 t=a/(a-b),\quad g=t-1=(\beta-2)/3 .
\]
Here \(\beta\) is the odd root and \(v_2(c)=1\).
Use \(n=2k+1\). For the square class \(w^2\) the number
of plus letters must be even, so the number \(j\) of
minus letters is odd. At fixed \(j\) count just words
beginning with a minus. Indeed, counting all marked minus
positions multiplies the full count by \(j\), and rotation
gives \(n\) times the count starting in that position.
Both multipliers are odd. This also works on periodic
words, without choosing a unique representative.

Write the marked word as \(j\) blocks, each consisting of
a minus followed by \(\ell_i-1\) pluses. These lengths
are positive and sum to \(n\). If the original starting
position is inside a plus run, its initial pluses belong
to the last block after rotation. Write \(V\) for the
spin word. Then
\[
 \operatorname{tr}V=g^j b^{n-j}U,\qquad
 U=\operatorname{tr}\prod_{i=1}^j M(c^{\ell_i}),\qquad
 M(z)=\begin{pmatrix}1&2z\\1&-z\end{pmatrix}.
\]
To see this, use the eigenbasis \((1,0)^t,(t,1)^t\)
of \(A_+\). The other letter becomes
\(\left(\begin{smallmatrix}-t&-4/3\\1&g\end{smallmatrix}\right)\)
since \(t(1-t)=2/3\). Exchange the two basis vectors.
Divide the length-\(\ell\) block by \(g b^{\ell-1}\).
Its diagonal entries are \(1,-c^\ell\), and the lower
left entry is the constant \(-4/(3g)\). The product of
the off-diagonal entries is \(2c^\ell\). A single diagonal
similarity now gives \(M(c^\ell)\).

This proves an exact expansion over cyclic subsets
\[
 U=\sum_{S\subseteq\{1,\ldots,j\}}
     (-1)^{|S|}(-2)^{b(S)}c^{\sum_{i\in S}\ell_i},
\]
where \(b(S)\) counts transitions from outside to inside
on the circle, including the last-to-first edge. It is
zero for both the empty and the full set. Choose the
second column at the indices in \(S\) in the trace
expansion. Each entry into \(S\) supplies a factor
two and there are \(|S|-b(S)\) internal negative signs.
At precision \(H\) a term vanishes when its length
sum plus \(b(S)\) reaches \(H\). This expansion is
a control. The scalar recurrence below evaluates all
its terms together.

## A single residue for a composition

Reversing the list of gaps reverses the circle up to
rotation, preserving its trace. The fixed lists have
the form
\[
 (\ell_1,\ldots,\ell_d,\ell_0,\ell_d,\ldots,\ell_1),\qquad
 j=2d+1,\quad \ell_0=2(k-u)+1,\quad u=\sum_{i=1}^d\ell_i.
\]
They correspond exactly to minus-centered palindromes
by placing the marked first minus in the middle of
the original word. Their cumulative cuts form an
arbitrary \(d\)-subset of \(1,\ldots,k\).

Put \(S=\left(\begin{smallmatrix}1&2\\2&-2\end{smallmatrix}\right)\),
so \(SM(z)=3\operatorname{diag}(1,2z)\).
For \(P=M(c^{\ell_d})\cdots M(c^{\ell_1})\), the
palindrome product is \(S^{-1}P^t S M(c^{\ell_0})P\).
Write \(3PS^{-1}P^t=\left(\begin{smallmatrix}q&r\\r&s/2\end{smallmatrix}\right)\).
Starting at \((1,1,-1)\), for \(i=1,\ldots,d\) and
\(z=c^{\ell_i}\) use
\[
 (q,r,s)\leftarrow
 (q+4zr+2z^2s,\ q+zr-z^2s,\ 2q-4zr+z^2s).
\]
Then \(U=q+c^{\ell_0}s\). The normalized signed root
for \(k>0\) is exactly
\[
 \boxed{\quad x=\frac{\beta-2}{3}\,\beta^k(-1/3)^d
                         \left(q+c^{\ell_0}s\right).\quad}
\]
Indeed dividing the spin trace by \(5^{(n-j)/2}\)
leaves the displayed prefactor since \(g^2=-\beta/3\).
The root is one modulo four. Every nonempty proper
subset in the expansion contributes a multiple of
four and the full subset has valuation \(n\ge3\).
At \(k=0\) the spin trace is minus one, so return
the normalized root one separately. All updates can
be made modulo \(2^{h+2}\) at signed depth \(h\).

### Why the order survives summing the affine letters

Consider the two lists
\((i,j,m,j,i)\) and \((j,i,m,i,j)\), where
\(i<j,\ m\ge i\) is odd. With \(x=c^i,y=c^j,z=c^m\)
the first \(U\) minus the second is
\[
              6(x-y)\big(2xy-x-y+z(2-x-y)\big).
\]
This follows from the adjacent two- and three-subsets
in the expansion. Its valuation is exactly \(2i+1\)
since the bracket has its unique lowest term at \(-x\).
The signed-root prefactors are identical units. Yet the
two cyclic sign lists have the same count of every
contiguous sign word through length \(i\). No such
window contains two minus signs, and each minus supplies
one window at every possible offset.

At \(k=166096422\) take \(i=\lfloor(n-2)/5\rfloor
=66438568,\ j=i+1,\ m=n-4i-2\).
The two signed outputs differ already at bit \(132877137\),
below the required \(166096399\)-bit precision at lag 22.
This rules out recovering every individual output by
an unordered run histogram or by those local counts.
It gives no lower bound on a method that sums a whole
fiber without recovering individual outputs.

## A target-specific exclusion for long runs

The [wider starts](quadratic_line_radius_strip_singular_grid_cmdeep.md)
have \(w=1\bmod2^{164915749}\). The following test
uses only \(w\bmod 2^{2M}\). In the full palindromic
list replace \(c^\ell\) by zero at each \(\ell\ge2M\),
and let \(U_0\) be the resulting trace. Suppose at least
one run is replaced, \(d\le d_*\), and the sum of
all unreplaced lengths, including both copies of any
paired length, is at most \(s_*\). Put
\[
 D=3^{d_*+1}2^{s_*},\qquad
 Z=Dg(-1/3)^d U_0.
\]
Since \(2c=1-\beta\) and \(3g=\beta-2\),
\(Z\in\mathbb Z[\beta]\). The complex embedding gives
\(|\beta|=2,\ |g|=\sqrt{2/3},\ |c|=1\).
Conjugate each matrix by the same diagonal change to
\(\left(\begin{smallmatrix}1&\sqrt2 z\\\sqrt2&-z\end{smallmatrix}\right)\).
Its operator norm is \(\sqrt3\) for \(|z|=1\) or \(z=0\).
At least one factor has rank one, so the trace of
the product has absolute value at most its operator
norm. Hence \(|U_0|\le3^{d+1/2}\) and \(|Z|\le D\sqrt2\).

Write \(\beta^M=A_M\beta+C_M\) with integer coefficients.
Since \(v_2(1-\beta)=2\), the conjugate power vanishes
modulo \(2^{2M}\), giving \(A_M\beta=A_M+C_M\) there.
For \(Z=z_0+z_1\beta\), the integer
\(A_M z_0+(A_M+C_M)z_1\) is both the coefficient of
\(\beta\) in \(\beta^M Z\) and congruent to \(A_M Z\).
Its absolute value is at most
\(2^M|Z|/|\operatorname{Im}\beta|\le2^M D\sqrt{8/15}\).
On the other hand \(x=w\bmod2^{2M}\) would force
\(Z=Dw\beta^{-k}\bmod2^{2M}\), since every replacement
was exact at this precision. Consequently a **single**
test rejects the entire class whenever
\[
 \operatorname{dist}\!\left(A_M D w\beta^{-k},2^{2M}\mathbb Z\right)
                         >2^M D ,
\]
where distance uses the nearest integer representative.

At \(M=512,\ d_*=129,\ s_*=257\) the distance has 1,023
bits and the bound 976. This already discards more than
\(2^{2799}\) compositions. In fact the \(d=129\) choices
with every paired length at least 1,024 and central length
at least 1,025 number
\(\binom{k-512-129\cdot1024+129}{129}\), by distributing
the remaining half-length among 130 parts.

For \(d_*=4\) the successive \(M_i=16\cdot5^i\) with
\(s_*=M_i-16\) give the following exact bit lengths.

| \(M_i\) | Bound | Distance |
| ---: | ---: | ---: |
| 16 | 24 | 31 |
| 80 | 152 | 159 |
| 400 | 792 | 799 |
| 2,000 | 3,992 | 3,999 |
| 10,000 | 19,992 | 19,996 |

Suppose any composition with \(d\le4\) passes the target.
Order its \(d+1\) lengths, counting one representative
from each pair and the center. By induction the length at
zero-based rank \(i\) is strictly less than \(2M_i\).
Otherwise at scale \(i\) only earlier lengths are short.
By induction their summed length including repetitions
is at most \(4\sum_{t<i}M_t=M_i-16\), and at least
one run is replaced. That scale would exclude the
composition. But then the full length would be less
than \(4\sum_{i=0}^4 M_i=49984\), contradicting
\(n=332192845\). Thus every list with at most nine
minus signs is excluded. These represent exactly
\(\sum_{i=0}^4\binom{k}{i}=31712454819526717171028860076209\)
palindromic compositions. These two exclusion counts
need not be added.

## Checks, cost and remaining work

The [replay](quadratic_line_radius_strip_singular_grid_cmrun.py)
compared the cyclic subset formula with the original
three-dimensional trace on 1,022 words through length
nine. Dropping the initial pluses broke all 502 applicable
cases. The scalar formula matched the full open-tree
multiset on 8,191 paths modulo 4,096. In the two cyclic
transfers a packed forward traversal from every source
matched all 200 traces. All 2,550 initial and 765
confirmation addresses agreed with the scalar calculation,
including 904 odd answers. Sorting the paired lengths
caused 876 errors. The order-sensitive difference formula
passed 72 checks. There were 1,026 small height-filter
checks with 171 actual matches and 706 rejections. All
actual matches survived. No stochastic measurements or
discovery-rate extrapolations enter these identities.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmrun.py
~~~

The initial and multiscale replays used .19 and .27
M4 CPU seconds, **.46 CPU seconds** total, .49 summed
wall, peak RSS 24,641,536 bytes. No production powers,
fitting, prime searches, GPU or cloud. A separate
calculation by binary powering in the quadratic ring
reproduced all six exclusion bounds, both counts and
the 1,023 signed roots through height nine modulo
\(2^{32}\), including height zero. It used .11 M4
CPU seconds, .12 wall, peak RSS 16,318,464 bytes.

At lag 22, \(h=k-25=166096397\). A direct scalar
evaluation uses \(h+2\) bits and one three-coordinate
update per paired length, followed by the central term.
All \(2^k-\sum_{d\le129}\binom{k}d>2^{k-1}\)
compositions with more than 129 pairs remain outside
the two exclusions. Even one bit of traffic per remaining
composition exceeds the previous \(2^{61}\)-bit allowance
for 8.77995 T4-days per answer. The conditional TF39
schedule still lacks a priced evaluator. The next question
is whether the bounded-height comparison can sum many
short runs together while controlling their joint
denominator, especially when no individual gap reaches
the truncation threshold.
