# Independent audit of the optimal parity tree

## Protocol before enumeration · December 21, 2026

Challenge the proposed [sharp tree bound](gfn_theta_line_mass.md)
for iid marks, one nomination and arbitrary
adaptive affine parity replies. Try eight leaf slots,
nine available coordinates, three replies, and mark
probability 1/8, exactly on the proposed extended
boundary. Include constant questions, repeated nominees,
unused coordinates and all supports. Optimize directly
by the exact distribution of each path transcript.
Require equality with the half-split rule and recover
strict superiority of at least one other strategy at
3/4, outside the theorem. Check the transcript arithmetic
by literal support enumeration on a full-rank and a
rank-deficient path. Use at most one M4 CPU second,
no new labels, GPU or cloud.

## Review of the general argument

The clean-coordinate recursion in the [proposed proof](gfn_theta_line_mass.md)
survives adaptivity. After fixing the seed, all exterior
coordinates and all previously encountered clean groups,
the zero path up to the current query is determined.
A later clean coordinate has coefficient zero on every
earlier question, since alone it would otherwise depart
there. Consequently the suffix keeps its independent
law even conditioned on reaching this query. If a group
has c clean slots, put \(q=1-p\),
\(E_c=(1+(1-2p)^c)/2\) and let R be the lower miss bound
for the suffix. A flipped offset gives a lower miss bound
\(q^c+(1-E_c)R\ge E_c R\), since
\(q^c\ge(1-2p)^cR\). On a departure with an empty
current group, unique clean marks in other siblings
cannot be nominated there. These statements condition
on the dirty and repeated coordinates being absent.
Each support with only one dirty coordinate marked
is a separate forced loss.

Here is a check of the constants up to \(Np=1\).
Write \(w=p/q\) and \(H(c)=E_c/q^c\). For \(N\ge4\)
the group capacities s sum to N, each at most \(N/2\).
The even binomial sum \(H(c)\le\cosh(cw)\) gives
\[
 \prod H(c)\le\exp\left(w^2\sum s^2/2\right)
 \le \exp(4/9)<1.56
\]
using \(Nw\le4/3\). On restoring any missing slot
\[
 H(c+1)/H(c)=1+w\tanh(c\,\operatorname{artanh}w)
 \le1+cw^2\le1+w(1-w)/2.
\]
The last step uses \(c\le N/2-1\) and \((N-1)w\le1\).
The additive cost per dirty slot in the product is
therefore at most \(.78w\), covered by its singleton
loss of w after factoring out \(q^n\) for n distinct
nominees. The squared ratio is at most \(1+w\), covering
two restored slots per excess duplicate via
\(q^n=q^N(1+w)^{N-n}\). A coordinate of multiplicity
m at least two consumes \(m\le2(m-1)\) slots. At N = 2
all the H factors equal one. This verifies the bound
including repeated nominees and arbitrary exterior bits.

## Direct three-query optimization

For a fixed path, collect the three masks as rows of a
binary matrix A. Affine offsets only interchange child
names. Each coordinate j has a three-bit column \(h_j\).
With independent marks X put \(P_b=\Pr(AX=b)\).
For \(p\ne1/2\), conditioning on the single coordinate
and inverting the two-by-two mixture gives
\[
 \Pr(X_j=1,AX=b)=
 \frac p{1-2p}\big((1-p)P_{b+h_j}-pP_b\big).
\]
Addition is binary XOR. Maximize this expression over
the columns present on each leaf. The transcript weights
are computed independently by the eight-term transform
\[
 P_b=\frac18\sum_{t\in\mathbb F_2^3}(-1)^{t\cdot b}
                (1-2p)^{|\{j:t\cdot h_j=1\}|}.
\]
These are joint leaf weights, so a pair of child optima
can be added without normalizing for the prefix.

Coordinate permutations preserve the iid law. All
three-mask choices reduce to 11,440 histograms of nine
columns in eight classes. For a given first and second
mask, every split of each two-bit class is attainable
by the third mask. Merge adjacent classes and maximize
the sum of the two leaf scores separately at **each**
of the four observed prefixes. Repeat on the 220
two-mask histograms, then compare ten root sizes.
This permits every adaptive choice. A randomized policy
is a mixture of these deterministic policies.

At \(p=1/8\) the optimum is exactly
\(635751/1048576\), attained by half splits. Only a
first mask of size four achieves it. At \(p=3/4\) the
optimum is \(255/256\) versus \(4011/4096\) for half
splits. Testing three singleton coordinates and naming
a fourth on failure attains the former. Direct enumeration
of all 512 supports matched the per-leaf values at both
rates on matrices of ranks three and two.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_theta_line_tree.py
~~~

The [independent checker](gfn_theta_line_tree.py)
used .26 M4 CPU / .29 elapsed seconds and 17,137,664
bytes peak RSS. Calculations use exact integers and
fractions. These checks concern the independent model.
The physical prime rates, dependence corrections,
query implementation and proof costs belong to the
[single-progression analysis](gfn_theta_line.md).
