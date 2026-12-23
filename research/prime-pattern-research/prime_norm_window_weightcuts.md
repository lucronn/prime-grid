# Cutting regular norm intervals by endpoint weights

## Protocol · 2026-12-20

Keep the [regular nine products](prime_norm_window_regular.md)
on the [original 56-quartet tree](prime_norm_window_zero.md).
Test whether dropping entire weight levels can save more of
the raw low-table work than dropping a single progression.
Fix a diagonal mass allowance \(2^{-40}\) before using the
free high words. Charge every lost exact site, including those
at composites. Compare unweighted and incidence counts with
arbitrary left and right unary cuts under that allowance.
Test a scalar contraction based on matching endpoint weights
and see whether low-rank checksums can supply the remaining
inclusion test. Require a priced evaluation before counting
an improvement in discovery time.

Use single-threaded tiny controls. Match the gates against
direct binomial coefficients, rotated sites and exact finite
matrices. Remove the inclusion test, shorten the weight
period, and count errors. The experiments concern arithmetic
identities and deterministic bounds. They use no prime labels,
fitted models, GPU or cloud resources.

## Quantitative result

For \(b=110730962\), write \(m=b/2,\ t=37585,\ D=2t,\ B=2^b\).
In **both** unaries require the low word to have between
\(m-t\) and \(m+t\) one bits, inclusive. At weight \(m-t\)
additionally require its first eight bits, read as a byte,
to lie in \(0,\ldots,185\). Any fixed ordering of the
coordinates works. On the first query the resulting
normalized logs of the expected counts satisfy

| Raw count before overlapping intervals cancel | Lower log base 2 | Upper log base 2 |
| --- | ---: | ---: |
| Distinct active sites | 824352.2267 | 824352.2411 |
| All incidences in the ordinary section basis | 899522.2267 | 899522.2411 |

The lower bounds hold for *every* pair of unary deletions
retaining diagonal density at least \(1-2^{-40}\). The
displayed cut is within 1% of the optimum in each count.
The old full normalized counts were \((3/2)^b\) and \(2^b\).
The new counts still exclude explicit enumeration at the
expected-work budget. No lower tail conclusion follows here.

If a separate bitwise inclusion gate is available, **75,171**
separable terms suffice to skip every strict interval while
preserving the retained diagonal. This is the minimum under
the same allowance. A single constant term also expresses
the scalar without listing the sections. Acquiring the
inclusion gate in that expression remains the bottleneck.

## The area mean for a fixed cut

Write \(\xi,\eta\) for the two regular low words. A site
is active if \(\xi\subseteq\eta\) bitwise. It then contributes
to all sections in the Boolean interval \([\xi,\eta]\).
There are \(2^{|\eta|-|\xi|}\) of them, where vertical bars
count one bits. In a full XOR only \(\xi=\eta\) survives.

Condition on any passing wheel word. As in the
[rotated mean](prime_norm_window_regular.md), each low pair
has mean \(m_0/B\) per slot with relative error below
\(2^{-6000000}\) and \(.99998470<m_0<.99998471\).
Every bound on counts below allows this relative error.
The low words are fixed throughout the free high-word range.
The origin, cuts and any external random seed may depend on
the passing low word. They must be independent of that high
word for this argument. Normalize the first decision by
\(\mathcal L=24\cdot4\cdot32768\,m_0\).

For two unary masks let \(E\) be the intersection of the
retained words. Replacing each mask by \(E\) keeps exactly
the same diagonal and can only decrease both raw counts.
Put \(\epsilon=2^{-40}\) and require \(|E|\ge(1-\epsilon)B\),
using cardinality for sets. For \(z=1,2\) define
\[
 C_z(E)=B^{-1}\sum_{\substack{x,y\in E\\ x\subseteq y}}
                       z^{|y|-|x|}.
\]
These are the normalized raw union and incidence means.
When several fixed cuts are used on different quartets
the argument applies individually with this allowance.

## Tail and boundary arithmetic

Set \(p_j=2^{-b}\binom{b}{m+j}\) and \(M=m+1/2\). Wallis
gives \(1/\sqrt{\pi M}<p_0<1/\sqrt{\pi m}\). The ratio
\(p_t/p_0\) is the product over \(1\le j\le t\) of
\((1-x_j)/(1+x_j)\), with \(x_j=(j-1/2)/M\).
Expanding the logarithm through the cubic term gives
\[
 -t^2/M-\frac{a}{1-(t/M)^2}
 \le\log(p_t/p_0)\le-t^2/M-a,\qquad
 a=\frac{t^2(2t^2-1)}{12M^3}.
\]
For the remaining tail use \(p_{j+1}/p_j=(m-j)/(m+j+1)\)
through \(j+1=54000\). Beyond that point the decreasing
ratio gives a geometric upper bound. The [replay](prime_norm_window_weightcuts.py)
gets, with \(U=2\sum_{j>t}p_j\),
\[
 .999809 < U/\epsilon < .999810,\qquad
 (U+p_t)/\epsilon>1.000501 .
\]
Thus the central \(D+1\) levels suffice, while even the
\(D\) largest levels leave too many words out.

At \(m-t\), the surviving fraction with the byte restriction is
\[
 a_*=\sum_{u=0}^{185}
 \frac{(m-t)_{\underline{|u|}}(m+t)_{\underline{8-|u|}}}
      {(b)_{\underline8}}
 =.7269601133962\ldots ,
\]
where the underlined indices denote falling factorials.
The direct enclosure gives \((U+(1-a_*)p_t)/\epsilon
<.999999\). The partial level leaves enough diagonal mass.

## Upper bound for the two raw counts

At distance \(d=|y|-|x|\), choose the \(d\) changed bits
and then a common word on the other \(b-d\). The unrestricted
central cut allows \(D-d+1\) common weights, for \(0\le d\le D\).
The maximum binomial mass at any such dimension is at most
\(1/\sqrt{\pi(m-t)}\). At \(d=D\) the smaller word has
exact weight \(m-t\), with a constant number of possible
partners for every such word. Its surviving fraction is
exactly \(a_*\).

As \(d\) decreases by one, the ratio of successive factors
\(\binom bd(z/2)^d\) is at most
\(\theta=2D/(z(b-D+1))\). Summing the geometric derivative
therefore gives
\[
 C_z(E)\le
 \frac{\binom bD(z/2)^D}{\sqrt{\pi(m-t)}}
          \left(a_*+(1-\theta)^{-2}-1\right).
\]

## Lower bound for arbitrary unary deletions

Partition the cube into symmetric saturated inclusion chains.
Such a partition starts with one point at dimension zero.
For each chain at the next step, append the top with the new
bit set. The remaining copies with that bit set form a shorter
symmetric chain, omitted when empty. In any such partition,
the sum of the chain lengths capped at \(D\) equals the
total size of the \(D\) largest levels. Indeed those levels
meet every chain at its capped length.

For this lower bound only, discard even the retained words
more than 50,000 weights from the middle. Hoeffding charges
at most \(2\exp(-2\cdot50001^2/b)<.000000054\epsilon\).
The remaining family exceeds the \(D\) largest levels by
more than \(.0005\epsilon B\) words. In any chain with
\(h>D\) such words, pair its \(j\)-th with its \((j+D)\)-th
for \(1\le j\le h-D\). There are at least
\(.0005\epsilon B\) pairs across the partition. Their
distances \(d\) are in \([D,100000]\).

Now permute the coordinates of the partition uniformly.
For given comparable words of weights \(i,i+d\), the
chance they share a chain is at most
\[
 \min\left\{\binom{b-i}d^{-1},\binom{i+d}d^{-1}\right\}
 \le\binom{m+t}D^{-1}.
\]
Condition on one word and use symmetry among its possible
partners at the other rank, of which at most one belongs
to its chain. For the last inequality the larger upper
index is at least \(m+d/2\ge m+t\) and \(d\le100000\)
is well below the middle of that binomial row.
The random partition argument gives
\[
                 C_z(E)\ \ge\ .0005\epsilon\,z^D\binom{m+t}D .
\]
The numerical enclosure uses Robbins' logarithmic factorial
bounds with remainders \(1/(12n+1),1/(12n)\). At \(z=1,2\)
the respective ratios of upper to lower bound are below
1.00992 and 1.00804.

## A scalar contraction and the missing test

On an available gate \(x\subseteq y\), matching weights
forces \(x=y\). Thus the extra binary kernel can be written
as the sum over \(m-t\le j\le m+t\) of
\([x\in E,|x|=j][y\in E,|y|=j]\). A cyclic weight coordinate
of length \(D+1\) also suffices. A shorter period \(D\)
admits the two boundary weights together.

Suppose a kernel of binary rank \(r\) has ones at every
retained diagonal and zeros on every strict comparable
retained pair, with arbitrary other entries. Along a chain
of \(h\) retained words the principal matrix is triangular
with ones on the diagonal, hence \(r\ge h\). The symmetric
chain count forces a chain of length at least \(D+1\)
under this allowance. The weight construction attains it.
Without any deletion, the corresponding minimum is \(b+1\).

An explicit constant term uses the [rotated coordinates](prime_norm_window_regular.md)
\(X(w)=36w^2+21w,\ Y(l)=2l^2+l,\ M_0=WJ\), with
\(\tau=(t_0+dP)/2\) for a fixed translate. Put
\(I=(27M_0)^{-1}\bmod B\),
\(\xi=\sigma+I(X-27\tau)\bmod B,\ \eta=\sigma-IY\bmod B\).
Use the ordinary clipped unaries. For any rank bits
\(c_i\) set
\[
\begin{aligned}
 A&=\sum_{w:\xi\in E}q^{X(w)}u^{-\xi}v^{-|\xi|},\\
 R&=\sum_{l:\eta\in E}q^{Y(l)}(1+u)^\eta v^{|\eta|},\\
 H&=q^{-27\tau}\left(\sum_i c_i q^{-27M_0 i B}\right)
                         \sum_{\delta=0}^{B-1}q^{27M_0\delta}.
\end{aligned}
\]
Over the binary field the answer is
\(\operatorname{CT}_{q,u,v} A R H\).
The \(q\) equation gives \(X+Y=27\tau+27M_0(iB-\delta)\)
and enforces the matching residue at 27. The \(u\) constant
is \(\binom{\eta}{\xi}\bmod2=[\xi\subseteq\eta]\) by Lucas,
while \(v\) enforces equal weights. Together they imply
\(\xi=\eta\), hence \(\delta=0\). Every retained exact
site contributes its rank bit once. The expression combines
all low sections algebraically. The \(u\) exponents still
span the low-word range. Extracting the \(v\) constant first
restricts \((1+u)^\eta\) to its top *weight* term when
paired with \(u^{-\xi}\), leaving precisely the original
word equality.

## A bound for randomized checksums

For any binary matrix with \(n\) diagonal ones, \(S\)
nonzero entries and rank \(r>0\), one has \(rS\ge n^2\).
Restrict to those diagonal indices. Order them uniformly
at random and retain each row having no earlier one in
its support. The corresponding principal submatrix is
triangular with diagonal ones. If the restricted row
weights are \(s_i\), its expected size is
\(\sum_i1/s_i\ge n^2/S\). This also applies to each fixed
seed of a randomized checksum. A test for equality of two
\(h\)-bit checksums has rank at most \(2^h\).

Allow direct inclusion tests on \(a\) of the \(b\) coordinates
and a remaining rank-\(r\) kernel. On the \(2^a\) square
blocks where the directly tested coordinates agree, the
inclusion gate is automatic. Apply the matrix bound in
each block and Cauchy–Schwarz across blocks. At diagonal
density \(p\), the normalized raw pair mean is at least
\[
                        p^2\,2^{b-a}/r .
\]
This remains valid in expectation at fixed rank with
\(p\) replaced by its mean over independent seeds. For the
first decision and \(p\ge1-2^{-40}\), keeping expected
pair visits below \(2^{67}\) requires \(b-a\le112\)
even at \(r=2^{67}\). At \(r=75171\) it requires
\(b-a\le61\). For a blanket error debit on *all*
off-diagonal visits, subtract the diagonal from the
lower bound. Already \(b-a=17\) at rank 75,171 gives
over two million expected extra visits in the first query.
This prices explicit pair processing and first-moment
error arguments. It leaves implicit summation and
cancellation across physical pairs open.

## Calendar and replay

Across all 7,340,032 slots the omitted exact-site
probability is at most \(7340032/2^{40}=.00000667572021484375\)
by the uniform area mean and \(m_0<.999985\). This single
union covers all later decisions on the same cuts and
all false competitors created by deletion. The original
Dirichlet GRH supply, wheel through \(2^{25}\), guard squares,
zero historical exclusions and proof charges are the same
as in the [23-bit schedule](prime_norm_window_zero.md).
The conditional floor after this debit exceeds **.5000207298**.
It charges one deterministic base-3 primary, independent
base-6 verification, input, preparation, per-slot work,
execution and 75 reserve days. The remaining 19,018,314
seconds cover every exact acquisition and all other overhead.
If scheduled separately, the 23 responses at 75,171 weight
levels would allow only 11.00003 seconds per aggregate
level on average. There is no priced evaluator for these
levels. The [direct projection](prime_norm_window_reciprocal.md)
is still about 138,222 years for 50% on a T4 plus one
concurrent M4 thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_weightcuts.py
~~~

The [small replay](prime_norm_window_weightcuts.py) checked
164 chain rank pairs, all 65,536 four-by-four binary matrices,
all 16 two-bit retained families, 230,728 weight-gate pairs
and 264 rotated comparisons. The short weight period failed
on 1,172 pairs. Omitting the bitwise inclusion gate changed
121 rotated replies, and 858 strict dominated sites occurred
before the weight check. The final low-priority M4 run used
.16 CPU and .17 wall seconds with peak 17,760,256 bytes RSS.
Nine timed runs including exploratory arithmetic used .38
CPU and .48 summed wall seconds. These are internal checks.
An independent replay and a price for the joint constant
term are still needed.
