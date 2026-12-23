# Reflections of one length across the rounded grid

## Question and scope

Give a selector all \(t\le 2^{24}\) reflected product parities at a
common length \(d+1\), including the case \(t=2^{24}\) and
\(d=l-1\). Can a simultaneous sign estimate survive the cancellation
of the leading product in every even subset? The [distinct-length
argument](prime_reflection.md) leaves these subsets open.

Use the same uniform anchor \(a=x+2^l y\) with
\(l=83,048,426,\ n=2l+1\), public rounded shifts \(C_e\), odd
\(W<2^{1590}\), and \(S=2^{166096404-2046}\). The physical labels are
\(N_e=c+S(C_e+Wa)\) with \(0\le c<S\). Fix the grid, training data and
coins before drawing the anchor. Write
\[
 X_e=(Wx+C_e)\bmod 2^l,\quad
 K_e=\lfloor(Wx+C_e)/2^l\rfloor,\quad
 Y_e=(Wy+K_e)\bmod 2^{l+1}.
\]
All bit indices start at zero. For \(1\le d<l\) observe the vector
\[
 T_e=\bigoplus_{i=0}^d [X_e]_i[Y_e]_{d-i}.
\]
Any order of reading these bits, including adaptive stopping, is a
function of the full vector. The bounds below concern the average
over one uniform draw without additional anchor remainders. They
allow six choices with binary verification feedback by taking the
list on the all-failure path.

## A weight for each even product

Define a binary word of length \(d\) for each slot and a weight for
each subset \(E\) of slots by
\[
 B_e(i)=[X_e]_i\oplus[Y_e]_{d-1-i},\quad
 A_i=\bigoplus_{e\in E}B_e(i),\qquad
 w_E=\sum_{i=0}^{d-1} A_i.
\]
Use the true carries in this definition. Put
\(\chi_E(T)=(-1)^{\oplus_{e\in E}T_e}\), and let \(J\le1+tW<2^{1615}\)
count the joint intervals of constancy of the \(K_e\)'s. For any
complex \(|f(x)|,|g(y)|\le1\) and **even** nonempty \(E\),
\[
 \left|\mathbb E f(x)g(y)\chi_E(T){\bf1}_{w_E=h}\right|
 \le \min\{\Pr(w_E=h),\sqrt J\,2^{-h/2}\}.                 \tag{1}
\]
For **odd** \(E\) the bound on the unweighted correlation is
\(\sqrt J\,2^{-(d+1)/2}\). Indeed at the first differing row bit every
slot contributes the same leading column bit, which survives an odd
number of copies. Row orthogonality follows as in the
[single leading product](prime_reflection.md).

### Proof of (1)

Freeze the joint carries on one interval and extend the formulas with
these constants to all \(x,y\). Over the binary field write
\[
 [X_e]_i=x_i+c_{e,i}(x_{<i}),\qquad
 [Y_e]_j=y_j+b_{e,j}(y_{<j}).
\]
Oddness of \(W\) gives the displayed dependence. The Boolean
difference of \(c_{e,i+1}\) in bit \(x_i\) equals
\(c_{e,i}+[W]_1\). Changing \(x_i\) from zero to one adds \(W2^i\),
so the next bit toggles by bit one of \(W\) plus the carry from bit
\(i\). The identical formula holds for \(b\) on the other side.

For even \(E\) all \(x_i y_{d-i}\) cancel. At stage \(i<d\) put
\(j=d-1-i\) and take the phase
\[
 \phi_i=\sum_{e\in E}
    \left(x_i b_{e,j+1}+c_{e,i+1}y_j+c_{e,i}b_{e,j+1}\right)
       \pmod2 .
\]
Summing these phases leaves just the separate terms
\(\sum_e(c_{e,0}y_d+x_d b_{e,0}+c_{e,d}b_{e,0})\) from the
original exponent. Absorb their signs into \(f,g\).
Hold \(x_{<i},y_{<j}\) fixed. In the two free bits \(x_i,y_j\)
the coefficient of \(x_i y_j\) in \(\phi_i\) is
\[
 \sum_{e\in E}(c_{e,i}+b_{e,j})=A_i\pmod2 .
\]
In particular \(A_i\) is fixed before either free bit is chosen.

Use \(2^d\) states, starting with the low \(d\) bits of \(y\).
In increasing order of \(i\), replace \(y_j\) by \(x_i\).
The other state bits at this stage are exactly \(x_{<i},y_{<j}\).
For each setting of the other bits use the two-by-two matrix
with row \(x_i\), column \(y_j\) and entry
\[
                 \tfrac12(-1)^{\phi_i}u^{A_i}.
\]
At \(|u|=\sqrt2\), a block with \(A_i=0\) is a rank-one sign
matrix divided by two. A block with \(A_i=1\) has orthogonal sign
rows scaled by \(u/2\). Both have operator norm one. The layers
are direct sums of these blocks up to permutations. There is a
unique path between each initial \(y\) and final \(x\), so the
product has entries \(2^{-d}\chi_E(T)u^{w_E}\) up to the separate
signs above. Its operator norm is at most one.

Average the unused high bits into the separate tests, which can
only lower their root mean square norms. The correlation polynomial
on this circle is bounded by \(\|f\|_2\|g\|_2\) with probability
norms. Restrict \(f\) to each true carry interval and add the bounds
by Cauchy–Schwarz, paying at most \(\sqrt J\). Extract coefficient
\(h\) by integration on the circle. The factor \(2^{-h/2}\) follows
from its radius. The probability bound is immediate from absolute
values. This proves (1) with the actual weight histogram.

## From individual weights to the whole vector

For a cutoff \(H\) let \(p_E=\Pr(w_E<H)\). Allow a fixed collection
\(\mathcal B\) of \(M\) exceptional nonempty even subsets and put
\[
 \Delta^2=\sum_{\substack{E\ne\varnothing,\ |E|\ {\rm even}\\
                          E\notin\mathcal B}}p_E^2,\qquad
 R=\Delta+\sqrt J\,2^{(t-d-1)/2}
             +4\sqrt J\,2^{(t-H)/2}.                         \tag{2}
\]
Equivalently \(\Delta^2\) is the expected number of the included
subsets whose words have weight below \(H\) on **both** of two
independent anchors, counting subsets with multiplicity. The two
draws use the same fixed public shifts. No independence among the
slots is required.

For a bounded function \(|F|\le1\) on the binary cube remove its
constant and exceptional Walsh terms, obtaining \(F_*\).
With \(\widehat F(E)=2^{-t}\sum_v F(v)\chi_E(v)\), Parseval gives
\(\sum_E|\widehat F(E)|^2\le1\) under the uniform cube measure
even when the actual answers have a different law. Equation (1)
and the geometric sum over \(h\ge H\) bound each even correlation
by \(p_E+4\sqrt J\,2^{-H/2}\). Cauchy–Schwarz over the remaining
Walsh terms gives
\[
                 |\mathbb E f(x)g(y)F_*(T)|\le R.            \tag{3}
\]
Thus the required aggregate uses squared probabilities. It avoids
conditioning on rare answer strings or demanding that every even
subset has large weight for every anchor.

One unconditional consequence holds for all public shifts.
If \(F(\mathbf1+v)=-F(v)\), only odd subsets occur and the bound
is just \(\sqrt J\,2^{(t-d-1)/2}\). At any separated phase the
effect of replacing an arbitrary bounded \(F\) by its average on
\(v,\mathbf1+v\) is bounded by this same quantity. This applies
to the additive phases in the sieve below. The prime indicator
itself has no such expansion established here.

### Sufficient test for six choices

Let \(Z=2^z\) be below the labels. Use the [Ramanujan
square](prime_popcounts.md) \(V\) with all squarefree divisors
through \(Z\) coprime to \(m=SW\). It is nonnegative, equals one
at prime labels, and has constant \(1/G\le12.59690/(z\log2)\).
For the two \(z\)'s below the absolute nonconstant coefficient sum
times \(G\) is at most \(L=2^{2z+48}\) by the
[ordered divisor bound](prime_reflection.md).
A primitive frequency with denominator \(1<q\le Z^2\) contributes
a separated phase \({\rm e}(mh a/q)\), where
\({\rm e}(v)=\exp(2\pi\mathrm i v)\), times a slot-dependent unit
factor. Complete periods cancel, so each fixed slot has
\(\mathbb E V(N_e)\le(1+L2^{2z-n})/G\).

For one choice let \(p_s(v)\) be the probability of selecting slot
\(s\) on answer vector \(v\), extended to all cube points. Then
\(\sum_s|\widehat p_s(E)|\le1\) for every \(E\). Nonnegativity of
\(V\) bounds the contribution of the empty character and each
exception separately by \((1+L2^{2z-n})/G\). For each nonconstant
frequency use (3) on
\(F(v)=\sum_s p_s(v)\,{\rm e}(h(c+SC_s)/q)\), which has modulus
at most one. The constant sieve term of the remaining characters
vanishes for a full choice since \(\sum_s p_s(v)=1\). Pad a short
list with arbitrary slots. Summing over six choices gives
\[
 \Pr(\text{at least one prime})
 \le \frac6G\left[(1+M)(1+L2^{2z-n})+LR\right].             \tag{4}
\]

At \(t=2^{24},\ d=l-1\) these are **sufficient hypotheses**.

| \(z\) | \(H\) | Exceptions \(M\) | Required \(\Delta\) at most | Bound from (4) below |
| ---: | ---: | ---: | ---: | ---: |
| 512 | \(t+8192\) | 0 | \(2^{-1100}\) | .214 |
| 2,000,000 | \(t+8,004,096\) | 8,191 | \(2^{-4,000,100}\) | .447 |

For the second row, \(L\Delta\le2^{-52}\) and the weighted tail
after multiplication by \(L\) is below \(2^{-1189}\).
For the first row \(L\Delta\le2^{-28}\). Both bounds use
\(\sqrt J<2^{808}\) and \(\log 2>.6931\).

## A cheaper single joint statistic

The public shifts split as \(C_{uv}=C_0+A_u+D_v\) by assigning
12 grid directions to each index. For fixed sets \(U,V'\) the
single parity \(\bigoplus_{u\in U,v\in V'}T_{uv}\) can be obtained
by counting pairs in rectangles. Put \(P_u=Wa+C_0+A_u\) and
\(Q_u=-1-P_u\). For each bit position \(r\),
\[
 [P_u+D_v]_r=[P_u]_r\oplus[D_v]_r\oplus
       {\bf1}_{D_v\bmod 2^r>Q_u\bmod 2^r}.
\]
This is exactly the carry test. At the paired positions
\(r=i,\ s=l+d-i\), sort the combined \(D_v,Q_u\) residues at
each position with \(D_v\) first on ties. Group the \(D_v\)'s by
their two current bits. Within each of four groups, requiring
both sum bits to be one gives one horizontal and one vertical
rank inequality for each \(u\). Count the resulting orthants
modulo two by a sweep in the first rank and a binary indexed tree
on the second rank. XOR the counts over \(i\).

With \(b=2^{12}\), this takes \(O((l+d)b\log b)\) operations on
small ranks and carries after obtaining the anchor and 24 shift
words. To include rank preparation, update each residue order by
a stable partition on its next bit. Generate the current sum bits
of all half subsets in \(O(b)\) operations per position by adjoining
one direction at a time and maintaining the carry per sum. Complement
the \(P_u\) bits to produce \(Q_u\). To traverse the high positions
backwards, save the permutation and carries at blocks of
\(\lceil\sqrt{l+d}\rceil\) positions in a forward pass. Replay
one block at a time from its saved start, storing its per-position
orders and current bits for reverse reading. This costs
\(O(b\sqrt{l+d})\) auxiliary small words plus the input words.
The anchor multiplication and generation of the 24 full offsets
are additional common costs. This is one aggregate bit, with
no measured speedup against packed bit scans. A single bit offers
only two possible fixed choices per list position, already covered
by the [short advice bound](prime_shared_distance.md).

## Remaining test

The weight hypotheses in the table are open for the actual rounded
grid. A pairwise distance estimate alone leaves higher products
uncontrolled. For instance \(000,110,101,011\) have all pairwise
distances two and total XOR zero. Enumerating \(2^{t-1}-1\) even
products is prohibitive. A next test is to bound the expected count
of simultaneous small weights in (2) from the arithmetic of the
rounded shifts, allowing a short explicit list of exceptional
products. No prime labels, training, production runs or new
throughput measurements enter these deductions.
