# Projecting the norm-one sum

## A fixed support and a fresh kernel · 2026-12-19

Write \(q=2^{23}\), \(F=\mathbb F_{q^2}\), \(V=q^2\),
\(\bar z=z^q\), and \(G=\{z:z\bar z=1\}\). Use the
[46-bit circle](prime_cube_compact.md) with one of
the \(q+1\) tags omitted. The observation specifies a
coset of a binary subspace \(K\) of dimension \(d\).
There are \(D=2^d\) lifts. Keep a lift of norm one
only as a possible singleton. For any other nonzero
lift \(s\), recover at most one unordered pair from
\[
                  X^2+sX+s/\bar s=0.
\]
Indeed \(a+b=s\) implies \(ab=s/\bar s\). Verify
membership, distinctness and the sum. Apply any
extra sieve to the proposed labels before ranking.
A pair requires both labels to survive.

Try the singletons first and then the pairs, breaking
ties uniformly within each class. Give a pair one
primary attempt at either address. A true pair marks
both. An address already tried can be skipped. Credit
only the true singleton or true pair, even if a
different proposal shares a marked address. Reserve
one independent replay for the winning primary.
Zero marks, three or more marks and false marks get
no credit here.

A pair with norm-one sum has \(a/b\) of order three,
by expanding \((a+b)(1/a+1/b)=1\). Each cubic orbit
gives three such pairs, and the omitted tag deletes
two pairs. Charge the \(q-1\) remaining pairs once,
including the one summing to the omitted tag. The
[previous unconditional debit](prime_cube_compact.md)
is \((q-1)(1+2^{-25})(p_+^2+2p_+2^{-42})\). The
following pair bounds concern every fixed true pair
outside this exception.

## Moment bounds for any fixed survivor mask

Condition on all labels and the extra sieve. Sample
\(K\) uniformly and independently. If the sieve
would leave \(Y\) tags, its restriction to the
shortlist gives the same proposals as intersecting
with this fixed mask. No scan of \(Y\) is required.
Write \(n=D-1\), and let \(N\) count competing
non-aliased pair sums. One may pad their distinct
nonzero differences from the true sum up to
\[
   N_*=\min\{\tbinom Y2-1,\ \tbinom q2-q\}.
\]
Padding only lowers success. Similarly the singleton
competitor count for a true singleton is \(Y-1\).
For either list, if \(C\) counts the competitors in
the observed coset, then
\[
  \mu=E C=\frac{nN}{V-1},\qquad
  \nu=E C^2=\mu+\frac{n(n-1)N(N-1)}{(V-1)(V-2)}.
\]
Every two different nonzero binary vectors are
independent. Counting images of a point and of an
ordered pair proves both identities. The same proof
applies to a fixed padded list.

For \(T\) primary attempts put
\(f_T(c)=\min(1,T/(1+c))\). Its expectation is a
lower bound on singleton recovery. For a true pair
subtract at most \(Yn/(V-1)\) from the pair bound
for any competing singleton. The subtraction can be
reduced to \(Yn/[T(V-1)]\), since removing one
attempt costs at most \(1/T\) in \(f_T(c)\) for
the first removal, and a total of \(j/T\) for
\(j\) removals. Indeed \(f_{T-j}\ge(1-j/T)f_T\)
for \(0\le j\le T\). With \(T\ge D\) no singleton
charge is needed, since each lift gives at most
one proposal. A true singleton also has the simple
bound \(1-(Y-1)n/[(4T-2)(V-1)]\). For \(c\ge T\),
\(1-f_T(c)\le c/(4T-2)\) follows from
\((c-2T+2)(c-2T+1)\ge0\) on integers.

For a sharp bound using these two moments, choose
three integers \(i,j,k\) from \(0,\ldots,n\).
Interpolate \(f_T\) quadratically at them and
check that the polynomial lies below \(f_T\) at
every integer. Its expected value is
\[
   \sum_{\rm cyclic} w_i f_T(i),\qquad
   w_i=\frac{\nu-(j+k)\mu+jk}{(i-j)(i-k)}.
\]
When the three weights are nonnegative they give a
matching distribution on the three nodes. This
certifies optimality given only the two moments and
the support. For \(n=1\) use the exact Bernoulli law.

For \(Y=q\) the pair floors before singleton cost,
rounded down, are

| \(d\) | \(T=1\) | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|
| 1 | .750000089 | 1 | 1 | 1 | 1 |
| 2 | .437500134 | .750000178 | .937500044 | 1 | 1 |
| 3 | .234375078 | .468750134 | .650000187 | .825000125 | .930555625 |
| 4 | .121093791 | .242187583 | .363281375 | .479166815 | .583333519 |

The nonconstant entries use the following triples,
in order of increasing \(T\). These also specify a
short rational replay by the preceding formula.

* \(d=2\) uses \((0,1,3),(0,1,2),(0,1,3)\).
* \(d=3\) uses \((2,3,7),(0,3,7),(0,3,4),(1,4,5),(2,3,5)\).
* \(d=4\) uses \((6,7,15)\) three times and
  \((0,7,8)\) twice.

## Extra information from the circle

Pad to **all** pairs in \(G\), including cubic
pairs, solely to overcount competing lifts. For
\(z\ne0\), \(z\) is a pair sum exactly when
\(\operatorname{Tr}_{q/2}(1/(z\bar z))=1\).
Dividing the displayed quadratic by \(z^2\) gives
the Artin–Schreier equation. A trace of one gives
two conjugate roots after normalization, hence two
norm-one tags after multiplication by \(z\).
Conversely the normalized roots for a true pair
are interchanged by conjugation. Set
\[
  h(z)=(-1)^{\operatorname{Tr}_{q/2}(1/(z\bar z))},
  \qquad h(0)=1 .
\]
Take independent uniform \(U_1,\ldots,U_d\in F\)
and for every nonzero binary \(e\) use the sign
\(h(s+e\cdot U)\). Their negative count overcounts
the pair competitors on a full-rank draw. Conditioning
on full rank costs at most \(n/V\) in a payoff in
\([0,1]\), by the union bound on a nonzero relation.

For a subset of \(k>0\) signs, a binary change of
basis makes just \(m\) of them depend on \(U_1\),
where
\[
  1\le m\le M_k=\left\lfloor
       \frac{k\,2^{r-1}}{2^r-1}\right\rfloor,
   \qquad r=\lceil\log_2(k+1)\rceil.
\]
Their indices span dimension \(r'\ge r\). Average
the active count over the nonzero functionals on
that span and extend a minimizing functional to
the ambient space. The average decreases with \(r'\).

The absolute expectation of their product is at
most \(b(M_k)\), using the increasing bounds
\[
\begin{split}
 b(1)&=1/q,\qquad b(2)=3/q+1/V,\\
 b(m)&=(4m-2)/\sqrt q+
       (1+\tbinom{m+1}2)/q+\tbinom m2/V
       \quad(m\ge3).
\end{split}
\]

* One active sign has mean \(-1/q\) by counting
  norm fibers. For two active signs the difference
  of their shifts is uniform in \(F\). The mean
  absolute autocorrelation is at most the largest
  absolute normalized Fourier coefficient of \(h\),
  by Cauchy–Schwarz and Parseval. Indeed its mean
  square is \(\sum_\xi|\widehat h(\xi)|^4\), while
  \(\sum_\xi|\widehat h(\xi)|^2=1\).
  For a nonzero additive frequency \(\xi\) the
  unnormalized coefficient is
  \(q+1-(\sum_{x\in G}\psi(\xi x))^2\), by unique
  pair sums, with \(\psi\) the absolute trace sign.
  Grouping \(\xi x\) by its relative trace \(t\)
  gives the negative Kloosterman sum with phase
  \(t+\sqrt{\xi\bar\xi}/t\) over \(t\ne0\). In fact
  there is one point at trace zero and
  \(1-(-1)^{\operatorname{Tr}_{q/2}(\xi\bar\xi/t^2)}\)
  at each other trace. The Hasse bound for the
  two-simple-pole Artin–Schreier curve gives
  \(2\sqrt q\), proving the stated Fourier bound.
* For \(m\ge3\), freeze the other variables.
  Two active shifts coincide with probability
  \(1/V\) per pair. Otherwise write
  \(U_1=x+\eta y\), \(x,y\in\mathbb F_q\),
  \(\eta+\bar\eta=1\). A shift \(\delta\) contributes
  the reciprocal of
  \((x+\eta y+\delta)(x+\bar\eta y+\bar\delta)\).
  Equal-orientation poles from distinct shifts
  never coincide. Each unordered pair of shifts,
  allowing repetition, spoils at most one \(y\)
  by opposite-orientation coincidence. On the
  other lines the phase has \(2m\) simple poles,
  none rational over \(\mathbb F_q\), and vanishes
  at infinity. The smooth Artin–Schreier curve
  \(w^2+w=\text{phase}\) has genus \(2m-1\)
  by the simple-pole genus formula. Hasse–Weil,
  removing the contribution at infinity, bounds
  the absolute sum over \(x\) by
  \((4m-2)\sqrt q+1\). Trivial bounds on spoiled
  lines and coincident shifts give \(b(m)\).

The Walsh coefficient of the payoff on any
\(k\)-element set of signs is
\[
  A_k=2^{-n}\sum_{i=0}^k\sum_{j=0}^{n-k}
       (-1)^i\binom ki\binom{n-k}j f_T(i+j).
\]
Consequently a second pair floor, before the
singleton charge, is
\[
        A_0-\sum_{k=1}^n\binom nk |A_k| b(M_k)-n/V.
\]
Here \(A_0\) is the fair independent binomial
answer. Only the displayed error bound uses the
actual dependence. Substituting \(\sqrt q>2896.30937\)
and rounding down gives the following improvements.
For \(T\ge D\) the exact floor is one.

| \(d\) | \(T=1\) | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|
| 2 | .4687499 | .8124999 | .9687499 | 1 | 1 |
| 3 | .2489882 | .4900777 | .7038450 | .8631191 | .9539462 |
| 4 | .1237987 | .2479564 | .3704167 | .4927456 | .6102023 |

## Structured kernel options

For a fixed binary \(d\)-space \(H\subset F\) and
uniform \(\lambda\ne0\), \(K=\lambda H\) has the
same point inclusion probability. Its second
moment can depend on the mask. The line argument
still works for the full-circle padding, since
\(s+\lambda a=a(\lambda+s/a)\) for \(a\in H\setminus0\).
The shifts \(s/a\) are distinct and each reciprocal
norm now has a nonzero scalar numerator. Use
\(m=k\), keeping \(b(1)\) and using the simple-pole
bound also at \(k=2\), and charge \(1/V\) for
excluding \(\lambda=0\). At \(d=2,T=2\) this
already gives .8121546 before singleton cost.

For an arbitrary mask, take \(K=L(H)\) with
\(L(x)=\sum_{i=0}^{r-1}a_i x^{2^i}\) and independent
uniform field coefficients. Before the full-rank
check, images of any \(j\le r\) independent inputs
are independent uniform elements. The first \(j\)
columns form a nonsingular Moore matrix, since a
nonzero linearized polynomial of degree at most
\(2^{j-1}\) cannot vanish on a \(j\)-space. Other
entries of a dependent tuple follow by linearity.
Thus every product involving at most \(r\) input
positions has the same expectation as for a random
binary map. In particular a quadratic minorant of
the count of competing **input positions** can use
\(E C=nN/V\) and \(E C(C-1)=n(n-1)N^2/V^2\) at
\(r=2\). Debit \(n/V\) for possible rank loss,
or resample and include the same conditioning
allowance. The singleton union charge after
resampling is at most \(Yn/[T(V-n)]\).

These are decoding probabilities conditional on
obtaining the observation. Each nonzero output
functional of the geometric sequence still has
[linear recurrence degree 46](quadratic_line_radius_strip_singular_cancel_projection.md).
The estimates give no reduction in the cost of
acquiring that sequence.
