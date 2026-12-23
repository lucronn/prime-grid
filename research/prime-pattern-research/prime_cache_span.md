# Approximate shared spans on the actual square inputs

## A zero-matrix control with explicit error

Use the [physical cube](prime_cube_compact.md) with
\(H=332192808,\ k=H/2,\ X=2^H,\ K=2^{k+450}\),
and fix any good draw of shifts giving distinct displacements.
Take either the full \(q=2^{23}\) labels or a fixed subset
of \(q\) of them. Index the columns by actual pairs of
positive odd integers \((x,y)\) inside the common clip.
The row \(M_a\) at \(0\le a<K\) has a one at a pair when
\(4x^2+3y^2\) is one of that anchor's labels. A pair has
one fixed norm, hence occurs at **at most \(q\) anchors**,
one possible anchor per tag.

Allow any subspace \(V\) of dimension \(d\) of the binary
row space on these coordinates, chosen from the complete
shift data and private randomness independently of the
anchor. After seeing the anchor allow arbitrary computation
to choose \(\widehat M_a\in V\). Count Hamming errors per
whole row, including false positives. If
\(R_0=\max_a |M_a|\), then
\[
 E_a|\widehat M_a-M_a|
       \ \ge\ E_a|M_a|-\frac{2dR_0 q}{K}.                    \tag{1}
\]
To prove this, replace any estimate that does no better
than zero by zero. A remaining estimate has weight at most
\(2R_0\) by the triangle inequality. Choose a basis from
these remaining estimates. The union of supports of the
basis contains every predicted one and has size at most
\(2dR_0\). The number of true ones anywhere in those columns
is bounded by \(2dR_0 q\). Even recovering all of them with
zero false positives saves at most that many errors.

For any label \(N\), the positive odd representation count
is at most \(\tau(N)/2\). Indeed the [primitive norm
count](prime_cube_certificate.md) gives at most
\(2^{\omega(N/h^2)-1}\) at common divisor \(h\) with
\(h^2\mid N\). All quotients are still seven modulo 24.
Summing \(2^{\omega(N/h^2)}\) gives \(\tau(N)\), since
the local sum at exponent \(e\) is \(e+1\). Every prime
factor exceeds \(2^{20}\), so
\(\tau(N)\le2^{\Omega(N)}\le2^{\lfloor H/20\rfloor}\).
Thus in the full cube the saving in (1) is at most
\[
 d\,2^{46+16609640-166096854}=d\,2^{-149487168}.
\]
The [directed conic count](prime_cache_edges.py) gives
\(E_a|M_a|/q\) between .9999047128085191271 and
.9999047128085191272 per slot. Even \(d=2^{74}\) permits
a saving below \(2^{-149487094}\) expected disagreements
per anchor relative to always returning an empty matrix.
This bound uses neither GRH nor a matching assumption.

A different control concerns the probability of getting
the entire row right. Choose \(d\) coordinate columns that
form an information set of \(V\), by elimination on any
basis. Every nonzero vector in \(V\) has a one on at least
one of those columns. Therefore
\[
 \Pr_a(\widehat M_a\ne M_a)
       \ \ge\ \Pr_a(M_a\ne0)-dq/K.                           \tag{2}
\]
Both arguments allow arbitrary cancellations before the
output is formed. The bounds apply to a method with a
choice among several spans by taking their sum and charging
at most the sum of dimensions. They concern the entries of
the actual pair matrix. Much shorter summaries of that
matrix can evade these bounds.

## Witnesses beyond the prime labels

Assume Dirichlet GRH for the following improvement to
the nonzero-row and exact-rank tests. A witness is a label
\[
 N=fP,\qquad P\text{ prime},\qquad f\in{\cal F},
\]
where \({\cal F}\) contains 1 and, for \(j=1,\ldots,5\),
all products of exactly \(j\) primes \(r=1\bmod3\) in
\(2^{20}<r\le2^{700/j}\), repetitions allowed. The assignment
is unique because \(f\le2^{700}\) and \(P>\sqrt X\).
All factors split in the Eisenstein integers, including
\(P=1\bmod3\). Thus the norm has at least one actual
positive odd representation. Composite witnesses receive
no discovery credit.

Write \(C=\sum_{f\in{\cal F}}1/f\). For \(y\ge2^{20}\)
the [explicit progression bound](quadratic_line_radius_strip_grh.md)
at modulus three gives
\[
 \left|\pi(y;3,1)-\tfrac12\operatorname{Li}(y)\right|
                         <.11\sqrt y\log y .
\]
Indeed dividing the bracket in equation (39) by \(\log y\)
gives a decreasing function bounded above by .107 at the
lower endpoint. Partial summation with \(B=2^{20}\) gives
\[
 \sigma_j=\sum_{B<r\le 2^{700/j},\,r=1\bmod3}\frac1r
    \ge \tfrac12\log(35/j)-.11(3\log B+4)/\sqrt B
    >\tfrac12\log(35/j)-.005 ,
\]
where the sum is over primes. The upper endpoint's
positive error is dominated by the omitted tail of the
integrated error bound. Lower bounds on the five sums are
\(1.77,1.42,1.22,1.07,.96\). Each product has at most
\(j!\) orderings, so
\[
                     C\ \ge\ 1+\sum_{j=1}^5\sigma_j^j/j!
                         \ >\ 4.14 .                         \tag{3}
\]

Put \(p=m/(\varphi(m)\log X)\) and \(\lambda=pC\). On any
of the marginal index intervals of length \(J=Y,K,K+Y\)
in the [one-shift comparison](prime_project_flips.md), the
witness frequency lies between
\[
          l=(1-10^{-6})\lambda,\qquad h=(1+3\cdot10^{-6})\lambda .
                                                                    \tag{4}
\]
For a given \(f\), count primes in the reduced class
\(A_0 f^{-1}\bmod m\) on the label interval divided by
\(f\). Its length is \(mJ/f\). The main term, divided by
\(J\), is between \(p/f\) and \(pH/(f(H-701))\), using
\(X/(2f)<P<X/f\). The two endpoint errors including
rounding cost less than \(2^{29}\sqrt{X/f}\) before
division by \(J\), by the same explicit progression bound.
Relative to \(Jp/f\) this costs at most
\(2^{29+25+350-449}=2^{-45}\) since \(J\ge2^{k+449}\)
and \(p>2^{-25}\). Add the disjoint contributions to obtain
(4). No regularity of the distribution of cofactors inside
a tag is assumed.

At fixed good shifts, for every anchor where the maximum
displacement tag is a witness, select one of its columns.
These columns are distinct because the maximum label
strictly increases with the anchor. At any earlier anchor
that column is zero. The triangular minor therefore gives
\[
               \operatorname{rank}(M_a)_{0\le a<K}\ge Kl
                       >3.72K/2^{23}                         \tag{5}
\]
even for a single fixed tag. This improves the prime-only
minor by more than a factor of four. With \(e\) erroneous
entries in the whole table the same argument gives
\(d\ge Kl-e\), since one entry change costs at most one
rank. Inequalities (1) and (2) address larger errors.

## Probability of missing at least one entry

For random shifts let \(Z\) count witness labels. Before
the denominator coupling, for any two distinct tags freeze
all but a separating shift. On a uniform shift, (4) first
applies to the shifted indicator with the anchor fixed,
then to the other indicator. For the rounded law the
Parseval comparison costs \(\sqrt2 h\,2^{-42}\), since
both indicators have mean square at most \(h\) on the
respective \(K,K+Y\) intervals. Thus
\[
 EZ\ge ql,\qquad EZ^2\le qh+q(q-1)(h^2+\sqrt2 h\,2^{-42}).
\]
For \(s=q\lambda\) and either \(q=2^{22}\) or \(2^{23}\)
the latter is below \(1.000008(s+s^2)\), using
\(2^{23}p>.89957\) and (3). Cauchy–Schwarz bounds
\(\Pr(Z>0)\) below by \((EZ)^2/EZ^2\). Debit \(2^{-35}\)
for the sampling and denominator coupling on this bounded
event. The resulting bounds on the actual draw are
\[
 \begin{array}{c|c|c}
 q & \Pr(M_a\ne0)\text{ above} &
       \Pr(\widehat M_a\ne M_a)\text{ above}\\ \hline
 2^{23}&.788&.788-d\,2^{23}/K\\
 2^{22}&.650&.650-d\,2^{22}/K .
 \end{array}
\]
For example at \(d\le2^{74}\) the subtractions are below
\(2^{-166096756}\). These last probability estimates average
over the grid and anchor. The Hamming guarantee (1) and
the exact rank (5) hold at each fixed good grid. None of
these arguments requires approximating the scalar parity
itself by entries in a shared span. They give no timing for
a method that acquires only the required summaries.

