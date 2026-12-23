# Interpolating the same Lucas–Lehmer checkpoint across exponents

The canonical step-28 residues on the 2,329,806 [archived PrimeNet
exponents](grid_census.md) require the **maximum possible polynomial
degree, 2,329,805**, as a function of the exponent. The same maximum
holds separately on the two large subsets below. These are exact
statements for the ordinary seed 4.

A common block of **121,000,000 bits** distinguishes every one of the
2,328,349 labels below 450 million. Even granting arbitrary choices of
signed 64-bit integer weights, a linear reconstruction of those blocks
needs at least 586,001 shared values. This limits compression by counting
values to less than fourfold in that model.

The [direct bit projection](principal_trace_fold.md) already offers a
much smaller representation using variable shifts of one 63,752,369-byte
integer. The results here test different proposals for turning that
shared checkpoint into a compact interpolant or linear combination.
Even free initialization through this step saves at most
\(28/(332211157-2)<0.00000843\%\) of the Lucas–Lehmer updates.
These bounds concern one early step and give no estimate of the
prime probability after observing the bits.

## A two-node certificate of the exact degree

Set \(C_0=4,\ C_{j+1}=C_j^2-2\) over the integers and \(C=C_{28}\).
It has \(L=510018945\) bits. For each exponent \(p\) define
\[
 M_p=2^p-1,\qquad Q_p=\lfloor C/M_p\rfloor,\qquad
 R_p=C-M_pQ_p .
\]
Thus \(R_p\) is the actual least nonnegative residue. On the full
census \(C/(2^p-1)-C/2^p<1\) since \(L<2p-1\). In particular
\[
 |Q_p-C2^{-p}|<1,\qquad
 Q_p\in\{\lfloor C/2^p\rfloor,\lfloor C/2^p\rfloor+1\}. \tag{1}
\]

For each row, modulo the listed prime \(\ell\), exactly two nodes
collide and all remaining nodes have different residues from them
and each other.

| Population | Nodes | \(a\) | \(b\) | \(\ell\) | Required degree |
|---|---:|---:|---:|---:|---:|
| Full | 2,329,806 | 510,000,317 | 958,323,859 | 224,161,771 | 2,329,805 |
| \(p<450000000\) | 2,328,349 | 332,211,157 | 449,999,783 | 58,894,313 | 2,328,348 |
| \(p\le369177120\) | 727,184 | 332,217,841 | 369,176,663 | 18,479,411 | 727,183 |

All exponents are odd and the node span in each case is less than
\(4\ell\), so the check reduces to looking for gap \(2\ell\).
The [replay](grid_census_interpolate.py) checks every such pair.
It computes \(R_b-R_a=M_aQ_a-M_bQ_b\bmod\ell\), conservatively
allowing all four floor corrections in (1). The possible residues are

| Population | Four differences modulo \(\ell\) |
|---|---|
| Full | 49,208,978 · 223,530,100 · 173,750,025 · 123,909,376 |
| Below 450M | 42,254,556 · 13,221,359 · 20,065,698 · 49,926,814 |
| Measured-plan range | 11,145,369 · 10,444,228 · 2,080,948 · 1,379,807 |

None is zero. For \(n\) nodes, a real polynomial of degree at most
\(n-2\) fitting the values would equal the unique Lagrange interpolant
on the \(n-1\) nodes omitting \(b\). That polynomial has rational
coefficients with denominators prime to \(\ell\), because the retained
nodes are distinct modulo \(\ell\). Evaluating at \(a,b\) must give equal
residues modulo \(\ell\), a contradiction. This also works on every
subset containing the displayed pair.

## Arbitrary subsets and large approximation errors

In each interval below **any** \(k+1\) distinct odd exponents require
degree at least \(k\) to fit the \(R_p\) within absolute error
\(2^{57000000}\) at every node. A single exponent requires one
coefficient. There is no assumption about the selected exponents
being prime, except that we count only archived exponents in the
last column.

| Inclusive lower limit | Inclusive upper limit | Census nodes |
|---:|---:|---:|
| 421,112,516 | 449,999,999 | 572,400 |
| 352,263,397 | 369,177,120 | 335,398 |

Consequently even with an arbitrary partition of the full census
and a separate dense power basis on each piece, at least 572,400
coefficient slots are needed in total. Apply the subset statement to
each piece intersected with the first interval, then add. For the
measured-plan range alone the corresponding bound is 335,398.

To prove it, write \(u,v\) for the limits, \(W=\lfloor(v-u)/2\rfloor\),
\(D=W!\), and \(x_i=(p_i-1)/2\). For \(k\ge1\) set
\[
 \lambda_i=D\big/\prod_{j\ne i}(x_i-x_j).
\]
These are integers since the denominator divides
\((x_i-x_{\min})!(x_{\max}-x_i)!\) up to sign, which divides \(D\).
Ordering the nodes gives
\(\sum_i|\lambda_i|\le D\sum_{i=0}^k1/(i!(k-i)!)=D2^k/k!\).
These weights annihilate polynomials of degree below \(k\).

The weighted sum for \(F(x)=C4^{-x}/2\) is \(D\) times its divided
difference of order \(k\). This divided difference has sign
\((-1)^k\) by the mean value theorem. Its absolute value decreases
when any one node increases, since the change equals the displacement
times the next divided difference with both nodes included, of sign
\((-1)^{k+1}\). The largest possible sorted integer nodes
are consecutive and end at \(x_*=\lfloor(v-1)/2\rfloor\). Their
absolute divided difference is \(F(x_*)3^k/k!\) by the binomial
theorem. Thus the absolute weighted sum is at least
\(DC2^{-v}3^k/k!\). Since \(L-1-v\ge60018945\), this strictly
exceeds the error bound \(D2^k(1+2^{57000000})/k!\) for every \(k\).

Suppose \(P(p_i)=R_{p_i}+e_i\) with \(|e_i|\le2^{57000000}\)
and degree below \(k\). By (1), the weighted sum of \(Q_{p_i}+e_i\)
is nonzero. Its absolute value is at most
\[
 \frac{D2^k}{k!}\big(2^{L-u}+1+2^{57000000}\big)
 <2^{23W+L-u+2}<2^u.
\]
Here \(2^k/k!\le2\), and \(D\le((W+1)/2)^W\le2^{23W}\)
by arithmetic-geometric means. The exponent margins in the last
inequality are 42 and 44 bits, respectively. Yet the weighted sum
of \(P(p_i)\) is zero and \(\sum_i\lambda_i=0\), forcing the same
sum of \(Q_{p_i}+e_i\) to equal \(\sum_i\lambda_i2^{p_i}Q_{p_i}\),
a multiple of \(2^u\). This proves the claim.

## Bounded integer weights on shared values

For the two populations below write
\[
 W_p=\left\lfloor R_p/2^{57000000}\right\rfloor\bmod 2^{121000000}.
\]
We allow a shared offset \(D_0\), arbitrary shared values \(D_1,\ldots,D_s\)
and freely chosen signed integer coefficients \(|b_{ij}|\le2^b\).
Require for every label
\[
 W_{p_i}\equiv D_0+\sum_{j=1}^s b_{ij} D_j\pmod{2^{121000000}}.
\]
The same bounds apply to equality over the reals. The offset and all
weight storage are free in this count.

| Population | \(b\) | Gap cap \(g\) | Input bits \(H\) | Sum bits \(l\) | Lower bound on \(s\) |
|---|---:|---:|---:|---:|---:|
| Below 450M | 0 | 43 | 69,684,164 | 63 | 1,088,815 |
| Below 450M | 64 | 76 | 93,760,192 | 95 | 586,001 |
| Measured-plan range | 0 | 38 | 20,111,778 | 57 | 346,754 |
| Measured-plan range | 64 | 68 | 27,937,746 | 86 | 185,018 |

Sort the nodes \(p_0<\cdots<p_{n-1}\) and set \(h_0=0\),
\(h_i=\min(g,p_i-p_{i-1})\) for \(i>0\).
Choose integer digits \(0\le z_i<2^{h_i}\). There are \(2^H\) choices,
where \(H=\sum h_i\). Set \(S=\sum(2^{h_i}-1)\) and let \(l\)
be its bit length.

The tuple \((\sum z_i,\sum z_i W_{p_i}\bmod 2^{121000000})\)
determines all the digits. Indeed if two choices collide, let \(c_i\)
be their differences. A nonzero vector of differences has
\[
 \left|\sum_i c_i2^{-p_i}\right|\ge2^{-p_{n-1}} .
\]
For the largest changed index \(j\), multiply by \(2^{p_j}\).
Every earlier term is a multiple of \(2^{h_j}\), and
\(0<|c_j|<2^{h_j}\), so the result is a nonzero integer.

Write \(e_i=-(R_{p_i}\bmod2^{57000000})\). Since
\(\sum c_i=0\), the supposed collision gives
\[
 \sum_i c_i(Q_{p_i}+e_i)\equiv0\pmod{2^{178000000}}.
\]
All \(p_i>178000000\). But (1) and the preceding bound show the
absolute sum is at least
\(2^{L-1-p_{n-1}}-S(1+2^{57000000})>0\), while its upper bound is
\(S(2^{L-p_0}+1+2^{57000000})<2^{178000000}\).
The largest \(l\) used is 95. The same argument for any two
distinct nodes with coefficients \(+1,-1\) shows that all window
values are distinct. A filter rejecting a fixed list of \(k\)
forbidden window values therefore removes at most \(k\) labels.

For the proposed representation it suffices to keep
\(\sum z_i\) and the \(s\) integers \(\sum_i z_i b_{ij}\). Thus
\(2^H\le(S+1)(2^{b+1}S+1)^s\le2^{l+(l+b+1)s}\),
which gives the table. Storing 586,001 full-width window values
would take 8,863,265,125,000 bytes before any weights. This is a
bound for the explicit linear representation. A variable shift of
a long bit string falls outside it.

## Reproduction

The [one-thread check](grid_census_interpolate.py) extracts the first
column from 29 saved CSV reports, deduplicates the labels and checks
the census digest. It computes one \(C_{28}\), keeps only the needed
quotient residues and releases the large integer before loading the
reports. It checks 26 toy interpolation subsets with error allowance,
256 mixed-radix signatures and the full population inequalities.
A local run took 1.71 CPU seconds with Python 3.12, python-flint 0.9.0
and NumPy. The numerical checks use integer arithmetic.
