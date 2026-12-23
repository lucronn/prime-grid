# Locating a marked column with fixed weights

Eleven fixed sums over all \(2^{27}\) columns can recover any set of
at most eleven marked positions. Excluding multiples of 5, 13 and 17
gives a six-sum variant. Each sum returns a 29-bit field element.
The model below gives a conditional estimate just above 50% for one
proof attempt in both cases. Computing the exact sums remains open.

The earlier [adaptive search](grid_parallel_pelldiskmidnine.md#selection-with-one-proof-attempt)
uses at most 25 **binary** answers on arbitrary sets of trial survivors.
Here all weights are specified before the first reading. Six field
elements carry 174 bits. Fewer requests alone give no timing advantage.

[Replay](grid_parallel_pelldiskmidpowers.py) ·
[Full-grid test of cyclic evaluation](grid_parallel_pelldiskmidwrap.md) ·
[Common sections](grid_parallel_pelldiskmidsection.md)

## A single rectangle and its weights

Use the [quadratic family](grid_parallel_pelldiskmidnine.md#forcing-an-odd-coordinate)
with \(H=2^{27}, q=166096406, Q=2^q, t=\sqrt Q\).
Write \(B=(N_0-129)/64,\ R=Q/8,\ w_j=j(2t-5-25j)/2\), so that
\((N_j-129)/64=B-Rw_j\). Set \(U=Q/64\) and form
\[
 F(X)=\left(\sum_{-U\le u<U}X^{16u^2+11u}\right)
      \left(\sum_{-4U\le v<4U}X^{2v^2+v}\right).
\]
Choose signed \(x=32u+11,\ y=4v+1\). Each positive odd pair
\(x^2+8y^2=N_j\) has exactly one choice of signs in these classes,
since \(x^2=57\bmod64\). The intervals include every such pair
by \(\sqrt{N_j}<Q/2\). Consequently \([X^{B-Rw_j}]F=A(N_j)\),
the ordinary parity.

Use the field with modulus \(a^{29}+a^2+1\). Let \(c_j\) be the field
element with polynomial-basis word \(H+j\), bit zero first. These
words are distinct and nonzero. For \(W=1,5\) or \(1105\) and
\(i=1,3,\ldots,2K-1\) read
\[
 M_i(X)=\sum_{\substack{0\le j<H\\(N_j,W)=1}}c_j^i X^{Rw_j},
 \qquad S_i=[X^B]F(X)M_i(X).
\]
The optional exclusion is periodic in j with period W. All primes
pass it. The same extraction works by weighting the terms at the
outer sum of the [two repeated sections](grid_parallel_pelldiskmidsection.md#the-two-repeated-operations).

## Reading a sparse set

Let J be the marked positions passing the periodic exclusion.
Then \(S_i=\sum_{j\in J}c_j^i\). Squaring supplies every even power
up to \(2K\). At most K marks give the rational function
\[
 \sum_{i\ge1} S_i z^{i-1}=\sum_{j\in J}\frac{c_j}{1+c_j z}.
\]
Its denominator has degree at most K and its numerator degree below K.
There is no cancellation of poles because the tags are distinct.
Agreement through \(2K\) terms uniquely determines such a fraction
by cross multiplication. The replay uses polynomial Euclidean division
against \(z^{2K}\), reverses the denominator and reads its roots.
It verifies the reconstructed sums and the address range, discards
trial-excluded positions and proposes a uniformly random remaining
position, if any, for the [independent proof](grid_parallel_pelldiskmidnineproof.md).

Beyond capacity different patterns can agree. At \(K=7\), marks
at positions 0 through 14 give exactly the same readings as a single
mark at 15. Indeed all odd powers through 13 have at most three set
bits, so each is a product of at most three linear Frobenius powers.
On the four-dimensional block 0 through 15 these polynomial weights
all sum to zero in characteristic two. This is a synthetic collision.

The two decoders agreed on all 576 supports of size at most three in
the 15 nonzero elements of the four-bit field. The new decoder recovered
216 synthetic supports at prize address width. The full rectangle
product gave position 3 at \(q=14\) and 1, 6, 10, 12 at \(q=16\)
for each W. At \(q=22\) six groups of sixteen included actual false
marks at 3, 66 and 78. The filter at five removed 3 and 78, and the
filter at 1,105 removed all three.

## Cost of evaluating the masks at a point

For \(W=1\) all eleven masks can be evaluated at any nonzero field
point \(\rho\) by 22 polynomial products. Put \(j=u+Lv\),
\(L=2^{13}\) or \(2^{14}\), \(0\le u<L,\ 0\le v<H/L\), and
\(C=-25RL/2\). The identity
\[
 Rw_j=Rw_u+Cu^2+Rw_{Lv}+Cv^2-C(u-v)^2
\]
separates the cross term. Let \(b_u\) have word u. Since
\(c_j=b_u+c_{Lv}\), each power i uses the exponents d whose
set bits are a subset of those of i. For each d, convolve
\(b_u^d\rho^{Rw_u+Cu^2}\) against the kernel
\(\rho^{-Ch^2}\) for \(1-L\le h<H/L\). At output v, multiply by
\(c_{Lv}^{i-d}\rho^{Rw_{Lv}+Cv^2}\) and sum over v and d.
Reduce exponents modulo \(2^{29}-1\) at nonzero points.

Direct evaluation checked all eleven outputs at widths 32, 1,024
and 4,096. At the full width, both splits gave these polynomial-basis
words at \(\rho=a\) in 3.09 and 2.55 CPU seconds on one run.

~~~text
73873476   38486792  109138558  153959793  145303827  443300248
289051664  414850583  346571271  311668946  436136964
~~~

These are \(M_i(a)\). The requested readings require coefficient
extraction from \(F M_i\). The [cyclic test](grid_parallel_pelldiskmidwrap.md)
computes the result of folding the entire product across every
nonzero field point and exhibits a false hit.

## Conditional chance with one proof

Let X count primes, F here count composite marks among the 15,252,215
trial survivors and G count other marks passing W. Use the
[extra-position counts](grid_parallel_pelldiskmidextra.md#finding-every-small-square-divisor)
and the following **unverified assumptions**.

* \(\mu=E X\) is between 110 and 180 per billion trial survivors.
  Concretely \(1.67774365\le\mu\le2.74539870\).
* \(E[X(X-1)]\le1.30\mu^2\) and \(E F\le0.029986419\), as in the
  [earlier model](grid_parallel_pelldiskmidnine.md#selection-with-one-proof-attempt).
* Each possible extra position contributes to \(E G\) at most 182 per
  billion. For example, allow 180 per billion for primality of the
  cofactor after stripping the small square part and two per billion
  for a larger prime square. This is an additional distributional
  assumption. The trial counts alone give no such rate.

All 1,109,234 extras are composite. The 610,954 with small square
part exactly \(5^2\) are excluded by the period-five screen. At
\(W=1105=5\cdot13\cdot17\), subtract at least another 196,471 and
112,600 with small square parts \(13^2\) and \(17^2\).
The last row below uses the [exact correction](grid_parallel_pelldiskmidextra.md#one-fixed-correction-for-any-subset)
to remove every extra, retaining all trial survivors.

| W or correction | K | Possible extras, upper bound | Conditional lower estimate |
|---|---:|---:|---:|
| 1 | 11 | 1,109,234 | 50.1200% |
| 5 | 7 | 498,280 | 50.0412% |
| 1,105 | 6 | 189,209 | 50.1721% |
| 1,090 dilations of the original square series | 6 | 0 | 51.8939% |

For any realized counts \(x,f,g\), credit \(x/(x+f)\) when
\(x+f+g\le K\) and zero otherwise, taking \(0/0=0\).
A lower bound is
\[
 h(x)-cf-dg,\qquad h(x)=x(7-x)/12,\quad
 d=\max_{1\le i\le6}h(i)/(K+1-i),\quad c=\max(1/4,d).
\]
For \(x\ge7\) or \(x=0\) this is nonpositive. On an overrun
\(f+g\ge K+1-x\) suffices. In capacity the replay checks the
finite inequalities with \(g=0\), the strongest case. The lower
estimate in expectation is
\(\mu(6-1.30\mu)/12-c E F-d E G\). Its minimum with fixed charges
occurs at an endpoint by concavity. All table entries round down.
The estimates exclude the cost of obtaining the inputs, hardware
errors, prize priority and publication.
