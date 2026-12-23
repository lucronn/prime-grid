# Window rank of reverse Lucas–Lehmer traces

At \(p=332{,}192{,}807\), a square root of
\(2+2^{(p+1)/2}\) modulo \(2^p-1\), represented as a ratio of
two signed-digit sums, requires **joint recurrence order at least
82,951,788**. Coefficients of the recurrence itself can be arbitrarily
large. The argument applies to rational recurrences and to monic
recurrences modulo the candidate, including a composite candidate.

The [earlier shift and coset bounds](../../cofactor/reuse/transfer/reverse.md)
restrict sparse and multiplicatively symmetric representations. Here
the coefficient sequences can be dense and aperiodic. A low-order
recurrence, common linear state evolution or low-degree polynomial
interpolation of their entries would all imply low window rank.

## Exact numerical exclusions

Put \(M=2^p-1\). For an order \(D=2^s\ge16\), set \(n=D/4\) and
\(C_1(Y)=Y,\ C_{2j}(Y)=C_j(Y)^2-2\). The required trace satisfies
\(C_n(y)=0\bmod M\). At \(D=16\) this is
\(y^4-4y^2+2=0\bmod M\). For odd \(p\) both square-root branches
\(y^2=2\pm2^{(p+1)/2}\bmod M\) satisfy it. At a composite there can
also be roots with different branch choices at different prime factors.

Write the candidate representation as
\[
 y=U(2)/V(2)\bmod M,\qquad
 U(X)=\sum_{i=0}^{p-1}a_iX^i,\quad V(X)=\sum_{i=0}^{p-1}b_iX^i,
\]
where \(a_i,b_i\) are integers of absolute value at most \(A\), and
\(\gcd(V(2),M)=1\). For a chosen window parameter \(m\), stack the
rows \((a_i,a_{i-1},\ldots,a_{i-m})\) and
\((b_i,b_{i-1},\ldots,b_{i-m})\) for \(m\le i<p\) to form \(W\).

Each \(d\) below is an **inclusive exclusion**. The rank of \(W\)
over the rationals must exceed \(d\), and its image modulo \(M\)
must have more than \(M^d\) elements. Both conclusions apply to
every representation satisfying the hypotheses. The table uses
\(A=1\) or \(A=2^{64}-1\), denoted by “word”.

| \(p\) | \(D\) | \(A\) | \(d\) | \(m\) | \(s_H\) | \(b\) | \(c\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 332,192,807 | 16 | 1 | 82,951,787 | 82,999,981 | 48,193 | 27 | 28 |
| 332,192,807 | 16 | word | 82,873,475 | 82,960,793 | 87,317 | 91 | 92 |
| 332,192,807 | 256 | 1 | 5,168,215 | 5,179,352 | 11,137 | 23 | 24 |
| 332,192,807 | 256 | word | 5,147,857 | 5,169,141 | 21,284 | 87 | 88 |
| 337,223,773 | 16 | 1 | 84,208,800 | 84,257,358 | 48,557 | 27 | 28 |
| 337,223,773 | 16 | word | 84,129,898 | 84,217,875 | 87,976 | 91 | 92 |
| 337,223,773 | 256 | 1 | 5,246,656 | 5,257,877 | 11,221 | 23 | 24 |
| 337,223,773 | 256 | word | 5,226,144 | 5,247,589 | 21,445 | 87 | 88 |

A common forward recurrence of order \(d\) makes the window columns
linear combinations of \(d\) columns by successive shifts. Over the
rationals this gives rank at most \(d\). Over \(\mathbb Z/M\), a
monic recurrence implies at most \(M^d\) possible outputs. The same
conclusions hold whenever the window matrix factors through \(d\)
coordinates in the respective ring. On a prime input, extension of
the base field preserves the rank of a matrix of base-field entries.
A polynomial of degree below \(d\) sampled at successive integers
satisfies the \(d\)-th finite-difference recurrence. A constant affine
term can be included by adding a state coordinate.

These statements concern the coefficient sequences. A nonlinear rule
or a change of representation can give sequences of high rank. The
bound by itself gives no running-time lower bound for unrestricted
field arithmetic.

## Proof

Take integers \(1\le d\le m<p,\ s_H\ge1,\ H=2^{s_H}\). It suffices
to check
\[
 (m+1)A\le2^b,\qquad 2(m+1)A+1<2^c,\qquad
 s_H(m+1-d)\ge cd,\qquad n(m+s_H+b)+2\le p. \tag{1}
\]
For fixed \(n\), choosing \(m\) just below \(p/n\) with a margin of
order \(\sqrt{p\log(Ap)}\) gives exclusions
\(d=p/n-O(\sqrt{p\log(Ap)})\) when \(\log(Ap)=o(p)\).
The displayed numerical bounds use only integer inequalities.

### A small annihilating polynomial

Consider the images under \(W\) of all vectors with entries in
\(\{0,\ldots,H\}\). Every output coordinate belongs to an integer
interval of length \(R=2(m+1)AH+1\) counting both endpoints.
If rational rank is at most \(d\), then \(d\) independent or
spanning rows determine the whole image, yielding at most \(R^d\)
different outputs.

The same count holds if the image subgroup modulo \(M\) has size at
most \(M^d\). Write \(B=m+s_H+b\). By (1),
\(R\le 2^B+1,\ B\ge3,\ R^4\le M\).
For a subgroup \(G\subseteq(\mathbb Z/M)^k\), reveal the coordinates
in order. After fixing a possible prefix, the next coordinate belongs
to a coset of a subgroup of order \(u\mid M\). This \(u\) depends
only on prefix length, since the fiber is a translate of the kernel
of projection onto the prefix. The product of the successive \(u\)
is \(|G|\).

Writing \(v=M/u\), at most \(\lceil R/v\rceil\) values lie in an
interval of length \(R\). This count is at most \(u^{\log_M R}\).
For \(v=1\) or \(v\ge R\) this is immediate. Otherwise \(v\ge3\)
because \(M\) is odd, and
\[
 \lceil R/v\rceil\le2R/v\le R/v^{\log_M R}
     =u^{\log_M R}
\]
by \(\log_M R\le1/4\) and \(3^{3/4}>2\). Multiplying gives at most
\(|G|^{\log_M R}\le R^d\) outputs in the box. Since \(R<M\), the
integer representatives are unique.

Now \(R<2^{s_H+c}\) and \((H+1)^{m+1}>R^d\) by (1). Subtract two
inputs with the same image. Their difference gives a nonzero
\(F(X)=\sum_{j=0}^m f_jX^j\), with \(|f_j|\le H\), for which
all coefficients in positions \(m,\ldots,p-1\) of both \(FU\)
and \(FV\) vanish **over the integers**.

### Removing a zero at the evaluation point

If \(F(2)=0\), write \(F=(X-2)J\) over the integers.
The coefficients of \(J\) still have absolute value at most \(H\),
since \(J_i=(J_{i-1}-f_i)/2\) starting from \(J_{-1}=0\).
Writing \(G_i=[X^i]JU\) gives \(G_{i-1}=2G_i\) for \(m\le i<p\).
Thus
\[
 G_{m-1}=2^{p-m}G_{p-1},\qquad |G_{m-1}|\le mAH<2^{p-m}.
\]
Both ends and the intervening coefficients vanish. The same applies
to \(JV\). Replace \(F\) by \(J\), decrease \(m\) by one, and repeat.
The size bounds only improve. A nonzero constant annihilator would
force \(V=0\), already impossible. We obtain \(0<|F(2)|<M\).

### Folding the boundary and bounding the trace

Fold \(FU\) and \(FV\) modulo \(X^p-1\), then evaluate at 2 to obtain
integers \(P,Q\). This preserves the values modulo \(M\).
Only positions \(0,\ldots,m-1\) remain. At each position the low
and wrapped contributions use disjoint indices of \(F\), so each
coefficient has magnitude at most \((m+1)AH\). Thus
\[
 \max(|P|,|Q|)<(m+1)AH\,2^m\le 2^B .
\]
Since \(V(2)\) is a unit and \(0<|F(2)|<M\), we have \(Q\ne0\bmod M\).
The relation \(P\equiv yQ\bmod M\) suffices for
\(M\mid Q^n C_n(P/Q)\), even if \(F(2)\) is a zero divisor.

The homogeneous value is a nonzero integer. Indeed \(C_n\) is monic,
reduces to \(Y^n\bmod2\), and has constant term 2 for \(n\ge4\)
a power of 2, so is irreducible by Eisenstein. For \(|x|\le2\),
\(C_n(2\cos t)=2\cos(nt)\) gives \(|C_n(x)|\le2\). For
\(|x|>2\) write \(|x|=z+z^{-1}\), \(z>1\). Then
\(|C_n(x)|=z^n+z^{-n}\le |x|^n\). Consequently
\[
 0<|Q^n C_n(P/Q)|\le 2\max(|P|,|Q|)^n
 < 2^{nB+1}\le 2^{p-1}<M,
\]
contradicting divisibility. This closes both rank arguments.

## Prime and composite controls

The [standard-library script](grid_census_rootrank.py) checks (1)
for the eight table entries without constructing a large candidate.
For the small controls it uses ordinary binary digits with denominators
\(1\) and \(1+2^{\lfloor p/3\rfloor}\), checking invertibility explicitly.

* Lucas–Lehmer verifies primality at \(p=31,61,127,521,1279\).
  The script checks all four quartic roots at each prime, and all
  64 roots for order 256 at each of the last two primes. It generates
  them by iterating \(x\mapsto x^3-3x\) from a Lucas–Lehmer trace,
  verifies distinctness and the required polynomial, and confirms
  both quartic branches by ordinary modular exponentiation.
* The composite moduli at \(p=23,37,47,59\) have respectively
  16, 16, 64 and 16 quartic roots. The script verifies their supplied
  factorizations by trial division, combines all local roots by the
  Chinese remainder theorem and checks each resulting trace.
  The factor 23 of \(2^{11}-1\) admits no quartic root.
* Across 296 prime-modulus representations and 224 composite-modulus
  representations, binary elimination found an odd \((d+1)\)-minor
  of the window matrix. The script checks
  \((d+1)^{d+1}<M^2\), so Hadamard bounds this determinant below
  \(M\) in absolute value. The corresponding square submatrix has
  integer column lattice of index less than \(M\), hence image modulo
  \(M\) of size greater than \(M^d\). This verifies both conclusions
  independently of the small-annihilator proof.
