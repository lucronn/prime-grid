# Nonbinary strides of the Mersenne binomial sum

For a prime \(M=2^p-1\) at \(p=337223773\), every stride coprime to p leaves at least **18,365** terms in the minimal linear recurrence for any [bin](principal_phase_table.md) at the target index. This includes every divisor of \(r=(M-1)/p\). The order can shrink by at most \(18,362.31\times\) in this family. A stride divisible by p would have to exceed \(6.25\times10^{21}\) to shrink the order by \(110,000\times\). These are conditional bounds on recurrence order. Large strides can be represented compactly, and these bounds do not estimate the cost of constructing a recurrence or evaluating just one index.

[Replay](principal_phase_stride.py) · [Binary strides over prime and composite parents](principal_phase_rank.md)

## No cancellation at the target offset

Take \(p\ge5\) prime and assume M prime throughout. Put \(H=\langle2\rangle\) in \(\mathbb F_M^\times\), \(B=\pm H\), \(x_d=1-2^d\) for \(1\le d<p\). For stride \(S\ge1\) and \(b=r\bmod S\), Fourier inversion gives
\[
 p c_\ell(Sn+b)=\sum_{d=1}^{p-1}2^{-\ell d}x_d^b(x_d^S)^n,\qquad n\ge1.
\]
If \(x_d^S=x_e^S\), then \((x_d/x_e)^b=(x_d/x_e)^r\in H\), since its p-th power is 1. Thus the weights within a group of equal bases differ by powers of two. A nonempty sum of fewer than p powers of two cannot vanish modulo M. Merge duplicate bits by carrying, cyclically at bit p. Each merge reduces the count by one, leaving a nonempty proper subset of the p bits, with sum strictly between 0 and M.

It follows that the exact order L is the number of distinct \(x_d^S\), for every bin. The Vandermonde matrix on distinct nonzero bases is invertible on any L consecutive indices, forcing an annihilating polynomial to vanish on each base. Their linear factors suffice.

## A difference bound for strides coprime to p

Write \(x_d^r=2^{E_d}\). Since \(x_{p-d}=-2^{-d}x_d\) and r is even,
\[
 E_d-E_{p-d}=dr\bmod p.
\]
If \(p\nmid r\), every nonzero difference occurs. The support size m of the phase table therefore satisfies \(m(m-1)\ge p-1\). If \(p\nmid S\), then \(\gcd(S,M-1)\mid r\), so equality of two S-th powers implies equality of their r-th powers. Hence \(L\ge m\), with equality at \(S=r\).

| p | r modulo p | Minimum L from differences | Maximum \((p-1)/L\), rounded up |
| ---: | ---: | ---: | ---: |
| 332,268,407 | 50,899,308 | 18,229 | 18,227.47 |
| 337,223,773 | 241,955,589 | 18,365 | 18,362.31 |

Only p and \(2^p\bmod p^2\) are needed to check the nonzero residues. The primality of M at either target is an assumption for these results.

## Distinct ratios from binary runs

Let \(h=(p-1)/2\) and \(A_d=2^d-1\). The classes \(A_d B\) for \(1\le d\le h\) form a multiplicative Sidon set. That is, the products of unordered pairs, allowing repetition, all have distinct classes modulo B.

Multiplication by two rotates a p-bit word modulo M, and negation complements it. For \(1\le d\le e\le h\), the ordinary product \(A_d A_e\) fits in p bits and has exactly e ones. For \(d=1\) it is a single run. For \(d=e>1\) it has two runs, at bit 0 and bits \(d+1,\ldots,2d-1\). For \(1<d<e\) its set bits are
\[
 \{0\}\ \cup\ [d,e-1]\ \cup\ [e+1,e+d-1].
\]
Complementation would give more than h ones. Thus equivalent products have the same e and agree up to rotation. The number of runs identifies the first two cases. In the three-run case, one-run lengths are \(1,e-d,d-1\) and zero-run lengths are \(d-1,1,p-d-e\). The sum of squared zero-run lengths minus the sum of squared one-run lengths is \((p-2e)(p-2d)\), which determines d.

Cross multiplication gives distinct ordered off-diagonal ratios of the h classes. Moreover, **all** ordered off-diagonal ratios for \(1\le d,e<p\) are distinct modulo sign alone. Indeed \(A_{p-d}=-2^{-d}A_d\). For distinct representatives \(d,e\le h\), the four lifts of the ratio differ modulo sign by powers of two with exponents \(0,-d,e,e-d\), all distinct modulo p. For equal representatives the off-diagonal ratios are \(-2^{\pm d}\), distinct modulo sign and lying in B, unlike ratios of different representatives.

## How many bases can merge?

Let \(K=\{z:z^S=1\}\) and
\[
 t=\frac{\gcd(S,M-1)}{\gcd(S,2p)}=|KB/B|.
\]
For \(p\nmid S\), the image of K modulo sign also has size t. Of the \(n=p-1\) bases, at most \(t-1\) ordered pairs of different indices can collide by the full distinct-ratio property. Here put \(D=L\).

For \(p\mid S\), take \(n=h\) representatives and let D count the occupied cosets modulo KB. Within one coset the S-th powers agree for even S and agree up to sign for odd S. Conversely such agreement puts the ratio in KB, since an odd power can absorb a minus sign. Each representative contributes its partner \(p-d\), whose S-th power is \((-1)^S x_d^S\). Thus \(L=D\) for even S and \(L=2D\) for odd S. The Sidon property modulo B bounds the ordered collisions among representatives by \(t-1\) again. In particular \(S=p\) preserves order \(p-1\) and \(S=2p\) gives exactly h.

In both cases, for class sizes \(u_i\),
\[
 \sum_i u_i(u_i-1)\le t-1,\qquad
 D\ge\max\left(n-\frac{t-1}2,\frac{n^2}{n+t-1}\right).
\]
The first bound counts at least two ordered collisions per lost class. The second follows by Cauchy–Schwarz. For a specified D the least possible count comes from sizes differing by at most one. With \(n=aD+j,\ 0\le j<D\), that minimum is \(Da(a-1)+2ja\).

At \(p=337223773\), a \(110,000\times\) reduction requires \(L\le3065\). For even multiples of p, taking \(D=3065\) requires \(t\ge9,275,514,292,125\) and \(S\ge2pt\). For odd multiples of p, taking \(D=1532\) requires \(t\ge18,557,251,819,269\) and \(S\ge pt\). Either would need a stride of at least 73 bits.

## Independent checks

The replay confirmed the distinct ratios and the difference bound for all ten prime M with \(5\le p\le127\). It checked 402 choices of p and S, including every divisor of \(M-1\) for the six exponents through 31. On those six inputs, direct polynomial powering of \(1-X\) modulo \(X^p-1\) followed by Hankel elimination verified all 1,098 predicted ranks in three bins. The run used 0.33 user CPU seconds and 29.8 MB peak resident memory. Run from this directory with assertions enabled, Python 3.12 and python-flint 0.9.0.
