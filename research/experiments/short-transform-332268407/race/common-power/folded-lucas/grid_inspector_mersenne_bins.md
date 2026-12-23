# A deterministic Mersenne test from a shared binary series

For odd \(p\ge3\) let \(M=2^p-1\). For each nontrivial unordered
divisor pair choose \(d=1\bmod8,\ e=-1\bmod8\). Let \(b_j(p)\)
be the parity of the number with
\(j=\nu_2(d-1)=\nu_2(e+1)\). Define over \(\mathbf F_2\)
\[
 \Delta(q)=\sum_{u>0,\ u\ {\rm odd}}q^{u^2},\qquad
 H_j(q)=\sum_{k\in\mathbf Z}q^{2^j k^2-k}.
\]
Then for \(3\le j\le\lfloor p/3\rfloor\),
\[
 \boxed{b_j(p)=[q^{2^{p-j-2}}]\frac{\Delta(q)^{2^{j-2}}}{H_j(q)}.}
\]
**M is prime exactly when every one of these bits is zero.**
The proof includes non-squarefree M. An independent implementation
checked the criterion through \(p=41\). The series calculation below
recovers the full decision through \(p=23\) without using any
divisors of the candidates as inputs.

[Replay](grid_inspector_mersenne_bins.py) · [Pair proof and sharper cutoffs](grid_inspector_mersenne_cutoff.md) · [Single screening bit](grid_inspector_mersenne_total.md) · [Polynomial construction](grid_inspector_mersenne_modular.md)

## What needs to be evaluated

All prime divisors of M admit two as a square, so all divisors are
\(\pm1\bmod8\). For any nontrivial pair, reduction modulo \(2^p\)
gives equal depths since both are below p. In fact
\[
                      \nu_2(d+e)=j+1 .
\]
Writing \(d=1+2^ja,\ e=2^jb-1\) with a and b positive odd gives
\(p>2j\) and \(a=b\bmod 2^j\). Hence \(a+b=2\bmod4\), proving
the claim. The pair with d equal to one instead has
\(\nu_2(d+e)=p\).

The [cutoff proof](grid_inspector_mersenne_cutoff.md) shows that
all nontrivial depths are at most \(p/3\). If
\(C=\tau(M)/2\) is even, the total number of nontrivial pairs is odd.
Otherwise \(M=r s^2\) with a unique prime r to an odd exponent,
one modulo four. Choose the member with even r valuation from each
pair. On these representatives \(a\mapsto s^2/a\) preserves the
depth of s on the entire bin containing s. Its only fixed point is s.
Thus a composite with C odd has a nonzero bin as well.

For prime \(p>11\) all nontrivial depths satisfy
\(15j\le4p-1\). An alternative first evaluates C modulo two as
one coefficient of a product of three fixed series. A zero rejects M.
For a one it suffices to read bins through \(\lfloor(2p+3)/11\rfloor\).
At \(p=332{,}192{,}831\) the latter bound is 60,398,696.
A search could also confirm survivors with the usual Lucas–Lehmer
test after just the first bit, provided the bit becomes cheap.

## A formula for the whole trace

Let \(T=2^j,\ j\ge2\). Write \(P_j\) for the polynomial in the
[theta trace calculation](grid_inspector_mersenne_modular.md). It
has an elementary interpretation on **all** indices, including
those outside the Mersenne progression,
\[
 P_j(\Delta(q))=
 \sum_{m>0,\ m\ {\rm odd}}\ \sum_{0<v<Tm,\ v\ {\rm odd}}
                        q^{T^2m^2-v^2}.
\]
Indeed, unordered positive odd pairs with \(\nu_2(d+e)=j+1\)
have center \(Tm\) and positive half-difference v as above.
They are unequal because their center is even.

To identify the series, use one odd \(r\) with \(0<r<T\) and
orient the pairs by
\[
 d=T(2a+1)+r,\qquad e=T(2b+1)-r,\qquad a,b\ge0.
\]
There is a unique such orientation and r for each pair, since
their residues modulo \(2T\) sum to zero and lie on opposite
sides of T. Apply the differentiated Kronecker identity in the
[total calculation](grid_inspector_mersenne_total.md) with
\(Q=q^{2T},\ w=q^{T-r},\ x=q^{T+r}\). Its two quadrants yield
weight \(a+b+1\) on the exponent
\[
    \frac{de+r^2}{2T}=2Tab+(T-r)a+(T+r)b+T/2.
\]
This exponent is even exactly when \(a+b\) is even, which is
also exactly when \(\nu_2(d+e)=j+1\). The derivative therefore
retains just the desired pairs modulo two. On the product side
the series is
\[
 q^{T/2}\frac{E(q^{2T})^6}
 {(\sum_{k\in\mathbf Z}q^{Tk^2-rk})^2},
 \qquad E(q)=\prod_{n\ge1}(1+q^n).
\]
Halve all exponents, replace q by \(q^{4T}\), and multiply by
\(q^{-r^2}\). By \(\Delta(q)=q E(q^8)^3\) this gives
\[
       R_{j,r}=\frac{\Delta(q)^{T^2}}
        {\sum_{u>0,\ u=\pm r\bmod 2T}q^{u^2}} .
\]
Summing r is precisely the polynomial trace. At \(M=2^p-1\)
with \(p\ge j+2\), only \(r=1\) can contribute, since
\(r^2=1\bmod4T\) in the given range requires \(r=1\).
Undoing the index change gives the boxed quotient formula.

## Sharing one inverse across all exponents and levels

Let Q now denote the compositional inverse of \(\Delta\), and put
\[
 \psi(x)=\sum_{i\ge0}x^{i(i+1)/2},\qquad
 Q(x)=x B(x)^8,\qquad B(x)=1/\psi(xB(x)^8).
\]
This follows by writing \(\Delta(q)=q\psi(q)^8\).
Thus B is the reciprocal of the earlier [inverse-theta unit](proth_diffusion_ghost.md).
Let \(U(\sum a_i x^i)=\sum a_{2i} x^i\). Substitution of
\(\Delta\) commutes with U because odd powers of \(\Delta\)
have only odd exponents and even powers are Frobenius squares.
For the support of \(P_j\) put
\(D_j(x)=\sum_{k\in\operatorname{supp}P_j}x^{(k+1)/8}\).
The exponents are integral since the trace is supported on
\(7\bmod8\) and \(\Delta\) has order one. Then
\[
 U^p(qP_j(\Delta(q)))=
      \big(U^{p-3}(B D_j)\big)(\Delta(q)).
\]
In particular at the linear term we have the exact lookup
\[
 [q^{2^p-1}]P_j(\Delta(q))
   =\bigoplus_{k\in\operatorname{supp}P_j}
                     B_{2^{p-3}-(k+1)/8}.
\]
Negative subscripts give zero. For example the third bin uses
only the two entries at distances two and three below \(2^{p-3}\).
For a general multiplier h, substituting \(\Delta\) in the section
through h gives the bit at \(h2^p-1\). The replay tests that larger
set of queries too.

To form B modulo \(x^N\), first compute it recursively at length
\(\lceil(N-1)/8\rceil\), which determines \(W=xB^8\bmod x^N\).
Evaluate the triangular series at W by splitting any support F
into even and odd parts \(F_0,F_1\), with exponents halved after
removing the low digit. Use
\[
      F(W)=F_0(W)^2+W F_1(W)^2 .
\]
The two recursive calls use precisions \(\lceil N/2\rceil\)
and \(\lfloor N/2\rfloor\). Invert the result as a power series.
This shares work between all powers of W with common low digits.
It still writes a table of length N.

## Checks and timing

* The direct differences of squares and the trace agree at all
  65,536 indices in each of six levels \(j=2,\ldots,7\).
  The six populations are 3,617, 3,613, 2,579, 1,531, 795 and 400.
* The binary table agreed with separate powering for all lengths
  1 through 256 and the three benchmark lengths through 65,536.
  The inverse lookup with the final substitution matched 8,001
  dilated queries, including 1,543 ones, by independent pair loops.
* At odd exponents 3 through 23 the nontrivial odd bins were
  \((p,j)=(9,3),(11,3),(15,5),(21,7),(23,4)\).
  Both deterministic variants agreed with FLINT primality and the
  separate total count agreed with the XOR including the trivial pair.

One low-priority single-thread M4 CPU replay gave the following times.
The direct calculation sums the triangular powers independently.

| Table length | Binary composition, ms | Direct composition, ms |
|---:|---:|---:|
| 4,096 | 0.742 | 6.779 |
| 16,384 | 2.843 | 63.030 |
| 65,536 | 12.007 | 530.073 |
| 262,144 | 57.517 | |
| 1,048,576 | 382.138 | |

The 44.1× improvement at 65,536 entries applies to filling this table.
At the first eligible prime exponent the direct lookup table needs
\(2^{332192828}\) entries. Even one packed bit per entry rules out
building it. A direct computation of the selected coefficients is
still needed. The [section bounds](grid_inspector_mersenne_sections.md)
rule out a fixed-dimensional linear update for arbitrary indices.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_inspector_mersenne_bins.py
~~~
