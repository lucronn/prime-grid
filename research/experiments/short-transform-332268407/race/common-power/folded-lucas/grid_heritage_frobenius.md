# Frobenius predictions when the base has only seven factors of two

On the [159-bit-base grid](grid_heritage_transform.md) the long
base-three power can lose **22 squares**. Base two can lose **23**.
The shortened tests certified all 40 FLINT primes in 1,024 reduced
labels and rejected the 984 composites. The earlier integrated test
certified 39 at base three and 37 at base two. Both seeds can still
be inconclusive. The large grid has no measured prime yield here.

A shortcut that uses only the aggregate Frobenius symbols gives
**zero rejections** on every label. The proof covers all prime
divisors of B, the root shifts \(1-B^a\), and a large subfield of
other seeds. On 17 composites all 349 tested aggregate predictions
held, while 345 actual powers differed from the residues prescribed
by the corresponding aggregate symbols. [Offline replay](grid_heritage_frobenius.py)

## Predictions at a prime

Use \(m=2^r,\ D=m/2,\ N=1+B^D,\ E=(N-1)/m\). The results below
hold for even \(r\ge4,\ h=\nu_2(B)\ge3,\ r+2\le4h\).
The actual parameters are \(r=22,\ B=Wt^2,\ h=7+2\nu_2(t)\),
\(W=273992304024574539740328983693440\).

* Every rational prime p dividing B has \(p^E=1\bmod N\).
  Also \(2^{E/2}=1\bmod N\).
* Put \(c=(3^{m/4}-1)/m\bmod m\). Then \(3^E=B^\ell\bmod N\),
  where \(\ell\) is 0, \(D-c\) or \(-c\) as B is 0, 1 or
  \(-1\bmod3\). The actual grid has \(c=309821\) and \(W=1\bmod3\),
  so the target is **1** if three divides t and **\(B^{1787331}\)**
  otherwise. Both are single digits in the candidate radix.
* For \(0<a<m\), the exact order of \((1-B^a)^E\) is
  \[
       2^{\max(0,\ r+2-h\,2^{\nu_2(a)})}.
  \]
  At an odd t the orders are respectively \(2^{17},2^{10},1\)
  for a odd, twice an odd number, or divisible by four.
  In particular the many shifts in the first group all give the
  same predicted order.

The [earlier symbol argument](grid_affine_word_paircode_root.md)
required \(h\ge r+2\) to take a local mth root directly.
The [earlier base-three orientation](grid_affine_word_twist_proof.md)
also used this high divisibility condition. Here it is enough to
evaluate the dyadic symbol on the relevant subfields.

## Why the aggregate always passes

Let \(\zeta\) have order m, \(K_r=\mathbb Q(\zeta)\) and
\(\pi=1-B\zeta^{-1}\). Its norm is N, and reduction modulo \(\pi\)
sends \(\zeta\) to B in \(\mathbb Z/N\). Every prime \(q\mid N\)
sees B of order m. It splits completely in \(K_r\), and just one
prime above q divides \(\pi\), with multiplicity \(\nu_q(N)\).
For a unit u at these places, define
\[
 u(B)^{(q-1)/m}=B^{j_q(u)}\bmod q,\qquad
 J(u)=\sum_{q\mid N}\nu_q(N)j_q(u)\bmod m .
\]
At a prime N, \(\zeta^{J(u)}\) reduces to \(u(B)^E\).
On any label it is the product of the symbols at all primes over N.
Each of the predictions above is an identity for this product,
with the base-two half power interpreted by taking \(u=\sqrt2\).

First let u have all nonzero finite valuations over the primes of B.
This includes every \(1-\zeta^a\) because its norm is a power of two.
At odd primes over B, \(\pi\) has an mth root by Hensel's lemma.
Every other place outside N and two contributes trivially to the
Hilbert product formula. Consequently the order of \(\zeta^{J(u)}\)
equals the order of the dyadic symbol
\(\chi_u(\pi)=(u,\pi)_m\) at the unique place over two.
We use bimultiplicativity, equivariance, restriction to a smaller
root order and the norm projection formula for Hilbert symbols.
[Milne, Class Field Theory, VIII §§5.7–5.11](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=247)

### Trivial symbols from lower subfields

Write \(\mathcal O\) for the dyadic integers of \(K_r\), with
valuation normalized by \(v(2)=1\). Log and exp are inverse on
\(1+4\mathcal O\) and \(4\mathcal O\). Expand
\[
          \log\pi=-\sum_{j\ge1} (B^j/(4j))\,4\zeta^{-j}.
\]
The coefficient of \(4\zeta^{-j}\) lies in \(\mathbb Z_2\) with
valuation \(hj-2-\nu_2(j)\). By continuity we may evaluate the
character separately on the exponential of each term and use the
coefficient modulo m as its exponent.

Suppose \(u\in K_{r-2}=\mathbb Q(\zeta^4)\). For \(4\nmid j\),
choose \(b=1+2^{r-1-\nu_2(j)}\). The automorphism
\(\sigma_b:\zeta\mapsto\zeta^b\) fixes u and sends
\(x=\exp(4\zeta^{-j})\) to its inverse. Equivariance gives
\(\chi_u(x)^{b+1}=1\). Since \(\nu_2(b+1)=1\), the even
coefficient in the logarithm kills this value. For \(4\mid j\)
the coefficient valuation is at least \(4h-4\). At \(r=4h-2\)
one needs two additional bits. Since \(\sigma_{1+2^{r-2}}\)
fixes u and x, the order divides \(2^{r-2}\), which suffices
throughout \(r+2\le4h\). Thus \(\chi_u(\pi)=1\).

For \(u\in K_{r-1}\) and \(2h\ge r+2\) the same argument works
with odd j as above and even j fixed by \(\sigma_{1+2^{r-1}}\).
The coefficient valuation for even j is at least \(2h-3\ge r-1\).
These arguments include all rational seeds and
\(\sqrt2=\zeta^{m/8}+\zeta^{-m/8}\) (use the second argument at
\(r=4\)). They account for every shift with \(4\mid a\).

### Exact orders at the two remaining levels

For odd a let \(u=1-\zeta^a\), a dyadic uniformizer. If
\(h\ge r+2\), \(\pi\) is a local mth power by the logarithm.
Otherwise set \(w=\exp(\log(\pi)/2^{h-2})\). We have
\[
      w=1+4v,\qquad v\equiv-(B/2^h)\zeta^{-1}\pmod {2\mathcal O}.
\]
The residue field is \(\mathbb F_2\), and v reduces to one.
Thus \(X^2+X-v\) defines the unramified quadratic extension.
It adjoins \(\sqrt w\), so \((u,w)_2=-1\) since a uniformizer
is not a norm from that extension. It follows that
\((u,\pi)_{2^{h-1}}=-1\), giving exact order \(2^{r-h+2}\)
at level m. This argument works for odd r as well.

For \(a=2a'\) with \(a'\) odd, \(u\in K_{r-1}\). The case
\(2h\ge r+2\) was settled above. Otherwise \(2h\le r\) by parity.
The square of \((u,\pi)_m\) equals the symbol of order \(m/2\)
over \(K_{r-1}\) with second argument
\(\mathrm{Norm}_{K_r/K_{r-1}}(\pi)=1-B^2\zeta^{-2}\).
Apply the odd-index case with parameters \(r-1,2h\).
The resulting order \(2^{r-2h+1}\) is nontrivial, so the original
has order \(2^{r-2h+2}\).

### The two Frobenius orbits over three

If \(3\mid B\) the rational-seed argument applies. Otherwise write
\(\epsilon=\pm1\) for \(B\bmod3\). The dyadic character remains
trivial. At three, the order of 3 modulo m is \(m/4\), since
\(\nu_2(3^{2^j}-1)=j+2\) for \(j\ge1\). The two Frobenius orbits
of primitive mth roots are represented by \(\xi,\xi^{-1}\)
because \(-1\) is outside the subgroup generated by 3 modulo eight.
The tame product at three, transported to the first embedding,
gives the aggregate symbol over N as
\[
 \left(\frac{1-\epsilon\xi^{-1}}{1-\epsilon\xi}\right)^c
       =(-\epsilon\xi^{-1})^c .
\]
Here c is odd. This yields the stated exponent \(\ell\) and can be
evaluated by reducing \(3^{m/4}\) modulo \(m^2\). The argument used
the complete product over N, so knowing this reciprocal result
cannot reveal which individual labels are prime.

## Keeping an exact proof after the shortened power

Use \(g=3,\ s=r,\ \ell\) as above, or \(g=2,\ s=r+1,\ \ell=0\).
Compute
\[
 Y=g^{B^{D-2}/2^s},\qquad Y^{B^2}=B^\ell\bmod N.
\]
A failed equality proves compositeness. For each \(a=p^e\parallel B\)
meaning a primary factor, put \(X_a=Y^{B^2/a^2}\). For odd a mark p
if \(X_a\ne B^{\ell(a^2)^{-1}\bmod m}\). At two mark if
\(X_a\ne1\). Require the product of all marked differences to be a
unit modulo N, and let M be the product of the marked a. All target
monomials can use the negacyclic radix and the
[existing product tree](grid_heritage_adaptive.md).

At a prime divisor q of N, \(X_a^{a^2}=B^\ell\) has order dividing
m. For odd a the compared monomial is the unique solution among
mth roots of unity. Thus a marked difference forces p into the order
of \(X_a\) modulo q. At two the order of \(X_a\) is a power of
two, so the same conclusion holds. Therefore
\(M^{D-2}\mid 2^s(q-1)\). Requiring \(M^2\ge2B\) suffices at
prize size because \(2^{D-2}\ge2^{2s}B^2\), forcing \(q>\sqrt N\).
The reduced replay checks the actual size bound when needed.

At \(t=41974810\) the base-three chain drops from 332,192,492
binary steps to 332,192,470. The terminal differences and gcd
remain. The 23-square saving at base two is against that same
unshortened exponent length. No prize-size powers ran here.

## Reduced checks

The panel took \(B=2^h u\) with every positive odd \(u<256\)
and \((r,h)=(4,3),(4,4),(4,7),(6,3),(6,5),(6,7),(8,3),(8,7)\).
FLINT verified all 40 prime inputs independently. The 101 rational
prime-factor checks and 1,464 shift-order checks all agreed.
On 18 primes, dividing the base-two exponent by another two
would have failed. Compared with the original projection, the new
test recovered three missed certificates at base two and one at
three. The original misses all lacked the mark at two.

The aggregate replay used every multiple of eight through 128
with \(r=4\), and \(B=8,r=6\), all composite. It checked the
factorization of each input and computed the local symbols directly
at every prime factor. Of the 349 products, 172 were nontrivial.
All had their predicted value or order.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_frobenius.py
~~~
