# What a cyclotomic character can read about long cycles

For \(D=2^s,\ s\ge3\), the parity of the number of cycles of
\(x\mapsto5x\bmod P\) with length divisible by D is
\[
 B(P)=\sum_{p^e\parallel P} e\,[p=1\bmod D]\,[ (5/p)=-1]\pmod2 .
\]
Here P is any product of [balanced labels](grid_parallel_sqgenerate.md).
For \(s=166096510\) the [cross exclusion](grid_parallel_sqcross.md)
makes this the parity of the marked binary prime labels. A single
selected branch in the cyclotomic tower gives the bit. Multiplying
the symbols on all branches instead gives the same value at every
single label. [One-thread replay](grid_parallel_sqchars.py)

For the parity formula, group residues by their additive order
\(d\mid P\). The component has \(\varphi(d)/\operatorname{ord}_d5\)
cycles. When d involves two distinct primes this is even by the lcm
of the local orders. At \(d=p^j\), it is odd exactly when five has the
full two-part in its order, equivalently \((5/p)=-1\). Lifting to
\(p^j\) preserves that two-part. Each prime gives e such components.

## Product, signed sum and one selected branch

Write \(K=\mathbf Q(i),\ F=\mathbf Q(\zeta_D),\ \zeta_D^{D/4}=i\),
and \(m=D/4=[F:K]\). A label \(1+I^2,\ I=6U^2\) supplies the
Gaussian ideal \((1+Ii)\) of that norm. At each prime p in the label
it chooses one prime ideal \(\mathfrak p\) above p, sending i to I
modulo p. The conjugate ideals are coprime since their sum contains
two and their norms are odd. Use the product of these ideals
\(\mathfrak a\) for a selection.

At each \(\mathfrak P\mid\mathfrak p\) put
\(\eta_{\mathfrak P}=(5/\mathfrak P)_D\), the D-th root of unity
reducing to \(5^{(p^f-1)/D}\), with \(f=\operatorname{ord}_D(p)\).
All p here are one modulo twelve. Then
\[
 \prod_{\mathfrak P\mid\mathfrak p}\eta_{\mathfrak P}
                  =(5/\mathfrak p)_4^{-1}.
\]
Indeed write \(G=1+4\mathbf Z/D\mathbf Z\) in the unit group.
After choosing one branch, the others give the powers indexed by
representatives g of \(G/\langle p\rangle\). Multiplying their
exponents uses
\[
 \sum_g g(1+p+\cdots+p^{f-1})
    \equiv\sum_{h\in G} h=m(2m-1)\equiv-m\bmod D.
\]
The product thus reduces to \(5^{-(p-1)/4}\). The [quartic reciprocity
calculation](grid_parallel_sqgenerate.md) gives \(-i\) for the
lower quartic symbol over each entire label, by multiplicativity
and \(I=-1\bmod5\). The complete upper product is always i.

In contrast, with multiplicities of the upper primes denoted by
\(e_{\mathfrak P}\),
\[
 B(P)=\frac1m\sum_{\mathfrak P\mid\mathfrak a}
   e_{\mathfrak P}\operatorname{Im}(\eta_{\mathfrak P}^{m})\pmod2 .
\]
When \(f>1\), f is even and the upper quartic symbol is the f-th
power of the lower one, hence real. When \(f=1\), all m copies agree
and have nonzero imaginary part exactly at a nonsquare.

An alternative uses a first coefficient over the binary field,
\[
 B(P)=[T]\prod_{\mathfrak P\mid\mathfrak a}
      \left(1+[\eta_{\mathfrak P}\in\{\zeta_D,\zeta_D^{-1}\}]T
      \right)^{e_{\mathfrak P}}.
\]
If \(f>1\) the defining residue of \(\eta\) lies in the prime field
and cannot have order D. At split primes it has order D exactly
for nonsquare five. In that case the m branches run once through
the primitive exponents congruent to one particular odd class
modulo four, containing exactly one of \(1,-1\bmod D\).
Locating that branch still requires local information.

There is a degree cost to dropping levels. At a fully split prime,
any local data pulled from \(\mathbf Q(\zeta_{2^t})\), \(2\le t<s\),
are repeated \(2^{s-t}\) times. A product of identical branch series
with constant term one therefore has no positive degree below
\(2^{s-t}\) in characteristic two. In particular a selector depending
only on \(\eta^2\) treats antipodal primitive roots alike and gives an
even count.

## Obstructions to using smaller fields

These bounds concern a universal local rule on primes \(p=1\bmod12\).
The desired local bit is the indicator of the **single element**
\((1,-1)\) in
\[
 H=\operatorname{Gal}(F(\sqrt5)/K)
   =G\times\{1,-1\},\qquad |H|=2^{s-1}.
\]
Requiring splitting in \(K(\zeta_3)\) preserves every image in H by
the independent cyclotomic conductors. In each finite common Galois
extension over K the Chebotarev theorem supplies degree-one primes
of K in every allowed conjugacy class. Prime ideals of higher residue
degree have density zero.

**Splitting types.** Suppose a finite list of fields over K, possibly
nonnormal, suffices to decide the bit from their splitting types.
Include \(K(\sqrt5)\) if that sign is supplied separately. In the
common Galois group fixing \(\zeta_3\), take the kernel of the
permutation actions on the fields' embeddings. This kernel maps
trivially to H. Otherwise multiply a lift of \((1,-1)\) by a kernel
element with nontrivial image. All the permutations are unchanged and
the required bit flips. Thus the joint permutation image surjects
onto the cyclic group G of order m. A lift of a generator has order
divisible by m. Since m is a power of two, a cycle in some field has
length at least m. **At least one degree is \(2^{s-2}\) or larger.**
This also allows arbitrary postprocessing of the splitting types.

**Complete quadratic symbols.** Even high-degree fields can lose the
sign. For fixed \(\beta\in F^\times\) the quadratic symbol of
\(\beta\) on the full extension of \(\mathfrak p\) equals that of
\(N_{F/K}\beta\) at \(\mathfrak p\), by residue-field norms. At the
primes over five the valuation of this norm is a multiple of m,
since five has order m modulo D. Thus every such quadratic extension
of K is unramified over five. Their finite compositum with F and
\(K(\zeta_3)\) remains unramified there, while \(K(\sqrt5)\) ramifies.
There are fully split primes with all these symbols positive for
both signs of \((5/p)\).

**Global products of ray characters.** On general oriented ideals,
any fixed list of such characters admits a collision. In the common
abelian class field enlarged to contain \(F(\sqrt5,\zeta_3)\), take
lifts x,y fixing \(\zeta_3\) of \((5,-1)\) and
\((5^{-1},1)\) in H. The first coordinate uses residues modulo D.
Choose distinct degree-one primes of K for x,y,xy. The product of
the first two ideals has the same character values as the third.
Its bit is zero and the third's is one.

On the actual binary side \(s=166096510\), the generators \(1+Ii\)
are all one modulo \(2^{s/2}\) and \(1-i\bmod5\). Thus every Gaussian
ray character of conductor dividing \(5\cdot2^{s/2}\) is constant
across those single labels. The general bounds above allow other
information about a restricted grid to matter.

## Linear character complexity

If a virtual character on H, allowing algebraic integer coefficients,
equals \(2^k\) times the desired bit modulo \(2^{k+1}\), every one of
the \(|H|\) Fourier coefficients is nonzero and \(k\ge s-1\). Indeed
the unnormalized sum against any character is \(2^k\) times a root
of unity plus a multiple of \(2^{k+1}\), of valuation exactly k at
two. Fourier inversion divides by \(|H|\) and the result must be
integral. The full character expansion of the indicator attains
this denominator.

On a nonabelian cover, suppose a normalized linear combination h of
characters of dimensions \(d_j\) reduces to the desired bit. Choose
lifts \(x_g\) of all \(g\in H\). The matrix \(h(x_gx_{g'})\) reduces
to a permutation matrix and hence has full rank. Each character
contributes rank at most \(d_j^2\) by expanding the trace of two
matrices. Thus \(\sum_j d_j^2\ge2^{s-1}\). The bound concerns
dimensions of linear representations.

## Controls

The replay explicitly constructed 36 residue fields and partitioned
the oriented embeddings into 172 Frobenius orbits. Of 22 split cases,
16 selected one branch. It checked all three formulas and verified
the multiplication-matrix ranks from 4 through 256. At height 33
the threshold was \(s=78\). All ten eligible labels agreed with
independent cycle counts and FLINT primality. The larger tower used
coset sums modulo p. To compute the high residue, reduce \(p^f\)
modulo \(D(p-1)\) before subtracting one and dividing by D.

| r | v | Complete product | Signed sum divided by m | Cycle parity |
|---:|---:|---|---:|---:|
| 2 | 31 | i | 0 | 0 |
| 4 | 27 | i | −1 | 1 |

Both pass the exponent gcd test and trial division through 32 million.
The calculation used reduced factorizations and supplies no new
prize-size decision.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqchars.py
~~~
