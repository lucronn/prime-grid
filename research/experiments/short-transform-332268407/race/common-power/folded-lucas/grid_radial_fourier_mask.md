# How many additive twists can isolate the Eisenstein coefficients?

For the [24-character detector](grid_radial_eisenstein.md), a coefficientwise
mask retaining any one of the **9,975,704 survivors** requires at least
\(2^{487}\) additive frequencies, even granting arbitrary functions of
the original screen, the extended screen, the shared step residues
and the first 107,159 base-r digits. This holds separately for every
assigned character. An alternative bound charges frequencies with
multiplicity for Hasse derivatives of unrestricted order.

The restriction is on isolating coefficients individually before
combination. Cancellation between different indices or between
several forms, direct nonlinear readouts of the coefficients and
compressed evaluations of large spectra remain open.
[Bounds and finite checks](grid_radial_fourier_mask.py)

## The projection model

Use the [saved walk](grid_radial_walk.md) and write
\[
 X=2^{332192810},\quad H=2^{332192854},\quad
 T=q\prod_{p\le262144}p <2^{111230079}.
\]
The product is over primes. The verified q has 110,852,886 bits
and the primorial has 377,193. At any survivor \(n_0\), let
\(c=n_0\bmod T\), \(\chi\) its assigned quadratic character, and
\(A(n)=\sum_{d\mid n}\chi(d)d\bmod r\) in the detector's field.
Every \(n=c+Tt\) has \(n=1\bmod r,\ \chi(n)=-1,\ \gcd(n,T)=1\).

Take any set S of at most 9,975,704 indices and any interval I of X
consecutive integers in \([X,H)\), with \(n_0\in S\cap I\). Require
\[
 m(n_0)\ne0,\qquad m(n)A(n)=0
        \quad(n\in I\setminus S,\ n=c\bmod T).                \tag{1}
\]
The mask can depend on the full draw, the index list and the chosen
interval. All other residue classes may be handled independently.

Replacing z by \(\alpha z\) in the series multiplies coefficient n by
\(\alpha^n\). A linear combination of these twists gives exponential
weights. Ordinary derivatives normalized by powers of z give polynomial
weights in n, constant on this class since \(r\mid T\). Normalized
Hasse derivatives of order j give \(\binom n j\) in characteristic r.
The following proof allows nonzero frequencies anywhere in
\(\overline{\mathbf F}_r\).

## Long runs where cancellation by A is unavailable

Let p be any of the first 487 primes above \(2^{18}\), ending at
267,941. Refine the class to \(n=c'\bmod TU\) through \(n_0\), for
any positive \(U\le 2^{512\cdot107159}\) coprime to both p and
\(n_0\). In this class take
only \(n=0\bmod p\). These are consecutive terms of one progression
of step \(pTU\), since \(p\nmid T\). Its length J in I satisfies
\[
 J\ge\left\lfloor\frac{X}{pTU}\right\rfloor
 \ge 2^{220962712-512\cdot107159}
 =2^{166097304}.
\]
All these n are composite. By the [local geometric sum](grid_radial_eisenstein.md#what-can-yield-a-false-hit),
each zero of A forces some divisor
\(1<d\le Y=\sqrt H,\ d=2jr\pm1,\ j\ge1\).
Every possible d is coprime to TU. For each d the fraction divisible
by d is at most
\(\gcd(p,d)/d+1/J\).

Use the odd primorial W through 65,536. We have
\(\varphi(W)/W<0.11\) and \(W<2^{94026}\). In either sign, the
condition \(\gcd(2jr\pm1,W)=1\) accepts exactly \(\varphi(W)\)
residue classes of j modulo W. Their harmonic sum through Y is at most
\[
 B=1+\log W+0.11(1+\log Y).
\]
Bound the first W indices by the full harmonic sum. Each later block
starting just above \(hW\) contributes at most \(\varphi(W)/(hW)\).
The same estimate works for \(j=j_0+pu,\ 1\le j_0\le p\), summing
\(1/u\) over positive u with the same coprimality condition.

Since \(d\ge2j(r-1)\), both signs together cost at most \(B/(r-1)\)
for the \(1/d\) terms. For the extra charge at \(p\mid d\), j lies
in one such progression per sign. The \(u=0\) term costs at most p
in the sum of \(p/j\), and the rest at most B. All endpoint terms
and target addresses together cost at most \((Y+9975704)/J<1/(r-1)\).
Thus the fraction of exceptions \(A(n)=0\) or \(n\in S\) is at most
\[
 \delta=\frac{2B+2^{19}+1}{r-1},\qquad
 2^{487}\delta<0.951.
\]
The replay uses \(\log2<0.7\) and the actual 512-bit r. If every
disjoint block of \(2^{487}\) terms contained an exception, the
exception fraction times \(2^{487}\) would be at least
\(1-2^{487}/J>0.951\). Hence there is a run of \(2^{487}\)
consecutive terms on this p-progression where (1) forces m to vanish.

## Frequencies and Hasse derivatives

First take \(U=r^b,\ 0\le b\le107159\). Allow an arbitrary function
of \(n\bmod TU\) multiplying each twist. On the class through
\(n_0\), write \(n=c'+TUv\) and combine equal frequencies, so
\(m(n)=\sum_{i=1}^s a_i\alpha_i^v\) with distinct nonzero
\(\alpha_i\) and nonzero \(a_i\). This includes Hasse orders below
\(r^b\), since \((1+x)^{r^b}=1+x^{r^b}\) makes their weights
periodic modulo \(r^b\).

If \(s<2^{487}\), for each of the 487 primes p the run just proved
gives at least s consecutive zeros on \(v=v_p+pj\).
Vandermonde inversion after grouping equal \(\alpha_i^p\) implies
that every i has a distinct partner with the same p-th power.
Starting at any frequency, either stay or move to a partner at
each successive prime. These \(2^{487}\) paths end at different
frequencies. At the first different choice the ratio acquires a
nontrivial p-th root of unity, and all later changes have orders
coprime to p. This contradicts the value of s.

For unrestricted finite Hasse orders use \(U=1\) and write
\[
 m(c+Tt)=\sum_i\alpha_i^t
       \sum_{j=0}^{d_i-1} b_{ij}\binom t j,\qquad
 b_{i,d_i-1}\ne0,\qquad D=\sum_i d_i.
\]
An order k in n gives order at most \(\lfloor k/r\rfloor\) in t,
by taking the coefficient of \(x^k\) in
\((1+x)^c(1+x^r)^{(T/r)t}\) and expanding in binomials of t.
This also covers merged frequencies and cancellations.

Let E shift t by one. The i-th component is annihilated by
\((E-\alpha_i)^{d_i}\), by the binomial difference identity.
Along the p-progression its annihilator becomes
\((E-\alpha_i^p)^{d_i}\), since \(x^p-\alpha_i^p\) is divisible by
\(x-\alpha_i\). The product recurrence has degree D and invertible
constant term. If \(D<2^{487}\), the run forces the restricted
sequence to vanish identically, both forwards and back to its start.
An unpaired component must then vanish separately by coprimality of
its annihilator with all the others. Its binomial weight has period
a power of r larger than its order. A p-step progression visits
every residue of this period, so the weight would vanish everywhere.
This contradicts independence of the binomial basis at
\(t=0,\ldots,d_i-1\). The same partner argument proves \(D\ge2^{487}\).

With completely free Hasse orders a count of distinct frequencies
alone can fail. The weight \(\binom{t}{t_{\max}}\) isolates the
last point on a finite interval ending at \(t_{\max}\).

## A period obstruction even with all twists in many fields

Use \(p=262147\). The replay verifies that the order of r modulo p is
\(262146=2\cdot3\cdot43691\), checking the three prime removals.
A twist in \(\mathbf F_{r^h}^{\times}\) has period dividing
\(r^h-1\). Thus if \(h+b\le107159\), even an arbitrary function of
all those twists, the residues modulo T and Hasse weights through
order \(r^b-1\) has period dividing \(TU\), where
\(U=r^b(r^h-1)\). It is coprime to p and below X. For a putative
prime \(n_0\) one has \(\gcd(n_0,U)=1\). The progression above
therefore has a point outside S with nonzero coefficient and
exactly the same mask value as \(n_0\), violating (1). A retained
index sharing a divisor with U is already composite by this gcd.

The same conclusion holds with **all extension degrees from one
through 592 simultaneously** and \(b\le529\). Take
\[
 U=r^b\prod_{j=1}^{592}\Phi_j(r)
\]
using the cyclotomic polynomials. Every \(r^h-1\) for this range
divides that product. Its factors are coprime to p by the order
check. Since \(\Phi_j(r)\le(r+1)^{\varphi(j)}\) by the complex
roots, \(r+1<2^{512}\) and
\(\sum_{j\le592}\varphi(j)=106630\), the same bound on U applies.

## Finite controls

* In \(\mathbf F_7\), all 63 nonempty subsets of six frequencies
  were tested at each of three Hasse widths 1, 3 and 9. Vanishing
  on one class modulo two and another modulo three required at least
  four frequencies each time. Three four-frequency supports attained
  the minimum. Another 54 checks used the indices \(5+21t\).
* With \(r=211,\ \ell=13,\ n=423+5486t\), all 4,096 coefficients
  were computed by local factorization. On the multiples of 3, 5
  and 7, the longest nonzero runs had lengths 736, 507 and 585.
  Each contained nonzero coefficients across all eleven residue
  classes of t modulo eleven. An eight-frequency product vanished
  exactly on the union of those three divisibility classes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_fourier_mask.py
~~~
