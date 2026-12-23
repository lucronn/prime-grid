# Generating a prime from two sets of cyclotomic norms

A blind search generated **172,559,269** at pixel **(8137, 11117)**.
Two short expressions gave the same integer by a gcd. Their roots
of orders 12, 31 and 37 proved it prime before the replay opened the
[viewer](<../../../../../../Explore Prime Grid.html>).
The proof also predicts which three of its four diagonal neighbors
must be composite. [Executable search and checks](grid_sphere_autonorm.py)

At 100 million digits there is a limit on combining roots this way.
Even with arbitrarily many norms as large as 664,384,000 bits, the
combined order stays **below the fourth root** in the construction
specified below. For 332,200,000-bit norms it stays below the eighth
root. The [quadratic split criterion](proth_eta_linear_norm.md) needs
more than the cube root for its size guarantee. This leaves a large
gap even if the norms and the matching expressions were supplied free.

## The search

Write \(z=\zeta_{12}=\exp(2\pi i/12)\). The field
\(K=\mathbb Q(z)=\mathbb Q(i,\zeta_3)\) combines Gaussian and
Eisenstein coordinates. For \(p=31,37\) draw 16,384 pairs A,B in
the basis \(1,z,z^2,z^3\). Each coefficient is in \([-16,15]\).
The replay takes successive 40-bit words from Python's Random with
seed \(972972+p\), split into five-bit digits starting at the low
end. Skip \(A=B\). Form
\[
 R_p(A,B)=\left|N_{K(\zeta_p)/\mathbb Q}(A-B\zeta_p)\right|
   =\frac{|N_{K/\mathbb Q}(A^p-B^p)|}{|N_{K/\mathbb Q}(A-B)|}.
\]
The second expression keeps all powers in degree four.

Multiply each list, take the gcd of the two products, and remove
every prime power supported on
\[
 4096\#\prod_{j=1}^{\lfloor110000000/L\rfloor}(1+Lj),
 \qquad L=12\cdot31\cdot37=13764 ,
\]
where \(4096\#\) is the product of primes through 4,096. Repeated
gcds with the square of the currently removed part suffice. This
filter cannot remove a prime above 110 million. A common prime
occurring just once in each unramified norm must be 1 modulo L.
The generator uses the interval boundary and L, with no target
pixel, prime or root as input.

The two products had 8,466,576 and 10,156,760 bits. Their gcd had
163,542 bits. The remaining integer q was 172,559,269. Exactly one
entry in each list met q. In fact the unfiltered gcd of these two
entries alone is q.

| p | Index from 0 | A coefficients | B coefficients | Norm bits |
|---:|---:|---|---|---:|
| 31 | 8,581 | −2, −9, 8, 5 | 6, −3, −6, 15 | 452 |
| 37 | 3,566 | −5, 8, 11, −4 | −11, 15, 13, −3 | 609 |

### Extracting the roots

Let \(F=\sum_{k=0}^{p-1} A^k B^{p-1-k}\), reduced modulo
\(\Phi_{12}(X)=X^4-X^2+1\). For \(W=1,X\) evaluate
\[
 D(W)=12\left.\frac{d}{dt}
   \operatorname{Res}_X(\Phi_{12},F+tW)\right|_{t=0}.
\]
The derivative uses the weights \((-25,48,-36,16,-3)\) at
\(t=0,\ldots,4\). Set \(u=D(X)/D(1)\) and
\(v=A(u)/B(u)\) modulo q. Over a field where exactly one of the
four conjugate factors vanishes, only the derivative on that
factor contributes. Its root is u. The actual proof checks the
returned values by modular arithmetic, so needs no prior primality
assumption.

| p | u | v |
|---:|---:|---:|
| 31 | 27,704,977 | 16,939,269 |
| 37 | 146,656,105 | 149,971,973 |

For each row \(u^{12}=v^p=1\bmod q\) and
\[
           \gcd(q,(u^6-1)(u^4-1)(v-1))=1.
\]
Thus every prime divisor of q is 1 modulo L. As \(q<L^2\), this
proves primality. Both individual conductors are below the cube
root, since \(444^3<q\). Each ratio takes four distinct values on
the four choices of u, so these ratios genuinely use the quartic
field. The search and certificate took 1.420 CPU seconds. Direct
primality testing of a 28-bit input is already cheap.

### The viewer pattern

The reflection is **(24629, 21649)**. On the stride 32,766
diagonal the neighbor at **172,526,503** is prime. The opposite
neighbor is divisible by 31. On stride 32,768 the neighbors
below and above q numerically are divisible by 31 and 3 respectively.
Every number \(1\bmod L\) has the same three exclusions.

For either stride s the forbidden steps j obey
\(j=-s^{-1}\bmod\ell\) at each odd prime \(\ell\mid L\) coprime
to s. The visualizer and FLINT agreed on every pixel of the two
unwrapped upper diagonals through q, and none of the excluded
positions was prime.

| Stride | Forbidden steps | Pixels | Excluded | Primes |
|---:|---|---:|---:|---:|
| 32,766 | 1 mod 31, 7 mod 37 | 16,384 | 957 | 2,583 |
| 32,768 | 1 mod 3, 30 mod 31, 8 mod 37 | 13,404 | 4,989 | 1,426 |

## How much order can these expressions supply?

Fix a prime \(q\ge10^{99999999}\). Allow any finite collection of
indices m coprime to q and algebraic integers \(\alpha\in
\mathbb Z[\zeta_m]\) with
\[
  q\mid |N_{\mathbb Q(\zeta_m)/\mathbb Q}(\alpha)|=R,\qquad
  0<R<2^B .
\]
Use either row of the table. For each prime \(p>X\) dividing m,
require a representation of \(\alpha\) as an integer Laurent
polynomial in \(\zeta_m\) whose exponents meet at most **two
residue classes modulo p**. There is no restriction for smaller
primes. Apart from a root of unity the restriction allows
\(A-B\zeta_p^j\), with arbitrary integral A and B built from all
the other roots. Thus the order-p witness can be an arbitrary
fraction in those roots, including nonunits in the number field.
The size cap includes all cofactors in the norm. A product of
several such generators in the same field can be handled by
selecting a factor whose norm carries q.

| B | X | Upper bound on \(\log_2\operatorname{lcm}(m)\) |
|---:|---:|---:|
| 332,200,000 | 25,560,000 | 40,277,860 |
| 664,384,000 | 51,110,000 | 77,349,690 |

This extends the scope of [variable linear bases](construction_variable.md)
to varying cyclotomic coefficient fields. The
[low-degree calculation](construction_low_degree.md) permits more
residue classes for some of its generators. The [octic field
calculation](grid_octic_units.md) has a sharper bound for its fixed
unit group. General expressions with more residue classes at a
large p and computations reduced only modulo a candidate are outside
the present result.

### First bound on the conductor

Since \(q^2>2^B\), the norm contains q just once. One prime ideal
over q occurs, of residue degree one. Thus the reduction of
\(\zeta_m\) has order m in \(\mathbb F_q\). For \(m>2\) its
conjugate gives another ideal absent from the factorization.

The [cyclotomic Frobenius bound](principal_norm.md) therefore
applies. For the first prime \(\ell\ge5\) absent from m,
\[
   \varphi(m)\log_2(\ell/2)<B(\ell+1).
\]
Indeed the difference
\(\alpha^\ell\sigma_\ell(\bar\alpha)-
\bar\alpha^\ell\sigma_\ell(\alpha)\) is divisible by \(\ell\).
Vanishing would make \(\alpha/\bar\alpha\) torsion by iteration,
contrary to the different ideals. Bound the norm of the difference
by \(2^{\varphi(m)}R^{\ell+1}\). As in that proof, the product
of \(p-1\) over primes from five through 31 already precludes
\(\ell=37\), and Bertrand's postulate extends this to larger
choices. Checking the remaining primes gives the two bounds
\(\varphi(m)\le2699784126,\ 5399438222\), respectively.

Consequently at most one \(p>X\) occurs, to exponent one. Set
\(m=pt,\ K=\mathbb Q(\zeta_t),\ d=\varphi(t)\le105\).
The two residue classes give \(\alpha=A-B\zeta_p^j\) up to a
root of unity, with \(p\nmid j\). A single term would have norm
a \((p-1)\)st power and is impossible. A and B are both units at
the chosen prime over q. If both vanished there, all \(p-1\)
extensions of that prime from K would divide \(\alpha\).

### A height bound independent of the coefficient field

Write \(a_\sigma=|\sigma A|,\ b_\sigma=|\sigma B|\) over the d
embeddings, \(M_\sigma=\max(a_\sigma,b_\sigma)\) and
\(H=\prod M_\sigma\). Then \(\Delta=A\bar A-B\bar B\ne0\).
Otherwise \(A=B\zeta_p^j\) at the chosen ideal implies
\(\bar A=\bar B\zeta_p^{-j}\) there too, forcing a second ideal
in the norm. Since conjugation commutes with each embedding, all
\(a_\sigma,b_\sigma\) are unequal in their respective pairs.

For each embedding the product over the other pth roots satisfies
\[
 \left|\frac{(\sigma A)^p-(\sigma B)^p}{\sigma A-\sigma B}\right|
 \ge \frac14 M_\sigma^{p-3}|a_\sigma^2-b_\sigma^2| .
\]
Use the difference of the magnitudes of the pth powers and
\(a_\sigma+b_\sigma\le2M_\sigma\). The norm of \(\Delta\) has
absolute value at least one. Thus
\[
                   R\ge H^{p-3}/4^d,\qquad H<2^{13}
\]
by \(13(X-3)-210>B\) in both rows.

Let \(\gamma=(1+\sqrt5)/2\) and
\(r_\sigma=\min(a_\sigma,b_\sigma)/M_\sigma\).
The nonzero integer norms of \(AB\) and \(\Delta\) give
\[
    \prod r_\sigma\ge H^{-2},\qquad
    \prod(1-r_\sigma^2)\ge H^{-2}.
\]
If the geometric mean of the r's is at most \(1/\gamma\), the
first inequality forces \(H\ge\gamma^{d/2}\). Otherwise AM-GM
on \(1-r_\sigma^2\) and on \(r_\sigma^2\) bounds the second
product by \((1-\gamma^{-2})^d=\gamma^{-d}\).
As \(\gamma^{38}>2^{26}\) and totients above one are even,
**\(d\le36\)**.

### Counting different large prime orders

Group the witnesses by K, replacing \(t=2\bmod4\) with \(t/2\).
Fix one reduction of K into \(\mathbb F_q\). Galois conjugation
moves each fraction \(x=A/B\) to this reduction while preserving
its order p there and its height bound. Select one fraction for
each distinct p.

Use s finite coordinates, one for each prime ideal of K of norm
below \(2^{13}\). All other valuations of x vanish, since the
absolute norms of A and B are at most H. Each valuation has
magnitude below 13. Use also the d coordinates
\(\log_2|\sigma x|\). Their absolute sum is
\(2\log_2 H-\log_2 |N(AB)|<26\).

Put \(k=2(s+d)\). If k different large primes were available,
the products
\[
                   \prod_{i=1}^k x_i^{e_i},\qquad
                   0\le e_i<2^{24}
\]
would give \(2^{24k}\) different reductions, since the orders are
distinct primes above \(2^{24}\). Store their finite valuations
and the floors of **twice** each logarithm. Equal records force
the quotient to be a unit u whose logarithms all have absolute
value below one half. If u is nontorsion then
\(u\bar u\ne1\) by Kronecker's theorem, and the height bound above
at \(A=u,B=1\) gives an absolute log sum at least
\(d\log_2\gamma>d/2\), impossible. A root of unity has order
dividing \(2t\), too small to contribute any selected p. Thus
the records must be distinct.

The replay finds \(s+d\le1141\), so \(k<2^{12}\). Each coordinate
has fewer than \(104\cdot2^{36}+2<2^{43}\) possibilities. The
records total at most \(2^{43(s+d)}<2^{24k}\), a contradiction.
Each field hence contributes at most \(2(s+d)-1\) different
large primes.

For reproducibility, \(t\le2\varphi(t)^2\) by the prime-power
formula. For a rational prime l, remove its powers from t to get
w. The residue degree is \(f=\operatorname{ord}_w(l)\), taken as
one for \(w=1\), and there are \(\varphi(w)/f\) prime ideals
of norm \(l^f\). Summing for \(l^f<8192\) gives 48 fields with
\(\sum(s+d)=49989\). They account for at most **99,930** large
prime divisors of the combined order.

### Final accounting

The [dyadic prime product bound](construction_variable.md) gives
the small-prime columns below by exact counts and prime sums.
Any extra power \(l^{e-1}\) with \(e\ge2\) satisfies
\(l(l-1)\le\varphi(m)\) and \(l^{e-1}\le\varphi(m)\).
The count of possible repeated primes is bounded by the prime
count through 52,000 or 74,000. Each extra power and each large
prime costs at most 32 or 33 bits, respectively.

| B | Small-prime bits, upper | Repeated primes, upper | Total bits, upper |
|---:|---:|---:|---:|
| 332,200,000 | 36,909,892 | 5,319 | 40,277,860 |
| 664,384,000 | 73,811,067 | 7,301 | 77,349,690 |

For 64 additional coefficient pairs the replay checked the full
cyclotomic resultant against the quartic calculation and both
height inequalities. For the 48 fields, the 15 primes below 50
and four powers of each Frobenius, polynomial gcds reproduced the
predicted numbers of fixed roots. The full replay took 1.745 CPU
seconds excluding Node on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_autonorm.py
~~~
