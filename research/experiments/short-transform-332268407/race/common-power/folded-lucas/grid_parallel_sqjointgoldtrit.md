# Reducing the paired-grid test to binary quadratic forms

The [eta coefficient](grid_parallel_sqjointgoldeta.md) modulo five is twice the number of positive solutions of \(2x^2+5y^2=m\) when \(m\equiv5\bmod8\) and \(5\nmid m\). At **232,008** of the **463,436** [surviving indices](grid_parallel_sqjointgoldcube.md), it vanishes for the entire residue class. A companion coefficient fills this gap. Its first trit also gives a separate test with a single binary form.

In seven scaled windows, the combined residue checks accepted 397 of 2,749 labels, including all 393 primes. Checking the parity of **primitive** points on the single form \(x^2+3y^2=m\) gave all 393 decisions without a false pass. The latter sweep visits about 42.3% fewer possible ordinates than the [Gaussian sweep](grid_parallel_sqjointgoldtheta.md). Both counts still grow like the square root of the largest label. [Replay](grid_parallel_sqjointgoldtrit.py)

## Two low-cost comparisons once the points are available

Use \(m=1+4\cdot3^a u\equiv5\bmod8\), \(m<3^{2a}\), and \(5\nmid m\). Write \(G=G_{(m-5)/8}\) for the original coefficient and take the weight-three companion
\[
 H(m)=\sum_{d\mid m}\chi_{-3}(d)d^2,\qquad \chi_D(d)=(D/d).
\]
Let A, B, C count positive integer pairs in the respective equations
\[
 2x^2+5y^2=m,\qquad x^2+15y^2=m,\qquad x^2+3y^2=m .
\]
Then
\[
 G\equiv 2A\pmod5,\qquad H\equiv 2B\pmod5,\qquad H\equiv 2C\pmod3.
\]
At a prime the required tests are \(A+B=1\bmod5\) and \(C=1\bmod3\).

Indeed \(-1/24=1\bmod5\) and \(d^2=(d/5)\bmod5\), so G reduces to \(\sum_{d\mid m}\chi_{-40}(d)\). Similarly H gives the sums with discriminants \(-15\) and \(-3\), using \(d^2=1\bmod3\) in the last case. Each sum counts integral ideals of norm m. This follows from the local counts \(e+1\) at a split prime power and one or zero according to the parity of e at an inert prime. All m here are coprime to the discriminants.

* At discriminant \(-40\) the two reduced classes are \([1,0,10]\) and \([2,0,5]\). The former cannot represent five modulo eight. Thus all representations use the latter. In this class each ideal corresponds to two signed representations, and neither coordinate can vanish. The ideal count is \(2A\). This form requires \(m=2,3\bmod5\).
* At \(-15\) the classes are \([1,1,4]\) and \([2,1,2]\), representing nonzero squares and nonsquares respectively modulo five. When m is a nonsquare modulo five the ideal count is zero, since \(\chi_{-15}(m)=-1\). In the other case only the principal class occurs. In \(r^2+rs+4s^2=m\), odd m forces s even. Put \(x=r+s/2,\ y=s/2\). The two units and four sign choices again give \(2B\).
* At \(-3\) all ideals are principal. For an odd norm exactly two of the six unit multiples of a generator lie in \(\mathbb Z[\sqrt{-3}]\). Indeed the units cover each of the three nonzero residues modulo two twice. This gives \(2C\). Zero coordinates cannot occur because m is a nonsquare prime to three.

The split between A and B is disjoint. For the fixed inputs the counts by residue \(m=1,2,3,4\bmod5\) are respectively 115,688, 115,515, 115,913 and 116,320. Thus the original G comparison can discriminate only on the 231,428 positions of type A.

## A single primitive count

For each count use a star to restrict to \(\gcd(x,y)=1\). Then
\[
 m\text{ prime}\quad\Longleftrightarrow\quad C^*=1\bmod2
              \quad\Longleftrightarrow\quad A^*+B^*=1\bmod2 .
\]
In the relevant quadratic ring an inert prime factor forces divisibility of both coordinates, so the primitive count is zero. Otherwise a primitive ideal must assign each prime power to just one of the two conjugate primes above it. Each of the \(2^{\omega(m)}\) assignments lies in the required class by the same residue arguments. A rational prime divides both coordinates exactly when the corresponding ideal is divisible by that rational prime, since the leading coefficients and conductors are coprime to m. Hence each displayed count is \(2^{\omega(m)-1}\) when all primes split in the selected field. See the [primitive norm calculation](grid_octic_primitive.md).

Odd parity would allow a prime power. The [order exclusion](grid_parallel_sqjointgoldrec.md) removes this case here. A square is impossible. If \(m=d^r\) with r an odd prime, then \(d=1\bmod3\) and \(3^{a-1}\mid d-1\) by lifting the exponent. For \(a\ge3\), \(d^r>3^{2a}\). For \(a=1,2\) any possible d is at least seven and the same conclusion holds.

## Shared sweep

Put \(P=3^a,\ R=\sqrt{m_{\rm last}}\). Both the target prefix and the scaled tests have \(R<P/2\). For each allowed y in a form \(b x^2+c y^2=m\), compute
\[
 x^2=(1-cy^2)/b\bmod P .
\]
The right side is one modulo three under the conditions below. Its two roots are negatives of each other. Only the absolute centered root can occur since \(0<x<P/2\). Evaluate the norm there, check the index and optionally take the gcd of the two coordinates. This reads a window of labels in one scan for each form.

| Count | y conditions | Leading number of roots |
|---|---|---:|
| A | odd, coprime to three | \(R/(3\sqrt5)\) |
| B | two modulo four | \(R/(4\sqrt{15})\) |
| C | two modulo four | \(R/(4\sqrt3)\) |
| Gaussian comparison | divisible by three, indivisible by four | \(R/4\) |

For A both coordinates must be units modulo three. For B and C the congruence modulo eight forces the stated y class. Relative to the Gaussian count the ratios are \(0.85448\) for A and B together, and \(0.57735\) for C. These compare lift counts. The replay uses direct Newton lifting, whereas the Gaussian implementation also shares increments inside each block.

For each \(7\le a\le13\) set \(b=\operatorname{bitlength}(P)-7\), \(u=3\cdot2^b+1+2i\) and \(0\le i<2^{b-3}\). Exclude multiples of five. All three coefficient reductions agreed with independent divisor sums. The decisions were checked against FLINT.

| Selection | Accepted | Composite among accepted |
|---|---:|---:|
| Original G modulo five alone | 1,592 | 1,199 |
| H modulo three | 617 | 224 |
| A+B modulo five | 422 | 29 |
| Both residue checks | 397 | 4 |
| Exact A+B equal to one | 402 | 9 |
| Primitive parity by either route | 393 | 0 |

## A blind spot shared by all fixed negative discriminants

Take a finite family of integral positive definite binary forms. A prime q congruent to minus one modulo all absolute discriminants and coprime to them is inert for every discriminant, since each associated quadratic character is odd. Consequently a representation of \(p q^2\) by any of the forms must have both coordinates divisible by q. Dividing them by q gives a bijection to the representations of p. Even exact ordinary counts in the family cannot distinguish those two inputs. This is a statement about the counts themselves. Other properties of the label, including its progression, can distinguish the inputs.

The replay constructs two **190-digit composites** in the scaled full progression at \(a=200\) with the same index formula as above. They are 21 and 37 modulo 40 and use the common prime
\[
 q=5966612931068485378619336417784779812799.
\]
Take \(L=\operatorname{lcm}(1,\ldots,40)\). This q is minus one modulo \(2L\) and satisfies \(\nu_3(q+1)=51\). For each target residue choose a prime \(p=q^{-2}\bmod3^{200}\) in that residue modulo 40, large enough to put \(m=pq^2\) in the scaled window. Both factors exceed the original sieve cutoff. The replay proves primality of p and q and verifies inertness for every negative discriminant through absolute value 40.

Each example passes the two residue checks, has odd G and has \(\nu_3(G)=50\). Indeed \(\nu_3(p-1)=51\) and the local factor \(1-q^2+q^4\) is a unit at three. Furthermore
\[
 G-\frac{m^2-1}{24}=\frac{(1-q^2)(p^2+q^2)}{24}
\]
is divisible by L. Thus every separate comparison of G with the prime target modulo an integer from two through 40 succeeds. The primitive counts vanish. These are examples from larger index ranges than the fixed prefix. At prize size the replay computes the residue assignments only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldtrit.py
~~~
