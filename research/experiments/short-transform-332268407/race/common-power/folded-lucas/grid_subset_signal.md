# A 105-bit signal from one reciprocal series

Three rounded coefficient values would count all primes in the
[quarter-order grid](grid_reuse_subset.md) and locate up to two.
One first-order differential equation supplies all three. The equation
contains neither the 33,554,431 labels nor their product. However, the
exact rational coefficient used in the direct calculation needs **more
than \(2^{4412}\) denominator bits** before multiplication by the common
factorial. Computing the rounded values economically remains open.
[Replay](grid_subset_signal.py)

## Replacing the divisor list

Put \(m=332179680\), let R be the 4,390-bit squarefree product of the
25 archived primes in the grid, and write
\[
 L=2^m R^3,\qquad S=LR,\qquad n_j=1+Lj.
\]
The labels are \(n_v\) for \(1<v\mid R\). Since \(3\mid m\), the
omitted \(n_1\) is a sum of two cubes and composite.

The [earlier factorial calculation](principal_factorial_batch.md)
specifies a polynomial term for each input. Here we include **every**
positive index j up to R, even when j does not divide R. The latter
indices cancel by a floor identity. Use
\[
 G(z)=\sum_{j\ge0}\frac{z^j}{1+Lj},\quad H=1/G,\quad
 \theta=z\,d/dz,\qquad (1+L\theta)G=1/(1-z).
\]
This is a hypergeometric series with \(G(0)=1\).
Set \(V_0=1-H\) and \(V_i=H\theta^iG\) for \(1\le i\le3\).
Then
\[
 LV_1=H/(1-z)-1,\qquad LV_2=zH/(1-z)^2-V_1,\qquad
 LV_3=z(1+z)H/(1-z)^3-V_2.
\]
Only the coefficient of H at R and three cumulative sums of its
coefficients with weights \(1,R-j,(R-j)^2\) are needed.

Use \(Q=1099511627581\), a 40-bit prime, and \(\ell=L\bmod Q\)
in least nonnegative form. Define
\[
 T_0=S![z^R]V_0,\qquad
 T_i=S![z^R](V_i+\ell V_{i+1})\quad(i=1,2).
\]
The 25 low bits of the nearest integer to \(T_0\) give the exact count.
The nearest integers to \(T_1,T_2\) modulo Q give the sum of v and
the sum of \(v^2\) over the prime hits. Each of those residues occupies
40 bits. The outputs are taken **after real rounding**.

## Why the extra primes disappear

For \(i=0\) use \(w_j=1\), and for \(i=1,2\) use
\(w_j=j^i(1+\ell j)\). Expanding H as a geometric series in \(1-G\)
expresses \(T_i\) as a sum over ordered compositions of R. A composition
with parts \(j_1,\ldots,j_a\) contributes
\[
              (-1)^{a-1}w_{j_1}\frac{S!}{n_{j_1}\cdots n_{j_a}} .
\]

For each composite part \(n_j\), one has \(n_j\mid (Lj)!\) by
multiplying a factor pair, or using the square root and twice the
square root for odd squares. The product of those factorial blocks
divides \(S!\) by the multinomial formula. A prime \(p=n_j\) exceeds R
and divides no other \(n_b\) with \(1\le b\le R\), since otherwise it
would divide \(j-b\).

If \(R=aj+r,\ 0\le r<j\), then \(S=ap+Lr-a\).
Here \(a\le R<L\), so at \(r>0\) the floor of \(S/p\) is a and covers
all possible copies of this prime. At \(r=0\) the floor is \(a-1\).
As \(S<p^2\), this is also the exact p-valuation of \(S!\). Only the
pure composition of a copies of j can retain a denominator. In that
case a is odd. Dividing out the \(a-1\) multiples of p and using
Wilson's theorem yields
\[
 S!/p^{a-1}\equiv(a-1)!(-1)^{a-1}(p-a)!\equiv-1\bmod p.
\]
Consequently
\[
                  T_i+\sum_{v:\ n_v\ {\rm prime}}w_v/n_v\in\mathbb Z .
\]
The correction is at most \(2^{25}R^2(1+QR)/L<1/2\), so the identity
specifies the nearest integer. At 2 or Q every term of \(T_i\) has
valuation at least 25. Indeed the denominator valuation is at most
\(R\log_2(S+1)\), while the numerator supplies at least
\(\lfloor S/Q\rfloor\) from the factorial. The prime denominators
exceed Q. Since \(n_v=1\bmod 2^{25}\) and
\(1+\ell v=n_v\bmod Q\), reduction proves the three readouts.

## Recovering the labels

All \(2^{25}\) subset products, including 1, are distinct modulo Q.
A collision would give a nontrivial product of the 25 known factors
raised to powers \(-1,0,1\) equal to 1 modulo Q. Split the factors
13 and 12 and match the signed products of one half against the
inverses on the other. Negating all signs preserves a half-list.
The replay counts all pairs including multiplicity, finding exactly
one match in the \(3^{13}\) by \(3^{12}\) possibilities, the two
empty products.

At one hit use the first moment u directly. At two hits, with first
and second moments u and w, the residues are
\((u\pm\sqrt{2w-u^2})/2\bmod Q\). A dictionary of \(2^{13}\) left
products and a scan through \(2^{12}\) inverse right products recover
each actual divisor. The count is valid at every number of hits.
An identified v still requires its deterministic primality check.

## Cost of exact rational expansion

Write \(h_R=[z^R]H\). For each prime power \(p^e\parallel n_1\)
call p exceptional if some \(2\le j\le R\) has
\(v_p(n_j)\ge je\). At every other p the term using R parts of size
one is the unique term of valuation \(-Re\) in \(h_R\). The reduced
denominator must retain that whole power.

The replay checks \(p>200000\) for every prime dividing \(n_1\) by
computing L modulo the small primes. An exceptional p divides
\(j-1\) and therefore \(p<j\). Put \(B=m+4\cdot4390=332197240\).
Since \(n_j<2^B\),
\[
               j<B/17<20000000,\qquad e\log_2p<B/p .
\]
All such p belong to the 480 unit classes modulo 2310. Bounding the
first term of each class by \(1/200000\) and the remaining reciprocal
sum by the decreasing integral gives
\[
 \sum_{p\ {\rm exceptional}}1/p
 \le480(1/200000+\log(100)/2310)<0.96 .
\]
Thus the nonexceptional prime powers in \(n_1\) have total log base two
greater than \(m-0.96B>2^{23}\). Since \(R\ge2^{4389}\), the reduced
denominator of \(h_R\) has more than \(2^{4412}\) bits. This applies
to explicit rational expansion with the stated G. It leaves open
direct production of the rounded residues or a different kernel.

## Checks

In 45 reduced instances the three coefficient recurrences agreed with
direct power-series convolution. Exact rational calculations recovered
all counts and both moments, covering 14 prime hits in 99 labels and
three multi-hit instances. Another 29 prime terms at nondivisor indices
canceled. The production factors passed the signed-product test and
five synthetic location checks. The replay took 1.58 CPU seconds on
one thread. Full-size primality and coefficient evaluations remain open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_subset_signal.py
~~~
