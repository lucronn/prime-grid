# Counting prime labels and recovering a grid position

**45 quadratic signs uniquely identify every one of the 6,072,399 screened inputs.** A second code using 29 ternary digits also separates every input. Both checks covered the larger set of 8,803,028 initial survivors. These codes identify positions. To tell which positions are prime requires additional information.

The [divisor row](grid_octic_row.md) supplies an exact count if its integer entries are available. Character-weighted versions then determine the codes of prime labels using the same product of candidates. On a scaled batch with three primes, the [replay](grid_octic_mask.py) selected the prime at \(v=921\) in 170 ternary queries. Computing even one row efficiently at full scale remains open. The full-size computations here verify injectivity of the codes.

## One integer row gives the prime count

Let \(M\) be the product of a chosen subset of the [octic labels](grid_octic.md), \(m\) its number of prime labels and \(M_0\) the product of its composite labels. Use the bins from the divisor row at \(H=110730992\), identifying opposite odd residues modulo \(2^H\). For a positive divisor \(d\) write \([d]\) for its bin. Let
\[
 C(M)=\sum_{d\mid M}[d],\qquad
 v_2(C)=\min_r v_2(C_r)
\]
for integer coefficients, with zero assigned infinite valuation. Each prime label appears once in \(M\), is coprime to \(M_0\) and equals one modulo \(2^H\). Including or omitting it gives two contributions to the same bin. Thus \(C(M)=2^m C(M_0)\). At least one bin of \(C(M_0)\) is odd by the [lowest-degree bound](grid_octic_row.md#why-the-parity-row-detects-existence), giving the exact identity
\[
                               v_2(C(M))=m .
\]
This uses ordinary divisors of the product, including their correct multiplicities when different composite labels share factors. Knowing a bound \(m<b\) permits working modulo \(2^b\). Otherwise a zero vector at that precision only proves \(m\ge b\).

## Quadratic signs and cubic counts

Let \(\chi\) be multiplicative on the divisors of \(M\), with values among signs or cube roots of unity. The weighted row is
\[
 C_\chi(M)=\sum_{d\mid M}\chi(d)[d]
           =C_\chi(M_0)\prod_{N_v\ {\rm prime}}(1+\chi(N_v)).
\]
For a quadratic character the composite row has an odd coefficient since the signs disappear modulo two. Consequently \(C_\chi(M)=0\) exactly when **at least one prime label has negative sign**. If there is just one prime, these queries read its code directly. With several primes a sign query combines their negative responses.

For a cubic character use \(\mathbf Z[\omega]\), where \(\omega^2+\omega+1=0\), and measure the minimum valuation over both integer coordinates of every bin. Then
\[
             v_2(C_\chi(M))=\#\{N_v\text{ prime}:\ \chi(N_v)=1\}.
\]
Indeed \(1+\omega\) and \(1+\omega^2\) are units, while \(1+1=2\). It remains to show the composite row is nonzero modulo two.

Reduce the row to the group algebra over \(\mathbf F_4=\mathbf F_2[\omega]\). As in the unweighted proof use \(X=[5]=1+u\), with \(u^{2^{H-2}}=0\). At a component \(p^e\parallel M_0\), write \([p]=X^a\), \(c=\chi(p)\), and \(\rho_p=\max(v_2(p-1),v_2(p+1))<h=110730944\). The lowest degree of \(1+X^a\) is \(2^{\rho_p-2}\). For the local geometric sum \(\sum_{j=0}^e(cX^a)^j\) use
\[
 (1+cX^a)\sum_{j=0}^e(cX^a)^j=1+c^{e+1}X^{a(e+1)}
\]
before truncation. At \(c=1\) the previous bound applies. At \(c\ne1\) the left prefactor is a unit and the right side has lowest degree either zero or \(2^{v_2(e+1)}2^{\rho_p-2}\). Thus in all cases the local lowest degree is at most \(2e\,2^{h-3}\). Since \(\sum e<2^{47}\), their total is below \(2^{h+45}<2^{H-2}\). The composite row still has a nonzero coefficient.

## Identifying the positions

For order \(q\in\{2,3\}\) choose these primes \(\ell\), excluding both classes 1 and 7 modulo 48.

| Order | Inclusive interval | Extra condition | Number of primes |
|---|---:|---|---:|
| 2 | 1,049 to 1,433 | None | 45 |
| 3 | 1,051 to 1,621 | \(\ell\equiv1\bmod3\) | 29 |

By the [octic splitting calculation](grid_octic.md#the-only-possible-divisor-classes), none divides any label. Calculate \(d^{(\ell-1)/q}\bmod\ell\) and index it from zero in the increasing list of the \(q\)-th roots of unity at \(\ell\). This gives the exponent \(x_\ell(d)\) of a multiplicative character. In order three the two nonidentity roots are inverses, so using the smaller as exponent one fixes the orientation.

The signature of a label is its sequence of digits in increasing prime order. Each digit on the input grid repeats after \(\ell\) positions. The replay assembles the codes by adding repeated tables weighted by powers of \(q\), first digit least significant. It sorts the codes on **all** labels passing the original sieve through 1,048,575 and checks that every adjacent comparison is strict. The [extended screen](grid_octic_strips.md) retains a subset. Dropping the first digit creates one adjacent tie for the quadratic code and three for the cubic code on the larger set. No minimality is claimed. The SHA-256 values for the sorted little-endian unsigned 64-bit words are

~~~text
quadratic 1f0a5fa8951134e033d1cf3870d8ed225ab8855a7dfd7b171d06edbae3d0ee62
cubic     75ed0998ef773b7e3e3217d042d21583737de6a2296cb005b29e36c7a4ae4f80
~~~

## Finding one prime when several are present

Every label is five modulo seven. The same cubic indexing at seven gives \(x_7(N_v)=2=-1\bmod3\). Thus for any vector \(\lambda\) over \(\mathbf F_3\) and target \(a\), the character
\[
                 \chi(d)=\omega^{\lambda\cdot x(d)+a x_7(d)}
\]
counts the prime signatures satisfying \(\lambda\cdot x=a\). Two queries determine all three counts because their sum is \(m\).

Given \(m>0\), maintain a selected cell \(x_A=c\) defined by \(k\) previously chosen coordinates and containing \(r>0\) prime labels. Initially \(k=0,\ r=m\). For a new digit \(j\) and each \(\lambda\in\mathbf F_3^k\), read the counts of
\[
                    x_j+\lambda\cdot(x_A-c)=a .
\]
For each \(a\), the sum of these counts equals
\[
                 3^k n_a + (m-r)3^k/3 ,
\]
where \(n_a\) is the count inside the selected cell with \(x_j=a\). Every outside signature contributes equally to the three totals, since the linear form in \(\lambda\) is then nonconstant. With no selected coordinates the outside count is zero.

Keep a smallest nonempty child. Record the digit but add it to \(A\) only if the count decreases. Every genuine split at least halves the number of retained primes. Thus \(k\le\lfloor\log_2 m\rfloor\). After 29 digits injectivity leaves one label. With \(1\le m\le8\) the number of weighted queries is at most \(2+6+18+26\cdot54=1430\), in addition to the initial count. This bound assumes exact responses and is independent of correlations between the labels.

## Small responses and checks

The [128-bit polynomial fingerprint](grid_octic_row.md#a-single-128-bit-sum) assigns a binary vector to each bin. Lift each bit to the integer zero or one. For a weighted query, add those vectors with the indicated signed or cubic weights, working modulo \(2^b\) in every coordinate. Use the minimum valuation across the resulting 128 integers for a scalar query or 256 integers for a cubic query. At \(b=9\) this is 1,152 or 2,304 bits, respectively, and covers \(m\le8\).

After removing the true common power of two from a nonzero row, at least one integer coordinate row has odd support. Its fingerprint vanishes with probability below \(2^{-66}\) for uniform independent field seeds, by the degree bound in the row proof. Thus the valuation can be overestimated with probability below \(2^{-66}\) per query. The zero row always gives a zero response. For a fixed deterministic decoding routine reusing the same seed, the first error must occur on the exact-response path. A union bound along that path gives error below \(1431\cdot2^{-66}\) for the count and cubic decoder when \(m\le8\).

The replay supplies known small components to enumerate divisors and uses fixed seeds. At \(R=93\) the 32 subsets of five labels contained 28 nonempty prime sets. The full set had three primes, and the decoder found \(v=921\) in 170 weighted queries. On the 16 additional subsets with repeated factors, eight contained primes and the full set gave \(v=165\) in 58 queries. Every count and selected position agreed with the independent prime checks. All 2,160 quadratic responses agreed with the actual signs of the prime labels.

The replay used 4.21 CPU seconds on one low-priority thread. Its divisor enumeration cannot be scaled by this method. The full product has at least \(2^{759050}\) ordinary divisors. The codes and output-size bound leave the cost of evaluating the weighted sums unresolved.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_mask.py
~~~
