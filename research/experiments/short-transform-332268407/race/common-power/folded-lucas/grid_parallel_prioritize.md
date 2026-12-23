# Two mirrored norms and four prime pixels

A row in the installed [Prime Grid](<../../../../../../Explore Prime Grid.html>) supplies four symmetric primes whose quartic values share the divisor **2,024,501**. That divisor rules out **680** of the [694,031,743 smooth labels](grid_parallel_smoothcount.md). A new rational family gives another 2,803 candidates with two explicit square roots and the same shared exponent. Restricting every prime divisor to one quarter of the reduced residue classes increases the survival rate by less than **0.0037%** in the independent local model below.

There is a separate unconditional limit on using these patterns to predict a terminal power. Across all 700,755,298 previous labels and the 2,803 new ones, even one square root of two cannot be supplied as a ratio of two polynomials in the common scale of degree at most 500,000 with coefficients below \(2^{8000000}\) in absolute value. Every prime label has such a root in its residue field.

[Single-threaded replay](grid_parallel_prioritize.py)

## Viewer observation

Enter **85029042** in the viewer. Its upper-half coordinates are (17707, 13788). With both halves visible, the viewer's coordinate functions and row sieve confirm these primes and their reflected copies.

| Offset from center pixel | x | Prime |
|---:|---:|---:|
| −3,721 | 13,986 | 85,032,763 |
| −2,609 | 15,098 | 85,031,651 |
| +2,609 | 20,316 | 85,026,433 |
| +3,721 | 21,428 | 85,025,321 |

Take \(a=161113,\ b=248929,\ c=182833,\ A=(6a+b)^2,\ B=ab\). The gcd of the four values
\[
                 F(n)=B^2+A^2 n^2(1+144n^2)
\]
is \(4,049,002=2q\), where \(q=2024501\) is prime. The four prime pixels give distinct roots modulo q and the midpoint is \(42q\). To find this example I searched split primes q above two million for which the actual smooth family also has roots, then looked for the four offsets in the same row around multiples of q. This is a selected example.

At the actual common scale T defined below, \(T=779806\bmod q\) and \(T^2(1+144T^2)=1047672\bmod q\). Thus every smooth label at \(j=232134\) or \(1792367\bmod q\) is composite. The replay checks both progressions through \(2^{33}-1\), retains the **680** admissible j by exact divisibility into \(L_0^2\), and verifies each divisor against the original label formula. The first is \(j=2256635\). This is a screen on the smooth set, separate from the [product-grid archive](grid_parallel_identities.md). The displayed conic label itself survives q at the actual T.

For comparison, every smooth j is nonzero modulo q, so the \((q-1)/2\) pairs of opposite nonzero residues partition the smooth set. The average pair contains exactly \(2\cdot694031743/(q-1)=685.63274\ldots\) labels. The observed pair contains 680, slightly below that average. A direct modular sieve at q finds the same exclusions without reading any pixels.

## Mirrored identities and a common divisor restriction

Retain \(m=160044210,\ R=2^m,\ T=2^{m/2}L,\ H=12L,\ W=1+RH^2,\ \Lambda=L L_0^2\) from the [shared Gaussian calculation](grid_parallel_transfer.md). For reduced \(j=A/B>24\), put \(w=Lj,\ u=Hw\). We get
\[
 N=1+RWw^2=1+j^2 T^2(1+144T^2)
   =(1\pm12T^2j)^2+T^2 j(j\mp24).
\]
Choose coprime a,b positive and coprime to six, put \(r=6a+b\), and use
\[
              j=\frac{r^2}{ab},\qquad 36a^2+36ab+b^2=73c^2 .
\]
Then \(j(j-24)=[r(6a-b)/(ab)]^2\) and \(j(j+24)=73[rc/(ab)]^2\). We obtain both a Gaussian norm and a norm \(x^2+73y^2\) for N. The extra square class 73 comes from the old \(d=1\) example, where \(j=49\) and \(49+24=73\).

For each \(1\le k\le4096,\ 7k/10\le h\le9k/10,\ \gcd(h,k)=1\) take
\[
 (a,b,c)=(73(h-k)^2-k^2,\ 73h^2-36k^2,\ 108hk-73h^2-36k^2).
\]
These satisfy the conic identically. Keep positive entries and divide by \(\gcd(a,b)\), which divides c since 73 is squarefree. Require \(b>1,\ \gcd(ab,6)=1,\ r\le2000000\), and a,b,r supported on primes through 65,536. There are 2,803 distinct ratios. Indeed \(\gcd(r,ab)=1\), so the ratios cannot be integral. The function \(36d+12+1/d\) at \(d=a/b\) takes the same value at another d only if their product is \(1/36\), impossible with both numerator and denominator coprime to six. This also excludes coincidences with the earlier integer d family.

Now \(ab\mid L_0,\ r\mid L_0\), whence \(w=(L/(ab))r^2\) is divisible by all primes from 5 through two million and \(\Lambda/w=ab(L_0/r)^2\) is odd. The endpoint bounds from \(24<j<2^{24}\) give at least 100,000,000 digits. The previous proof works because \(j^2-576=73s^2\) for a nonzero rational s. Specifically a proper factor 1 modulo R would force \(N=(1+Rx)(1+Ry)\). Since \(w^2<R,\ u^2+1<R\), we have \(xy\le u^2\) and \(x+y\le xy+1<R\). Matching digits requires
\[
          (x-y)^2=w^2(w^2-4H^2)=73(wLs)^2,
\]
a contradiction. At a prime label, \(N=17\bmod24\) makes three a nonsquare. For \(Y=3^{2^{m-2} W\Lambda^2}\) one gets \(Y^2=-1\bmod N\). Conversely a prime dividing both N and \(Y^2+1\) must be 1 modulo R by the order of \(3^{W\Lambda^2}\), and so equals N. The [shared gcd readout](grid_parallel_pairs.md) therefore also covers these labels.

## Exact local survival ratio

Every q above \(B_0=2000000\) avoids the denominators and \(r,6a-b,c\), since \(c<r\). The roots of \(F(X)\) modulo q are
\[
 X=\frac{\pm(6a-b)\sqrt{-1}\ \pm c\sqrt{-73}}{24r}.
\]
Indeed a root supplies both square roots by the mirrored identities. If they exist the four displayed choices are distinct roots. For a prime q define the characters \(\chi_1=(-1/q)\) modulo 4, \(\chi_2=(q/73)\) modulo 73, and \(\chi_3=\chi_1\chi_2\) modulo 292. By reciprocity the number of forbidden X values is
\[
                    \nu(q)=1+\chi_1(q)+\chi_2(q)+\chi_3(q).
\]
Thus 36 of 144 reduced classes modulo 292 remove four positions each, and all other classes remove none. The replay enumerates 1,520 complete small residue periods.

Model the scale as uniform modulo each q independently, for \(B_0<q\le Z\). The same scale serves all labels. A single label's survival relative to one forbidden residue per prime is
\[
 \mathcal R(Z)=\prod_{B_0<q\le Z}\frac{1-\nu(q)/q}{1-1/q}.
\]
This model describes the local weights. The actual T is fixed. To compute the comparison through an arbitrarily high cutoff, first evaluate
\[
 E=\prod_{i=1}^3\frac1{L(1,\chi_i)}
       \prod_{q\le B_0}\prod_{i=1}^3(1-\chi_i(q)/q)^{-1}
   =1.00003575562056772973010444440554\ldots .
\]
Here the first product over i applies to the reciprocal L values once. For a character of modulus f, grouping the convergent series by period gives \(L(1,\chi)=-\sum_{a=1}^{f}\chi(a)\psi(a/f)/f\), with \(\psi\) the digamma function. The replay uses 128-bit ball arithmetic.

Relative to the local factors \(\prod_i(1-\chi_i(q)/q)\) in E, a split prime contributes \((1-4/q)/(1-1/q)^4\), and every other prime contributes \((1-1/q^2)^{-2}\). Expanding the logarithms, the total correction for any cutoff lies between
\[
 -\frac{6+64/[3(B_0-4)]}{B_0}
 \quad\text{and}\quad \frac{2}{B_0-1}.
\]
For \(S=\chi_1+\chi_2+\chi_3\) and \(x\ge8\cdot10^9\), the explicit bound on the sum of log primes in a reduced class modulo 292 gives
\[
 \left|\sum_{q\le x}S(q)\log q\right|\le
 \frac{216}{840}\frac{x}{\log x}+\log 2+\log73 .
\]
The residue weights sum to zero with absolute sum 216. The additive terms include the two ramified primes. Partial summation gives convergence of the Euler products at 1 and bounds the omitted logarithms for \(Z\ge10^{49999999}\) by
\[
 \frac{216}{840}\left(\frac1{\log Z}+\frac{3}{2\log^2 Z}\right)+10^{-20}.
\]
The last term covers prime powers and endpoint constants. Hence **\(1.0000327<\mathcal R(Z)<1.0000368\)**. The individual character products converge by the same argument, and their limits follow from continuity from the right of the Dirichlet series and Abel summation. [Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

## Which square roots can be supplied as short expressions?

This part applies to **all** the smooth, Gaussian and conic labels. Here \(A,B\) mean the reduced numerator and denominator of j. The two negative square classes
\[
            e_\pm=-A(A\mp24B)
\]
are independent, since their product has the nonsquare class \(A^2-576B^2\). This follows from the square gaps in the earlier constructions and the new conic. In \(\mathbb Q[X]/(F)\), \((B\pm12AX^2)/X\) square to \(e_\pm\). Conversely the difference of these roots gives \(24AX\). In particular \(F\) is irreducible of degree four, and its field is generated by the two square roots. The only nonzero rational square classes that become squares there are 1, \(e_+\), \(e_-\), and \(A^2-576B^2\), because the biquadratic extension has exactly three quadratic subfields.

Let e be a nonzero integer of absolute value less than \(2^{1048576}\). Allow any label-dependent integer polynomials U,V of degree at most \(d=500000\) with coefficients of absolute value less than \(2^{8000000}\), and require \(\gcd(V(T),N)=1\). Suppose
\[
                        U(T)^2=eV(T)^2\bmod N.
\]
Since \(F(T)=B^2N\), reduce \(U^2-eV^2\) modulo F by replacing \(144A^2X^4\) with \(-A^2X^2-B^2\), multiplying the other terms by \(144A^2\) at each step. More precisely split a polynomial into its part below degree four and \(X^4\) times the high part. Scale the low part and replace the whole high part simultaneously. Degree falls by at least two per step and the coefficient one-norm grows by a factor at most \(144A^2<2^{128}\), since \(A<2^{60}\) in all families and \(B<A\). At most \(d-1\) steps suffice. The remainder of degree at most three has log-base-two one-norm bounded by
\[
 16000000+2\lceil\log_2(d+1)\rceil+1048576+128(d-1)
 =81048486<83048198\le\log_2 T.
\]
If the remainder is nonzero, its value at T is nonzero by dominance of its leading term and has magnitude below \(T^4<N\), contradicting divisibility. Thus the remainder vanishes identically. Also \(F\nmid V\) over the rationals, since clearing the same leading coefficients makes a multiple of \(V(T)\) vanish modulo N and \(A\) is coprime to N. Indeed \(A\mid w\) in all three families. Therefore e is one of the four square classes above. Each allowed class has an explicit representative root, using the two displayed functions and \(A(1+288X^2)\) for the positive one.

In particular **2 is impossible**, since A and B are odd and each of the four classes has even two-adic valuation. At any prime label 2 is a square because \(N=1\bmod8\). On the integer smooth set even \(-1\) is impossible in this format since \(j(j\pm24)=(j\pm12)^2-144\) lies strictly between consecutive squares. For a primitive eighth root \(z=U(T)/V(T)\) at a prime label, \((z+z^{-1})^2=2\). This rules out proposals of degree through 250,000 and coefficient magnitudes below \(2^{3999900}\), by applying the bound to \(U^2+V^2\) and UV. It concerns integer-coefficient rational expressions in T. Modular algorithms can use other representations.

## Reduced checks

At \(T=2^{127}, j=1009\), FLINT proved the 536-bit label prime. Two is a square there. An exhaustive set of 193,600 ratios of degree-two expressions, with coefficients selected to include the explicit roots, attained all four allowed classes and none of \(2,-1,-2\). Polynomial division verified the three explicit identities.

For every fourth conic row in sorted order the replay also chose \(L=ab,\ \Lambda=Lr^2\) and the smallest \(m=2\bmod4\) above the bit-length requirements for \(w^2\) and \(u^2+1\). All 701 reduced labels were distinct. Both norm identities, FLINT and the two modular power tests agreed, with nine primes. The complete replay took 2.77 CPU seconds in the Python driver on one low-priority core, excluding the short viewer subprocess.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_prioritize.py
~~~
