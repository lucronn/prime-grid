# Compressing the cubic continued fractions

For \(N=X^2-X+1\), products of hundreds of millions of continued-fraction matrices can be computed with one power of a fixed two-by-two matrix. The same identity reduces an entire set of pairwise gcd tests on the [94 original survivors](../leading-sparse/result.json) to checking 65 possible prime factors. All 94 pass. A separate example with 100,012,180 digits shows why maximal order of a full period matrix fails as a primality certificate.

## One conjugation for all the aligned blocks

Write \(R=\sqrt N\), \(X=c^2 3^L u\), \(c=1\) or 2, \(u\ge1\), and \(L\ge1\). Take \(z=(R+X-1)/c\). Its initial digit \(a_0=2(X-1)/c\) leaves the next quotient \((R+X-1)/(X/c)\). For \(c=1\) this is also the quotient after the first digit of \(R\).

Let \(P(a)=\begin{pmatrix}a&1\\1&0\end{pmatrix}\). At the start of block \(j\), \(0\le j<L\), set \(q=X/(c3^j)\) and \(p=X/q\). The [complete quotient recurrence](../cubic-geometry/proof.md) gives three successive digits \(2p-1,1,2q/3-1\), followed by the same state with \(q\) replaced by \(q/3\). Their matrix is
\[
 T_j=\begin{pmatrix}4X/3-1&2p\\2q/3&1\end{pmatrix}
     =D^j H D^{-j-1},\quad
 D=\begin{pmatrix}3&0\\0&1\end{pmatrix},\quad
 H=\begin{pmatrix}4X-3&2c\\2X/c&1\end{pmatrix}.
\]
Thus **every aligned run**, including noninitial runs, satisfies
\[
 T_i\cdots T_{i+r-1}=D^i H^r D^{-i-r}.
\]
The exact expression is integral. Modulo integers coprime to 6 it takes \(O(\log r+\log(i+1))\) small matrix or scalar products once \(X\) is given modulo the chosen modulus. At the first original survivor \(L=79,167,488\). The initial digit and the first \(L\) triples cover **237,502,465 terms** of \(z\). The other count in the geometry note includes the three digits at \(q=u\) after those triples and omits the initial digit.

Write \(\lambda=2X-1\) and
\[
 J=\begin{pmatrix}X-1&c\\X/c&1-X\end{pmatrix}.
\]
Then \(J^2=NI\), \(H=\lambda I+2J\), and \(\lambda^2=4N-3\). Modulo \(N\) the answer simplifies further,
\[
 H^r\equiv\lambda^{r-1}(\lambda I+2rJ).
\]
The scalar is a unit. Hence the four entry gcds of an aligned run with \(N\) reduce to those of \(r\) and \(\lambda\pm2r(X-1)\). Multiplying by \(P(a_0)\) for an initial run gives, after dropping unit factors, \((r+1)X+1,\ \lambda+2r(X-1),\ \lambda+2r(X-1),\ r\). For the first two expressions common factors must divide \(r^2+3r+3\) and \(4r^2+6r+3\), respectively. This follows either by taking quadratic norms or substituting \(X^2=X-1\). The [independent replay](blocks.py) checked 192 small prefixes against direct digit extraction and verified the four endpoint gcds for each original survivor by both methods.

## Projective coordinates of individual convergents

Set \(c=1\) for the original family. Write \(U_i\) for the first column of the product through digit \(i\), numbering the initial digit zero. If \(U_i,U_j\) are proportional modulo some prime factor of \(N\), then \(\gcd(\det(U_i,U_j),N)\) detects it unless every component collides. The same invertible transformation applied to all columns and rescaling individual columns by units preserve these gcds.

Remove the initial matrix \(P(a_0)\), then apply
\[
 (v,w)\longmapsto(\lambda v,\ 2((X-1)v+w)).
\]
The determinant \(2\lambda\) is a unit modulo \(N\). In these coordinates \(H\) acts by \((s:t)\mapsto(s+t:t)\) since \((X-1,1)J=0\bmod N\).
In block \(j\), before applying \(H^j\), the three columns after the diagonal rescaling are proportional to
\((1,0),(2\cdot3^j-1,3^j),(2,1)\).
Consequently the convergent columns have the following projective representatives modulo \(N\),
\[
 \begin{aligned}
 U_{3j}&\sim (j+1-X/2:1) &&(0\le j\le L),\\
 U_{3j+1}&\sim ((j+1)d_j-1:d_j) &&(0\le j<L),\\
 U_{3j+2}&\sim (j+1:1) &&(0\le j<L),\\
 d_j&=1+(2\cdot3^j-1)\lambda .
 \end{aligned}
\]
The formulas also hold if the digit at zero is changed to that of \(R\), since the initial matrix is removed. No division by \(d_j\) is used. The [column checks](columns.py) compared all 30,420 pairs in 120 small examples against direct continued fractions. The sample included 42 nonunit denominators and 507 proper-factor detections among the two arithmetic progressions.

## A shared set of just 65 trial primes

The original [order and sieve](../leading-sparse/proof.md) imply that every prime \(q\) dividing a survivor exceeds \(2^{36}\) and satisfies \(q\equiv1\bmod M\), where \(M=12\cdot2^{19}=6,291,456\). The maximum \(L\) is 81,264,640. Within either arithmetic progression, differences between distinct indices are too small to contain \(q\). Across the progressions a collision requires
\[
 X\equiv2(j_0-j_2)\bmod q,\quad
 \lambda\equiv 4(j_0-j_2)-1\bmod q .
\]
For the aligned matrix diagonals the analogous values are \(4r+3\) and \(-4r+3\), since
\[
 4(\lambda+2r(X-1))\equiv-(\lambda-1)(\lambda-(4r+3))\pmod N.
\]
The upper left entry with the initial digit included uses \(2r+3\) by the identity
\(4((r+1)X+1)\equiv-(\lambda+1)(\lambda-(2r+3))\).
Thus all these hits require an odd \(1\le t\le325,058,563\) with \(q\mid(t^2+3)/4\).

Let \(A=(t^2+3)/4\). If \(q\) exists, its cofactor \(h=A/q\le384,400<M\), so **\(h=A\bmod M\)**. This determines the only possible prime at each \(t\). The [first enumeration](roots.cpp) scans odd \(t\). The [independent enumeration](roots_verify.py) scans possible \(h\), solves \(t^2=4h-3\bmod4Mh\) by lifting at 2 and testing the odd component, and needs just 529 primality checks. Both found the [same 65 primes](roots.json). Independent modular evaluation on the 94 inputs and a single gcd per input against the product both found zero hits.

The result covers \(L(2L+1)\) pairs per input in the two arithmetic progressions, **1,162,209,086,717,034,496 pairs** overall. It also covers 290,552,273,526,849,536 aligned runs with every possible start and length. These overlapping gcd conditions use highly correlated information. Their total new factor coverage is bounded by the same 65 primes. [Counts](columns.json) · [Independent list check](roots_verify.json)

The third column formula has a different dependence on \(j\). For instance a collision of \(U_{3i+1}\) with \(U_{3j+2}\) requires \((i-j)d_i=1\bmod q\). The short-root argument leaves 1,452,761,352,853,520,384 pairs involving this phase unresolved. The original cubic power test remains expensive even if every collision check passes.

## A full cycle and its exact order

Take \(u=1,\ L=2k,\ Y=c3^k\), so \(X=Y^2\). The state after \(L\) triples is again \(z\). The initial digit is strictly larger than every other digit for \(k\ge1\), giving exact period \(6k+1\). Define the period matrix \(U=P(a_0)H^{2k}D^{-2k}\). Direct multiplication, or the two eigenvectors from \(z\) and its conjugate, gives
\[
 U=A I+B J,\qquad A+B\sqrt N=z\left(\frac{\lambda+2\sqrt N}{3}\right)^{2k},
 \qquad A^2-NB^2=-1 .
\]
For \(c=2\) the coefficients may be half-integers. The integer entries use \(cB\), and 2 is invertible modulo \(N\). Expanding modulo \(N\) gives
\[
 A\equiv(-1)^kY^3,\quad 3B/A\equiv4k-(8k+3)X.
\]
Here \(A\equiv(X-1)(-3)^k/(c3^{2k})\) and \(X-1\equiv Y^4\). The coefficient ratio equals \(1/(X-1)+4k/\lambda\). Since the norm of \(4k-(8k+3)X\) in the formal quadratic ring \(X^2-X+1=0\) is \(3(16k^2+12k+3)\), the exact order obstruction is
\[
 g=\gcd(cB,N)=\gcd(16k^2+12k+3,\ (8k+3)X-4k,\ N).
\]
This only needs \(X= c^2 9^k\) and \(N\) reduced modulo the small first argument. Since \(A^2=-1\bmod N\) and \(J^2=0\bmod N\), the scalar part of \(U\) has order 4 and its unipotent part \(I+(B/A)J\) has order \(N/g\) by the unit lower-left entry of \(J\). These orders are coprime. Thus
\[
 \operatorname{ord}_{N}(U)=4N/g .
\]
This argument works even if \(N\) has repeated prime divisors.

For any positive integer \(a\), the same proof with lifting gives \(\operatorname{ord}_{N^a}(U)=4N^a/\gcd(cB,N^a)\). Indeed \(U^4-I=4ABJU^2\). At \(p\mid N\) the minimum entry valuation of this difference is \(v_p(cB)\), since \(A,c,\det U\) are units and \(J\) has a unit entry. For positive valuation each \(p\)-th power increases it by exactly one by binomial expansion. At valuation zero its square as a difference matrix is zero modulo \(p\), since \(J^2=NI\). For \(p\ge5\), in the expansion of \(U^{4p}-I\) the first term has valuation one, the intermediate terms at least two and the last term at least \(\lfloor p/2\rfloor\). This proves the local order, then taking the lcm proves the formula. In particular \(g=1\) gives maximal order at **every lift**.

## Counterexample and deterministic fallback

For \(c=2\), 13 divides \(N\) whenever \(k\not\equiv2\bmod3\) by the powers of 9 modulo 13. The [sample](screen.json) uses 4,096 consecutive indices in the remaining progression, starting at \(k=52,397,582\). Trial division through \(2^{20}\) rejected 3,572. Every one of the 20 period-order rejections was among those. The [independent scan](blocks.json) reproduced each pair of factors by direct modular iteration and the conjugated matrix product.

At **\(k=52,403,963,\ c=2\)**, \(N\) has 100,012,180 digits. Its period has 314,423,779 digits in the continued fraction. It passes the trial cutoff and has \(g=1\), but **1,074,061** divides \(N\) exactly once. The proof of size uses interval logs and the bounds \((Y-1)^4<N<Y^4\). Direct evaluation modulo the factor squared gives 455,198,866,471. A separate primorial gcd checked the trial cutoff.

There is a deterministic test for this entire period family. More generally if \(X=3^L u'\), \(L>0\), \(u'^2+u'<3^L\), and \(X=\pm1\bmod5\), then
\[
 N\text{ prime}\quad\Longleftrightarrow\quad 5^{(N-1)/3}\equiv X-1\bmod N.
\]
For the period family take \(u'=c^2\). When \(c=2,k=1\) the size condition fails and the specific number \(1261=13\cdot97\) also fails the power test. For all other indices the condition holds.

The converse follows from the [two-factor argument](../leading-sparse/proof.md), since \(X-1\) is a primitive cube root and that argument applies also to even \(u'\). For a prime \(p=N\), retain the cubic character \(\chi\) and Jacobi sum \(J_\chi=-1-\omega^2 X\) with \(\omega\mapsto-X\) from the same proof. Their construction up to this formula holds for even \(X\) too. For the Gauss sum \(G=\sum_x\chi(x)\zeta_p^x\) one has \(G^3=pJ_\chi\). In the cyclotomic ring modulo 5, raising to the fifth power and changing variables gives \(G^5=\chi(5)G(\bar\chi)\). Since \(G G(\bar\chi)=p\), this gives \(\chi(5)=pJ_\chi^2\bmod5\). When \(X=1\bmod5\), \(p=1,J_\chi=\omega\bmod5\). When \(X=-1\bmod5\), \(p=3,J_\chi^2=-3\omega^2\bmod5\). Both give \(\omega^2\), and the three cube roots remain distinct modulo 5. Reduction at \(X+\omega\) now gives the asserted residue. This proves the test but leaves a full-length modular power.

[Small controls](period.json) checked the period directly on 80 inputs, exact lifted orders in 51 cases, and the base-5 decision on 605 inputs with 46 primes. Of 123 composites in the period control family, 119 had maximal matrix order.

## Replay

From this directory with Python 3.12, python-flint and a C++17 compiler, run the following in sequence. Each command compares against the saved record. The C++ scanner uses a temporary build directory.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B period.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B screen.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B blocks.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B roots.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B roots_verify.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B columns.py
~~~
