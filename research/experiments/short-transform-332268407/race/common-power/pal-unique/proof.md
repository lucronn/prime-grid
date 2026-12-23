# Selecting individual primitive palindromes from short prefixes

A short prefix followed by a long run of plus signs gives a direct
test for the [primitive palindrome](../pal-isolate/proof.md)
condition. It requires neither a preselected modular root nor a
search over the suffix. A Pell equation and a second binary norm
give a small family of prefixes that are primitive at **every**
suffix length.

At \(p=332192811\) the calculation produced 82 distinct numbers
with exactly 100,000,001 decimal digits whose primitive words are
known and whose trial division through \(2^{20}\) is clear.
For example define
\[
 X_0=5,\quad X_1=109,\quad X_2=261,\qquad
 X_{j+3}=-X_{j+2}+2X_{j+1}+8X_j .
\]
Then one such number is
\[
 \boxed{N=2^{332192811}-X_{166096399}^{\,2}.}
\]
The prefix is \(++++-\), followed by \(166096399\) plus signs,
then the mirror of that half-word. Its prefix vector is
\((3,7,9,3)\). Here \(X/2^{166096404}\) is about 0.07325223526.

The [extended sieve](../pal-collide/proof.md) subsequently found the
factor **2,829,889** for this example. It eliminated 20 of the 82
original entries and left **62** through \(2^{27}\).

Primitivity means the three trailing coordinates of the **full**
word have gcd one. A primitive word provides a modular root
and forces all prime divisors to be \(1,7\bmod16\) by the
[root correspondence](../pal-isolate/proof.md) and
[splitting calculation](../palindrome/proof.md). Several distinct
primitive words can still have the same index, in which case the
number is composite. These candidate records leave primality and
the probability of finding a prime unmeasured.

## A prefix determinant controls the full gcd

Use the matrices \(A_s,R,Q\) and initial vector \(v_0\) of the
[decoder](../pal-isolate/proof.md), in particular
\(Q=\operatorname{diag}(1,1,2,4)\) and \(S=Q^{-1}R\).
For a prefix of length \(r\) with product \(A\), let
\(v=A v_0=(a,b,c,d)^\top\). Define
\[
 L v=\binom{u}{w}=\binom{a+c}{b-c+2d},\quad
 D=\begin{pmatrix}1&1\\1&-1\end{pmatrix},\qquad
 \Delta=u^2-2uw-w^2 .
\]
Write \(j\) for the number of plus signs appended to the prefix,
so \(h=r+j,\ p=2h+3\). With \(B=A_+^2\), the full palindrome
ends at \(A^* B^j v\), where \(A^*=R^{-1}A^\top R\).
Its first coordinate is
\[
 X_j=v^\top R B^j v/8. \tag{1}
\]
Let \(g\) be the gcd of the remaining three. Direct multiplication
gives \(L A_+=D L,\ L S=2D L,\ D^2=2I\).
For each odd \(q>0\) we have
\[
 q\mid g\quad\Longleftrightarrow\quad
 2^{r+3} B^j v\equiv X_j S v\pmod q. \tag{2}
\]
Indeed \(A^\top Q A=2^r Q,\ S^2=8I,\ R e_1=Qv_0\), so
\((A^*)^{-1}e_1=2^{-r-3} S v\). Applying \(L\) to (2) gives
\(2^{r+j+3}Lv\equiv 2X_j D Lv\). Taking the determinant with
\(D Lv\) eliminates \(X_j\), proving \(g\mid\Delta\) since the
coordinates are odd.

When \(\Delta\ne0\), put \(\delta=\operatorname{odd}(|\Delta|)\),
removing all factors of two. Then the exact selector is
\[
 g=\gcd\bigl(\delta,\ \text{entries of }2^{r+3}B^jv-X_j Sv\bigr).
 \tag{3}
\]
In particular \(\delta=1\) suffices for every \(j\).
Appending a plus sign multiplies \(\Delta\) by \(-2\), so increasing
the prefix length this way preserves the condition.
At length 12, the sole zero determinant in exhaustive enumeration
has prefix \(--\) followed by ten plus signs. Its middle vector
after the initial two minuses and all intervening pluses satisfies
\(Lv=0\), so it has form \((a,-a-2d,-a,d)\). The final two
minuses give the trailing triple \((-s,s,-s)\), \(s=a+2d\),
and \(N=7s^2\). At both tested heights \(s\bmod65537\) excludes
\(s=\pm1\).

The norm \(v^\top Qv=2^{r+3}\) bounds the bit size of \(\delta\)
by \(r+O(1)\). The matrix identity \(B^3=-B^2+2B+8I\), checked
by multiplication, gives the displayed recurrence for every prefix.
Binary powering in the cubic quotient modulo \(\delta\) evaluates
(3) using \(O(\log(j+1)+1)\) operations at this small precision.
The same power coefficients modulo a trial prime serve every prefix
of the chosen length.

## Generating all prefixes with \(\delta=1\)

For \(r\ge2\) the admissible signed vectors have residues
\((-1)^r(1,1,-1,1)\bmod4\), so \(u,w\) are divisible by 4.
Substitute \(c=u-a,\ b=w+c-2d\) in the norm and complete the
square. With
\[
 x=7a-5u-w,\qquad y=7d-(u+3w)/2
\]
the equation is
\[
 \boxed{x^2+xy+2y^2=49\cdot2^{r+1}
       -\frac74(5u^2+2uw+3w^2).} \tag{4}
\]
The positivity bound \(5u^2+2uw+3w^2\ge2(u^2+w^2)\)
gives \(u^2+w^2\le(7/2)2^{r+3}\).

Now \(\Delta=(u-w)^2-2w^2\). Its absolute value is a power of
two exactly when
\[
 u-w+w\sqrt2=\pm(\sqrt2)^e (1+\sqrt2)^n,\qquad
 e\ge0,\quad n\in\mathbf Z.
\]
Indeed divisibility of the norm by 2 forces the rational coefficient
to be even, so division by \(\sqrt2\) stays integral. Iterate until
the quotient is a unit and use the fundamental unit \(1+\sqrt2\).
Both real embeddings on the left have absolute value below
\(2^{(r+8)/2}\) by Cauchy-Schwarz and the positivity bound.
Because \(1+\sqrt2>2\), it suffices to take
\(e+2|n|\le r+7\). There are \(O(r^2)\) signed pairs to examine.

The left side of (4) is the norm in
\(\mathbf Z[\omega]\), \(\omega=(1+\sqrt{-7})/2\).
This ring is norm Euclidean. For a complex quotient first round
the coefficient of \(\omega\), then round the remaining real part.
The error norm is at most \(7/16+1/4<1\).
For a positive right side, factor it. Primes \(3,5,6\bmod7\)
are inert and require even exponent. The prime 7 is ramified.
For each split odd prime \(q\) take a root of \(Z^2-Z+2\bmod q\)
using a square root of \(-7\), and a Euclidean gcd of \(q\)
and \(\omega\) minus that root. The gcd generates one prime over
\(q\). The prime 2 splits with generator \(\omega\).
Distribute each split exponent between the two conjugate factors
and include the two unit signs. This gives every pair \(x,y\).
The zero right side has just the zero pair.
Undo the substitutions, retaining integral \(a,d\) and checking
the four signed residues. The word bijection recovers every
corresponding prefix exactly once.

At \(r=56\), all inputs to integer factorization have at most
63 bits. The method replaces \(2^{56}\) trials by 2,634 signed
instances of (4), including both overall signs. Its general cost
includes factoring the \(r+O(1)\)-bit inputs and enumerating
their norm representations. The \(O(r^2)\) bound is on the
initial Pell pairs.

## Size, distinctness and trial division

The matrix \(B/2\) is orthogonal in the \(Q\)-metric.
Equation (1) gives
\[
 X_j/2^h=\frac{v^\top R (B/2)^j v}{2^{r+3}} .
\]
For a rigorous interval, the code uses binary powering from the
high bit with 128 fractional bits. Every matrix multiplication
rounds entries down. An entrywise error below \(2^{-128}\) has
\(Q\)-operator norm at most \(8\cdot2^{-128}\) by the Frobenius
bound and the metric's condition number. For current error
\(\epsilon<1\), squaring contributes at most
\(2\epsilon+\epsilon^2\le3\epsilon\) before rounding. Multiplying
by the exact \(B/2\) preserves the error before its rounding.
The program bounds this recursion at every requested power.
Because \(\|S\|_Q=\sqrt8<3\) and \(v^\top Q v=2^{r+3}\),
the normalized index error is below \(2^{-64}+2^{-128}\)
including the final scalar rounding.

Retain intervals wholly inside \(|X_j/2^h|\le\sqrt3\).
Then \(5\cdot 2^{2h}\le N=2^{2h+3}-X_j^2<2^{2h+3}\).
The size checks use rational bounds for
\(\log_2(10)=3+\log(5/4)/\log2\) from 24 terms of the positive
atanh series with the geometric tail bound.
Disjoint absolute intervals certify distinct candidate values.
For each odd trial prime \(q\), a divisor would require
\(X_j^2=2^p\bmod q\), hence \(q\equiv\pm1\bmod8\).
The sieve evaluates the cubic recurrence for those 41,003 primes
and excludes the others by that necessary condition.

## Recorded checks

| Prefix length | Exponent \(p\) | Primitive by (3) and exceptional check | \(\delta=1\) | Size retained among \(\delta=1\) | Survivors through \(2^{20}\) |
|---:|---:|---:|---:|---:|---:|
| 12 | 332192807 | 3,886 | 87 | 37 | 7 |
| 12 | 332192811 | 3,876 | 87 | 40 | 7 |
| 56 | 332192811 | restricted generation | 1,591 | 683 | 82 |

The first row concerns exactly 100,000,000 digits.
The last two rows concern exactly 100,000,001 digits, and the
seven short-prefix survivors of the middle row recur among the 82
after extending the prefixes by plus signs.

The [selector](selector.py) compares (3) with 3,006 direct gcds
and checks 42 zero-determinant cases.
[Short outputs](selector.json) include the initial recurrence triples.
The [Pell program](pell.py) compares every generated prefix vector
with brute force through length 12. At length 56 it checks each
inverse word and independently reapplies the original single-step
matrix to all 82 survivors modulo the product of 353 sampled primes.
The [large outputs](pell.json) specify all selected numbers by
prefix, common suffix length and initial triple.

~~~sh
nice -n 19 python3 -B selector.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B pell.py
~~~
