# Signed multiquadratic norms for prime generation

A degree-eight norm forces three simultaneous quadratic residue conditions
and admits an exact base-seven primality test. At the first two prize-size
exponents in the tested class the results are as follows.

| b | Decimal digits | Prime divisors through 65,536 |
|---:|---:|---|
| 41,524,102 | 100,000,006 | 23 and 15,121 |
| 41,524,105 | 100,000,013 | None found |

The second candidate remains unresolved. Its direct binary test still
requires 332,192,851 squarings and 11 further modular multiplications.
Increasing the number of independent radicals runs into two specific
limits. Certain small radicands force a divisor of every candidate, and
the binary part of the certificate falls below the cube threshold from
degree sixteen onward under the size assumptions below.
[Replay](grid_normdegree.py) · [Related sampling experiment](grid_norm_sampling.md)

## A simultaneous split with an exact test

Put \(X=2^b\) and take the norm over \(\mathbf Q(\sqrt2,\sqrt3,\sqrt{-5})\).
Multiplying over the eight choices of signs gives
\[
 N=F(X)=\operatorname{Norm}(1+X(\sqrt2+\sqrt3+\sqrt{-5}))
      =1+152X^4+1920X^6+5776X^8 .
\]

Every prime divisor is **1, 23, 47 or 49 modulo 120**. In fact at each
prime q in those classes F has exactly eight distinct roots, and at
every other prime it has zero. Direct substitution treats 2, 3, 5 and 7.
For any other prime, a root makes a signed radical sum equal to
\(-1/X\) in the residue field. Frobenius reverses exactly the nonsquare
terms. Their sum must vanish. One term cannot vanish, two would require
two radicands equal modulo q, and all three would make the original sum
zero. So all three radicands are squares. Quadratic reciprocity gives
the stated classes. Conversely at such primes the eight sums are distinct
and nonzero. A collision would again give a vanishing subsum. The
three-term case can occur only at a divisor of the leading coefficient
\(5776=2^4\cdot19^2\), outside these classes.

Thus the restricted primes carry eight roots each. The mean number of
roots per prime tends to one by equidistribution of primes among the
32 reduced classes modulo 120. This concerns the polynomial on all
residues. Powers of two can sample these residues unevenly.

For \(b\ge4,\ b=1\bmod3\),
\[
                N\text{ prime}\quad\Longleftrightarrow\quad
                7^{(N-1)/2}=-1\bmod N .
\]
Indeed \(N=3\bmod7\) and \(N=1\bmod4\), so the forward direction follows
by reciprocity. Put \(L=8X^4\), the exact two-part of \(N-1\). If the
test passes, the order of seven modulo each prime divisor contains L.
A composite would therefore have the form
\(N=(1+Lu)(1+Lv)\) with positive integers u,v. Since \(N<91L^2\),
\(u+v\le uv+1\le91\). But
\[
                 (N-1)/L\bmod L = 19+240X^2+2X^4
\]
is strictly between 91 and L. This contradicts the required sum.

The replay evaluated the norm independently by successive relative norms
for the first eleven exponents. It verified the exact root counts at
all 168 primes through 1,000. The base-seven test agreed with FLINT on
the 100 exponents \(4,7,\ldots,301\), with primes at 7 and 274. The
smaller prime is 416,213,107,453,175,267,329. At target size interval
arithmetic bounded the digit counts and small residues supplied the
table. The exponent in the final power is
\(2888\cdot2^{8b}+960\cdot2^{6b}+76\cdot2^{4b}\), with twelve set bits.

## A sharp forced divisor for the first t primes

Take the first t rational primes \(p_j\), arbitrary signs
\(s_j=\pm p_j\), and arbitrary integer coefficients \(c_j\) coprime
to five, including independent powers of two. Form
\[
         N=\left|\operatorname{Norm}\left(1+\sum_j c_j\sqrt{s_j}\right)\right|
\]
in the degree \(2^t\) field. The independent squareclasses allow all sign
choices in the norm. For **every \(t\ge10\)**, \(5^{10}\mid N\).
At \(t=22\) the exact minimum valuation is **71,610**.

In the unramified quadratic extension of the 5-adic field all the
unit radicands have square roots. For any fixed signs at these roots
write \(U=1+\sum_{p_j\ne5}\epsilon_j c_j\sqrt{s_j}\). Multiplying the
two choices at five gives \(U^2-s_5c_5^2\), where the subscript 5 here
denotes the term at the prime five. Its valuation is exactly one if
U reduces to zero and zero otherwise, since U has integral valuation.
Thus the valuation of N counts sign choices giving zero modulo five.

Use the basis \(1,\sqrt2\) over \(\mathbf F_5\). Primes \(1,4\bmod5\)
give real terms and primes \(2,3\bmod5\) give terms along \(\sqrt2\).
In each direction the terms have weights 1 or 2 up to sign. Count
the sign sums giving \(-1\) in the first direction and zero in the
second, then multiply. All weight assignments are attainable by the
signs of the radicands alone, since changing a radicand's sign
multiplies its root by two modulo five up to sign. One may even take
all \(c_j=4\).

| t | Group sizes | Minimum first count | Minimum second count | Minimum valuation |
|---:|---:|---:|---:|---:|
| 9 | 2, 6 | 0 | 10 | 0 |
| 10 | 3, 6 | 1 | 10 | 10 |
| 22 | 9, 12 | 93 | 770 | 71,610 |

The five-entry count vector starts at the point mass at zero. Each
weight r replaces entry j by the sum at \(j-r,j+r\) using the old
vector. The replay minimizes over every possible number of twos and
verifies the first two minima with direct relative norms. For larger
t, three first-direction terms already cover every nonzero residue,
and four cover all residues. Six second-direction terms cover every
residue at least seven times, so seven or more cover each at least
fourteen times. This proves the uniform statement beyond the table.

## Arbitrary selection from the primes below 100

Select **any sixteen or more** distinct primes up to 97, choose their
signs freely, and now take a common coefficient \(X=2^b\).
The resulting norm has a prime divisor among 3, 5 and 7.

At five there are only ten available first-direction primes, so at
least five second-direction terms occur. Avoiding five therefore
requires at most two first-direction terms. At least thirteen of the
fourteen available second-direction primes must be used.

At three the nonzero weights in each direction are all one up to
sign. Any nonempty first group attains the nonzero target. The
second group attains zero unless it has exactly one member. To avoid
three, either orient every unramified radicand to be \(-1\bmod3\),
or orient all but one to be \(1\bmod3\).

Among the fourteen second-direction primes at five omit 3 and 7.
The remaining twelve, signed to be one modulo three, are
\[
       -2,13,-17,-23,37,43,-47,-53,67,73,-83,97 .
\]
Modulo seven these give **two copies of every nonzero residue**.
The same holds with all signs reversed. After the one possible omission
and one possible sign change, each of the two directions at seven
retains at least four of the six original weights \(1,1,2,2,3,3\) up
to sign. Any four have sign sums covering the entire field, checked
over the six possible multisets. Multiplication by the common X
preserves coverage. Both directions therefore attain their targets,
forcing seven.

At fifteen radicals the signed list
\[
       -3,7,-17,-23,37,43,-47,-53,67,73,-83,-97,-5,-11,-41
\]
with \(X=2\) has norm 79 modulo 105 by direct relative norms. It avoids
all three obstructions, which establishes sharpness for these primes.

## Degree versus the known binary part of N minus one

Let \(\alpha=\sum_{j=1}^t\sqrt{s_j}\) for independent nonzero integer
squareclasses with \(|s_j|\le2^{16}\), \(4\le t\le23\), \(D=2^t\).
Use \(X=2^b,\ b\ge32\), and suppose
\(N=|\operatorname{Norm}(1+X\alpha)|\) has at least 100 million digits.
Then
\[
                         2^{3\nu_2(N-1)}<N .
\]
This limits the proof supplied by the known binary part alone. The
argument permits square factors within the radicands. With at least
one negative radicand and \(N<2^{332200000}\), the upper limit on t
follows from the size bound below.

Let \(S=\sum s_j,\ R=\sum s_j^2\). The signed norm as a polynomial
in X is even. Its second and fourth power traces are \(DS\) and
\(D(3S^2-2R)\) by sign averaging. Newton's identities give quadratic
coefficient \(-DS/2\), and when S vanishes the quartic coefficient
is \(DR/2\ne0\). The first nonzero coefficient after the constant has
magnitude below \(2^{59}\), so higher powers of X cannot cancel its
binary valuation. A negative signed norm gives \(\nu_2(N-1)=1\).
Otherwise \(\nu_2(N-1)<4b+59\), improved to \(2b+59\) when S is nonzero.

If a radicand is negative, the purely imaginary part
\((\alpha-\bar\alpha)/2\) is a nonzero algebraic integer. At each
embedding the absolute value of \(1+X\alpha\) is at least X times
the absolute value of this part. Multiplication gives \(N\ge X^D\).
Since \(D\ge16\), the claim follows.

If all radicands are positive, \(S>0\). For \(b\le13\cdot2^{22}\)
the bound \(2b+59\) suffices directly at 100 million digits. For larger
b, each conjugate of \(\alpha\) has absolute value below \(2^{13}\).
They come in opposite pairs and their product has absolute value at
least one, so each has magnitude at least \(2^{-13(D/2-1)}\). Thus
\(X|\sigma\alpha|\ge2\) for each embedding and
\(N\ge(X/2)^D\). This again suffices. The replay verified 24 exact
norm valuations, including two cancellations of the quadratic term.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_normdegree.py
~~~
