# When whole Artin–Hasse factors can share one series

At the first eligible multiplier \(h=29\), **166,096,405**
weight-two factors can use one common power series through the
entire required precision. At least **18,392,010,115,057,729**
weight-three factors can use a second series. The input exponents
still differ. Combining the products and reading the required
coefficient remain open. [Proof checks and scaled expansions](proth_diffusion_gap.py)

These statements include the higher powers within each factor.
They matter already at \(m=11,h=29\), where the
[full leading product](proth_diffusion_joint.md) misses a prime.
At that input restoring any one of the first three weight classes
in full recovers the prime bit. The first possible weight-four
term is at \(15\cdot512=7680\), above the required degree 7,424.
At \(m=13,h=29\), restoring only the weight-two factors corrects
a false positive. Restoring both weights two and three with
the leading choice at weight one again gives a false positive.
These examples establish that the different corrections can cancel.

## Two exact valuations

Use \(w(n)\) for popcount, \(\nu\) for the two-adic valuation,
and the [logarithmic coefficients](proth_diffusion_ghost.md)
\[
 b_0=1,\qquad b_n=\sum_{j\equiv n\bmod 2,\ 0\le j\le n}
 4^j\binom{2n}j b_{(n-j)/2},\qquad
 a_n=8^{-w(n)}b_n,\qquad L(y)=\lim_{s\to\infty}a_{2^s y}.
\]
The earlier doubling and gap formulas give, for odd positive \(y\)
and \(0<u<2^r\),
\[
 \nu(a_{2^s y}-L(y))=5s+2,\qquad
 \nu(a_{u+2^r y}-a_u a_{2^r y})=r-\lfloor\log_2 u\rfloor .
\]
Every \(a_n\) is odd. For \(d=1+2^i y,\ i\ge1\), we obtain
\[
 \boxed{\begin{aligned}
 \nu(a_d/d-L(y))&=4i,\\
 \nu(L(d)/d-L(1)L(y))&=g(i),\qquad
 g(1)=4,\quad g(i)=i+4\quad(i\ge2).
 \end{aligned}}                                                    \tag{1}
\]

### Comparing the odd and even recurrences

Let \(m>0,\ s=\nu(m)\). The \(k\)-th term in \(a_{2m}\) is
\[
 D_k(m)=16^k\binom{4m}{2k}8^{w(m-k)-w(m)}a_{m-k}.
\]
The term at zero is \(a_m\). For \(k\ge1\),
\[
 \nu D_k(m)\ge4s+1+4k-3w(k)-4\nu(k).
\]
Indeed \(\nu\binom{4m}{2k}\ge s+1-\nu(k)\) and
\(w(m-k)-w(m)=\nu\binom mk-w(k)\ge s-\nu(k)-w(k)\).
For \(k=1\) the bound \(4s+2\) is exact, and for \(k=2\)
the same lower bound holds. For \(k\ge3\) the excess over \(4s\)
is at least six by \(w(k)+\nu(k)\le1+\lfloor\log_2 k\rfloor\).

The ratio of the corresponding term of \(a_{2m+1}/(2m+1)\)
to \(D_k(m)\) is
\[
 \frac{4m+1}{(2k+1)(4m+1-2k)}
 =1-\frac{4k(2m-k)}{(2k+1)(4m+1-2k)} .
\]
In the difference the zero term drops out. At \(k=1\) the
valuation increases by exactly two, at \(k=2\) by at least four,
and at every larger \(k\) by at least two. Thus \(k=1\) alone
attains \(4s+4\). Set \(m=2^{i-1}y\). Replacing \(a_{2m}\)
by \(L(y)\) costs valuation \(5i+2>4i\). This proves the first line.

### Comparing the limits

Write \(R(m)=a_{2m}-a_m=\sum_{k=1}^m D_k(m)\). Since \(a_1=1\),
\[
 L(d)-dL(1)L(y)=a_d-dL(y)
       +\sum_{s\ge0}\bigl(R(2^s d)-dR(2^s)L(y)\bigr).
\]
At \(s=0,k=1\), the difference equals
\[
 4d(4d-1)a_{d-1}-12d L(y)
     =16d(d-1)L(y)\pmod{2^{5i+4}} .
\]
Here \(d\) is odd and \(d-1=2^i y\). This term has exact
valuation \(i+4\).

For all \(s\ge0\), put \(M=2^s,\ m=Md\). First consider terms
with \(k>M\). Put \(\ell=k-M,\ F=\lfloor\log_2\ell\rfloor\).
Subtracting \(\ell\) from \(2^{s+i}y\) gives
\[
 w(m-k)-w(m)\ge s+i-\nu(\ell)-w(\ell)-1\ge s+i-F-2.
\]
Thus \(\nu D_k(m)\ge 4k+3(s+i-F-2)\). At \(k=2\) this is
\(3i+2\) because \(M=1\). At \(k\ge3\) the bound is at least
\(3i+3\) since \(4k-3\lfloor\log_2(k-1)\rfloor\ge9\).
These bounds exceed \(\min(4i,i+4)\).

For \(s\ge1,\ 1\le k\le M\), the normalized shifts on the
paired terms are identical. Set \(u=M-k\). The gap formula or
the doubling estimate at \(u=0\) gives
\(\nu(a_{m-k}-a_u L(y))\ge i+1\). Its multiplier has valuation
at least \(4s+2\). Vandermonde's identity gives
\[
 \nu\left(\binom{4m}{2k}-\binom{4M}{2k}\right)
 \ge s+i+1-\lfloor\log_2 k\rfloor .
\]
After the shift \(4k+3(w(u)-1)\) this is at least \(i+6\).
For \(k=1\) use \(w(u)=s\), and for \(k\ge2\) use \(w(u)\ge0\).
The extra factor \(d-1\) on \(D_k(M)L(y)\) also gives valuation
at least \(i+4s+2\). Consequently the odd comparison alone gives
the minimum at \(i=1\), and the first even correction alone gives
the minimum at every \(i\ge2\). Division by odd \(d\) proves (1).

## Common whole factors

Let \(\mathcal E\) be the Artin–Hasse exponential, reduced
modulo two. With \(r=w(d)\), put \(z=x^{8^{r-1}}\). Then the
actual factor is
\[
       \phi_d=\mathcal E(z^d)^{-L(d)/d}.
\]
For two exponent choices differing at valuation \(v\), the
first coefficient at which the powers differ has degree \(d2^v\)
in \(z\). This follows by taking the quotient and using
Frobenius on a unit beginning \(1+z^d\).

**Weight two.** Put \(d=1+2^i,\ P=332192801\).
The required precision is through \(29\cdot2^P\) in \(z\).
Replace the power by \(-L(1)^2\). The first difference is
\((1+2^i)2^{g(i)}\). It lies above the target exactly for
\(i\ge166096401\). The last active index is \(P+4=332192805\).
Hence every factor on this interval is the same series
\(\psi_2(t)=\mathcal E(t)^{-L(1)^2}\) evaluated at \(t=z^d\).

**Weight three.** Put \(d=1+2^i+2^j,\ 1\le i<j\),
\(M=332192798\), and \(y=1+2^{j-i}\).
By (1), \(L(y)/y-L(1)^2\) has valuation strictly above \(j-i\).
Therefore \(\nu(L(y)-L(1)^2)=j-i\). Another application of (1)
gives
\[
 \nu(L(d)/d-L(1)^3)\ge\min(g(i),j-i).
\]
The common series \(\psi_3(t)=\mathcal E(t)^{-L(1)^3}\) at
\(t=z^d\) thus works through \(29\cdot2^M\) whenever
\[
                  j+\min(g(i),j-i)\ge M+5 .
\]
All pairs with \(j\le M+4\) are active, and larger \(j\) exceed
the target. For \(\lceil(2M+6)/3\rceil\le j\le M-1\) there
are \(3j-2M-5\) qualifying \(i\). For \(M\le j\le M+4\)
there are \(2j-M-6\) choices with \(i\ge2\), and \(i=1\) adds
one at each \(j\ge M+1\). The sum gives the stated lower bound
among 55,176,028,684,209,201 active pairs. Ties in the valuation
bound can permit additional indices.

The counts measure reuse of a series formula. Computing all
relevant coefficients of even one such series by dense expansion
is still infeasible at this precision. The
[common product calculation](proth_diffusion_template.md) studies
what can be recovered without expanding all the factors.

## One block across every binary weight

There is also a common representation that includes **all**
weights for odd \(d=1+Qv,\ v\ge1\), where
\(I=166096401,\ Q=2^I\). Work in \(z=x^8\) and use
\(P=2I-1=332192801\). Extend \(L(v)\) to even indices by
\(L(2v)=L(v)\). Define
\[
 \omega_v=-8^{w(v)-1}L(v),\qquad
 D(z,Y)=\prod_{v\ge1}\mathcal E(zY^v)^{L(1)\omega_v}.
\]
The product of the original factors on this block equals
\(D(z,z^Q)\) through degree \(29\cdot2^P\) in \(z\).
Indeed write \(v=2^t y\), \(y\) odd. In these units the original
power is \(-8^{w(v)-1}L(d)/d\). The difference from the new
power has valuation \(3(w(v)-1)+I+t+4\) by (1).
The first possible discrepancy therefore exceeds
\(2^{2I+4}>29\cdot2^P\). All later terms within every factor
are covered by the same comparison.

The block has at least \(2^{77068729}\) active factors.
For \(K=P-I+3\), every positive integer \(v\) of weight \(r\)
with \(v<2^{K-3r}\) has
\((1+Qv)8^{r-1}<2^P\). Including zero, the count is
\(\sum_r\binom{K-3r}r\) over \(4r\le K\), the number of
compositions of \(K\) with parts one and four. The recurrence
and the four initial ones give a lower bound \(\alpha^{K-3}\)
where \(\alpha^4=\alpha^3+1,\ \alpha>1\).
The replay verifies \(\alpha^{1000}>2^{464}\). Taking the floor
of the binary logarithm bound and removing zero gives the claim.

For the partial contribution with initial term \(z^3\) and every
other factor outside this block set to its constant, the required
bit at odd \(u\le29\) is exactly
\[
 [z^{u2^P-3}]\,D(z,z^Q)=
 \bigoplus_{\ell=1}^{\lfloor u/2\rfloor}
 [z^{\ell Q-3}Y^{uQ/2-\ell}]\,D(z,Y).
\]
Every monomial \(z^rY^s\) has \(0\le r\le s\). The equation
\(r+Qs=uQ^2/2-3\) first forces \(r=\ell Q-3\), then
\(s=uQ/2-\ell\), and the support bound gives this range.
The three indices \(5,21,29\) therefore request **26 bivariate
coefficients**. Each coordinate still has about 166 million
bits. Products involving nonconstant terms outside this block
shift the requested indices. The formula covers a partial sum.

For \(I=3,4,5,6\) the replay multiplies the original factors
directly and compares the bivariate sum at all 15 odd indices
from 1 to 29. All 60 comparisons pass. The active counts are
13, 18, 25 and 35, including factors of weight four for the
last two cases. The three requested bits give \(1,0,0\),
\(0,0,0\), \(0,0,0\) and \(1,1,0\) respectively.

### The four first sections share one unknown series

Let \(D_{ab}\) retain terms of \(D\) with the original exponents
\(r=a,\ s=b\bmod2\), respectively. For
\(\tau(t)=\sum_{i\ge0}t^{2^i}\) put
\[
 C=\tau(zY),\qquad H=\tau(z\tau(Y)^2).
\]
Then
\[
 \frac1D
 \begin{pmatrix}D_{00}&D_{11}\\D_{10}&D_{01}\end{pmatrix}
 =\begin{pmatrix}1+H\\ H\end{pmatrix}
   \begin{pmatrix}1+C&C\end{pmatrix}.                          \tag{2}
\]
In particular \(D_{00}D_{01}=D_{10}D_{11}\), and the three
ratios to \(D_{00}\) are explicit. The entries only require
\(\tau(t)^2+\tau(t)=t\) at the indicated arguments.

Separate even \(v\) from odd \(v\) in the product for \(D\).
Since \(\omega_{2v}=\omega_v\), the even part is \(D(z,Y^2)\).
An odd \(v>1\) has weight at least two, giving a factor with both
powers divisible by eight. The \(v=1\) factor is
\(\mathcal E(zY)^{-L(1)^2}\), whose odd terms are exactly that
factor times \(C\), by logarithmic differentiation. At even
indices the exponent \(L(1)\omega_v\) is odd exactly on powers
of two. So \(z\,\partial_z\log D(z,Y^2)\), interpreted as the
derivative divided by the unit, is
\(\sum_{i\ge1}\tau(zY^{2^i})=H\). Its odd-\(z\) part is
\(H D(z,Y^2)\). Multiplying the two parity decompositions proves
(2). The replay compares all four components through bidegree
\((31,31)\) and verifies the cross-product equality directly.
A recursive method still needs to compute the common component.

### Exact rank after further sections

The rank-one factorization in (2) extends to an exact rank
formula. Let \(q=2^b,\ b\ge1\), and put in row \(i\), column \(j\)
all terms \(z^rY^s\) of \(D\) with
\[
                  s-r=i\bmod q,\qquad s=j\bmod q.
\]
Keep the original exponents. Over the fraction field of the
binary bivariate series ring, the resulting matrix has rank
**exactly \(q/2\)**.

First divide out the \(v=1\) factor \(\psi_2(zY)\). Multiplication
by a series in \(zY\) leaves the row invariant and cyclically
convolves each row's columns with the same coefficients. This
operation is invertible for a unit since its inverse series
induces the inverse convolution. In the remaining product every
\(v\) is even or has \(w(v)\ge2\), so \(s\) is even. This gives
the upper bound.

Now every term has \(s\ge2r\). Keep the boundary \(s=2r\)
by replacing \(z^rY^s\) with \(X^r T^{s-2r}\) and setting \(T=0\).
On this cone the operation is a ring homomorphism, and the only
factor left is \(\psi_2(X)\) from \(v=2\). Row \(i\) can then
have a nonzero entry only at column \(2i\bmod q\).

Every residue of \(\psi_2(X)\) modulo \(q\) is nonempty. To see
this, take the single-factor expansion \(U(u)\) in the
[Witt calculation](proth_diffusion_template.md). Its coefficients
in the basis \((1+u)^i\) are exactly the \(q\) residue parts
of \(\psi_2\) divided by \(\psi_2\). Translating the Witt vector
\(\mathbf A\) by a constant \(c\) multiplies \(U\) by
\((1+u)^{\lambda c}\), by the logarithmic coefficients (4) there
with \(\mathbf S\) replaced by \(\mathbf A\). Since \(\lambda\)
is odd and all \(q\) translations occur, these parts are conjugate.
Their sum is one. Thus the first \(q/2\) rows and even columns give
a nonzero diagonal minor after boundary specialization. Its
determinant was already nonzero before specialization.

The replay directly multiplies the product with \(v=1\) removed
through \(s=1023\), checks every row for the support constraints,
and compares its boundary with 512 independently generated
coefficients of the single series. All residues occur at
\(q=2,4,8,16,32,64\), giving ranks \(1,2,4,8,16,32\).
For the full block at \(q=Q\) the rank is \(2^{166096400}\).
This concerns a simultaneous separation of all residue pairs.
The 26 requested coefficients occupy only 14 residue pairs,
\((Q/2-\ell+3,Q/2-\ell)\) for \(1\le\ell\le14\). The theorem
leaves a targeted calculation on these pairs open.

## Independent checks

A separate integer computation inverted
\[
 (1-16x)\left(\sum_{j\ge0}\binom{2j}{j}^2 x^j\right)^2
\]
through degree 520. The normalized coefficients agreed with the
recurrence modulo \(2^{16}\). The unreduced integers gave the
predicted 129 odd and 64 limit valuations. The odd check uses
\(a_{2(d-1)}\) in place of \(L(y)\), and the limit check uses
two doublings for each limit, so the available precision exceeds
each tested valuation. Additional 40-bit checks covered 256
pairs \((i,y)\). The 15 smaller weight-three counts agreed with
enumeration, and 1,698 complete scaled factors agreed through
the required precision. The two small prime and composite controls
also include all 24 combinations of partial and full weight classes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_gap.py
~~~

One low-priority M4 thread used 1.1787 CPU seconds in the script,
3.40 seconds elapsed and 47,448,064 bytes peak RSS. The run used
zero Colab or GPU time.
