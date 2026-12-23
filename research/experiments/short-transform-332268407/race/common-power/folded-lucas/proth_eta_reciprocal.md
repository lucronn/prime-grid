# Exact denominators of smooth inverse sums

On the full rough [inverse graph before the product cutoff](proth_eta_radix.md),
replace the dyadic weights by \(a^{-s},b^{-s}\) for a positive integer
\(s\). The reduced denominator of the resulting positive sum needs
**more than \(s\,2^{166096383}\) bits**. This also holds after including
the nonnegative moment numerators below. The bound concerns materializing
an exact rational. Rounded output, modular evaluation, implicit expressions
and sums restricted to small product quotients remain open.
[Lightweight checks](proth_eta_reciprocal.py)

## The graph and the denominator

Put \(m=332192807,\ W=2^m,\ A=2^{166096418},\ Y=2^{30}\).
Use \(\bar x\) for an inverse modulo \(W\).
Sum over all pairs
\[
 Y<a<A,\qquad Y<b<W,\qquad ab=1\bmod W,\qquad ab=2\bmod3,
\]
where both operands have no prime divisor through \(Y\). Consider
\[
 S_s=\sum_{a,b}\frac{c(a,b)}{(ab)^s}.
\]
Take \(c=1\), or use \(c=[w_{d(a)}a^j]_p[b^j]_p\) with
\(p=469762049,\ j\ge0,\ d(a)=\lfloor\log_2(\lfloor\log_2 a\rfloor/30)\rfloor\),
integer representatives in \([0,p)\) and \(w_{22}\ne0\bmod p\).

We prove below that **more than \(A2^{-62}\) primes** \(q\) in
\((A/2,A)\) occur as first operands. For each such \(q\), every
product on the graph divisible by \(q\) has the same value \(n\).
Indeed \(ab=1+Wh\) with \(0<h<A,\ h=2\bmod3\), and divisibility
fixes \(h\bmod q\), hence \(h\bmod 3q\). The interval is shorter
than \(3q\).

The numerator combined at \(n\) is positive, since the pair
\((q,\bar q)\) contributes and \(p\le Y,\ d(q)=22\).
It is less than
\[
 2^{58}\tau(n)\le 2^{58+\lfloor(m+166096418)/30\rfloor}
   =2^{16609698}<q .
\]
Here \(n<WA\), and every prime factor exceeds \(2^{30}\).
All other products are units at \(q\). Consequently
\(v_q(S_s)=-s v_q(n)\le-s\). Each qualifying prime adds at least
\(s\log_2 q>s\,2^{27}\) bits to the logarithm of the denominator,
giving the stated bound.

## An explicit reciprocal exponential-sum estimate

Write \(e_W(t)=\exp(2\pi i t/W)\) and set
\[
 U=2^{55000000},\qquad H=2^{46200000},\qquad V=1000000.
\]
For an interval of length at most \(X\), \(U\le X\le A\), one
residue \(\epsilon=\pm1\bmod6\) and \(v_2(c)<2V\), we claim
\[
 \left|\sum_{x\text{ in interval},\ x=\epsilon\bmod6}
                    e_W(c\bar x)\right|\le X\,2^{-15000}. \tag{1}
\]

Split the inputs into chains \(x=x_0+3Ht\) modulo \(3H\).
Each chain has at most \(P=\lceil X/H\rceil\) entries. The exact
geometric expansion
\[
 c\bar x=c\bar x_0\sum_{j=0}^{7}(-3H\bar x_0t)^j\bmod W
\]
ends here because \(W\mid H^8\). After division by \(W\) the
degree-seven polynomial has leading coefficient \(\alpha\) with
reduced denominator \(Q=2^{8792807-v_2(c)}\le P\).

For the chain sum \(S\), six Weyl differences give
\[
 |S|^{64}\le(2P)^{57}
 \sum_{|h_1|,\ldots,|h_6|<P}
    \min\left(P,\frac1{2\|7!\alpha h_1\cdots h_6\|}\right), \tag{2}
\]
with distance to the nearest integer and value \(P\) at a pole.
Indeed squaring a sum and grouping pairs by their difference
produces sums on intersected intervals. Before each further squaring
apply Cauchy–Schwarz over the shifts already present. After \(j\)
steps the exponent of \(2P\) is \(2^j-j-1\). The final phase is
linear, giving the geometric bound.

Count shifts relative to \((2P)^6\). The fraction with one of the
first five \(h_i\) divisible by \(2^V\), including zero, is at most
\(5(2^{-V}+1/(2P))<2^{-999997}\).
Otherwise the denominator \(q'\) of \(7!\alpha h_1\cdots h_5\)
lies between \(2^{1790000}\) and \(P\), since \(v_2(7!)=4\).
Over a full period in \(h_6\) the sum of the minima in (2) is at
most \(P+q'(1+\log q')\) by the harmonic sum bound. At most
\(3P/q'\) periods cover the shifts. Dividing by \(2P\) and then
by \(P\) gives at most
\[
 \frac32\left(\frac1{q'}+\frac{1+\log q'}P\right)<2^{-1700000}.
\]
Thus (2) is bounded by \((2P)^{63}P\,2^{-999996}\), giving
\(|S|\le P2^{-15600}\). Since \(3HP\le6X\), (1) follows.

## Restriction to primes

For \(I=(A/2,A)\), \(\epsilon=\pm1\bmod6\) and \(v_2(c)<V\),
we now show
\[
 \left|\sum_{\substack{q\in I\ {\rm prime}\\q=\epsilon\bmod6}}
       (\log q)e_W(c\bar q)\right|\le A2^{-7300}. \tag{3}
\]
Use Dirichlet convolution, with \(\mu\) the Möbius function,
\(\Lambda\) the von Mangoldt function and \(\mathbf1(n)=1\).
Vaughan's identity in the required form is
\[
 \Lambda=\mu_{\le U}*\log
 -\mu_{\le U}*\mathbf1*\Lambda_{\le U}
 +\Lambda_{\le U}
 +\mu_{>U}*\mathbf1*\Lambda_{>U}.
\]
Substitute \(\log=\mathbf1*\Lambda\) and use that
\(\mu*\mathbf1\) is the convolution identity to verify it.

In the first two sums, fixing the short factors leaves one interval
of length at most \(X=A/d\), where their product \(d\le U^2\).
The residue condition forces each factor to be a unit modulo 6,
so it fixes the remaining residue and multiplying the frequency by
\(\bar d\) preserves its valuation. Since \(A\ge U^3\), (1) applies.
Partial summation for the logarithm costs at most \(2\log A\).
Together the first two sums are bounded by
\[
 A2^{-15000}\log A\left(2(1+\log U)+(1+\log U)^2\right)
 <A2^{-14900}.
\]
The term \(\Lambda_{\le U}\) vanishes on \(I\).

In the last convolution write \(xy\in I\) with \(x,y>U\),
coefficients \(\mu(x)\) and
\((\mathbf1*\Lambda_{>U})(y)\le\log A\). Fix one of the two
residue splits modulo 6 and \(R\le x<2R\) with \(R\) dyadic.
Put \(D=A/R\), so \(R,D\ge U\) on every nonempty block.
Cauchy–Schwarz over \(y\) bounds the squared block sum by
\[
 D(\log A)^2
 \sum_{x,x'}\left|
 \sum_{y\in I(x,x')\text{ in its residue}}
 e_W\left(c(\bar x-\bar x')\bar y\right)\right|.
\]
The intersected interval for \(y\) has length at most \(D\).
At most \(R^2 2^{-V}\) ordered pairs have \(x=x'\bmod2^V\),
by counting on the entire dyadic interval. Use \(D\) for these.
For every other pair \(v_2(\bar x-\bar x')=v_2(x-x')<V\),
so (1) gives \(D2^{-15000}\). The block sum is at most
\(A(\log A)2^{-7499}\). There are fewer than
\(2(1+\log_2 A)\) blocks including both residue choices.
Removing higher prime powers costs at most
\(\sqrt A(\log A)\log_2 A\), proving (3).

## Roughness of the inverse

Let \(\Theta=\sum_{q\in I\ {\rm prime}}\log q\).
For any product \(d\) of distinct primes from \([5,Y]\), the
logarithmically weighted count of primes \(q\in I\) satisfying
\(q\bar q=2\bmod3\) and \(d\mid\bar q\), with the canonical inverse
in \([1,W)\), differs from \(\Theta/(3d)\) by at most \(A2^{-7200}\).

Indeed for fixed \(q\bmod6\) the inverse is required to lie in one
progression modulo \(L=3d\). Its indicator on \([0,W)\) has normalized
Fourier coefficient at zero within \(1/W\) of \(1/L\). At nonzero
frequency \(c\) its absolute value is at most
\(1/(2|cL|_W)\), where \(|\cdot|_W\) is the least absolute residue,
by summing a geometric progression. As \(L\) is odd, their sum is
at most \(1+\log W\), and the part with \(2^V\mid c\) is at most
\(2^{-V}(1+\log W)\). Apply (3) to the other frequencies and the
trivial \(A\log A\) bound to this last part. Combining both residues
gives the claimed error since \(1+\log W<2^{28}\).

For completeness, \(\Theta>A/5\) follows from the central binomial
coefficient. The elementary bound \(\sum_{q\le x}\log q\le x\log4\)
over primes follows by induction. At \(x=2k+1\) primes in
\((k+1,2k+1]\) divide \(\binom{2k+1}{k}\le2^{2k}\), and even
integers above two add no prime. Now
\[
 A\log2-\log(A+1)\le\log\binom A{A/2}
 \le\sqrt A\log A+(A/3)\log4+\Theta .
\]
Primes up to \(\sqrt A\) each contribute at most \(\log A\) by the
factorial valuation formula. Larger primes occur at most once, and
none in \((A/3,A/2]\) occur.

Truncate inclusion-exclusion after 127 primes for a lower bound.
The main factor multiplying \(\Theta/3\) is at least
\[
 \prod_{5\le q\le Y,\ q\ {\rm prime}} (1-1/q)
      -\frac{21^{128}}{128!}
 \ \ge\ 4/Y-2^{-128}>2^{-29}.
\]
The error in the independent product is bounded by the next elementary
symmetric sum since \(\sum 1/q\le\log Y<21\). The product bound
uses every integer from 5 to \(Y\). The distinct moduli \(d\)
are at most \(Y^{127}=2^{3810}\), so the total progression error
is at most \(A2^{-3390}\). The resulting prime log sum exceeds
\(A2^{-34}\), giving more than \(A2^{-62}\) primes.
Each inverse is odd, coprime to 3 and above \(W/A>Y\), so all
these primes occur on the stated graph.

## A different obstruction for the complete cotangent sum

For even \(s\ge4\), take \(M=3W,\ z=1\bmod W,\ z=2\bmod3\) and
\[
 U_s(a)=(M/\pi)^s\sum_{k\in\mathbf Z}(a+kM)^{-s},\qquad
 C(z)=\sum_{a\bmod M}^{*}U_s(a)U_s(z/a).
\]
This variant includes both signs and all translates of each unit.
Differentiating the [cosecant expansion](https://dlmf.nist.gov/4.22.E4)
gives \(U_s(a)\) as a rational polynomial in \(\cot^2(\pi a/M)\).
Thus \(\zeta_M\mapsto\zeta_M^t\) sends \(C(z)\) to \(C(zt^2)\).
There are \(W/8\) square translates, precisely residues 1 modulo 8
and 2 modulo 3. Odd square roots lift one bit at a time by adding
\(2^{k-1}\) to toggle the square bit at position \(k\ge3\).

Across these translates the signed products are \(n=17\bmod24\)
and \(-n\) with \(n=7\bmod24\), \(n>0\). After removing the common
normalization each contributes \(2\tau(n)n^{-s}\).
The product \(-7\) alone outweighs all others since
\[
 \frac{\sum_{n\ge17}2\tau(n)n^{-s}}{4\cdot7^{-s}}
 \le\frac{64(7/16)^s}{s-3/2}<1 .
\]
This uses \(\tau(n)\le2\sqrt n\) and an integral from 16.
In the matrix of Galois images of the \(W/8\) translates, each row
and column contains the dominant entry once. Permuting columns makes
it strictly diagonally dominant. Hence the translates are linearly
independent over the rationals and the normalized sum has exact
degree \(W/8=2^{332192804}\). This rules out a rational formula
for that completion.

## Replay

Run `python3 -B proth_eta_reciprocal.py` with standard Python. It checks
the constants, the degree-seven inverse expansion and its six differences,
and the convolution identity with integer weights on primes. Direct
fraction arithmetic at \(m=19,21,23\) verifies every predicted prime
valuation for both numerator choices, with 40, 54 and 42 qualifying
primes respectively. These finite examples check the valuation mechanism.
The lower count at prize size follows from the estimates above.
