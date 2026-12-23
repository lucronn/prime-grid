# One weighted coefficient for three prime searches

One **72-bit coefficient** and at most one final proof suffice for a
success bound above **51.036%** on three fresh affine lines, assuming
the exact coefficient is available for every draw. A second version
uses **64 bits** and a deeper screen for a bound above **50.119%**.
Both use a weighted sum of positions. Composite contributions vanish
except at prime powers, whose total probability here is below
\(2^{-110512927}\).

The [replay](grid_order_new_theta36_weighted.py) found a short rational
right side for a dilation equation. The direct solver still visits
more than \(2^{332192809}\) odd degrees at full size. On a reduced
example, forming the series alone took 6.008 ms versus 0.042 ms for
individual primality decisions. Efficient extraction remains open.

## A nonbinary signal

For odd d and \(b\ge2\), put
\[
 c_b(d)=\frac{d^{2^{b-1}}-1}{2^{b+1}}\pmod{2^b}.
\]
Odd squares are one modulo eight. Repeated squaring proves the
quotient is integral and gives
\(c_{b+1}=c_b+2^b c_b^2\) before reduction. Compute \(c_{72}\)
with 71 squarings modulo \(2^{145}\). Write \(c=c_{72}\).
Expanding the product of two powered inputs gives
\(c(de)=c(d)+c(e)\bmod 2^{72}\).

Let \(C(X)=\sum_{d\ {\rm odd},\, d>0}c(d)X^d\). Define F with zero
constant term by
\[
 F(X)+\sum_{d\ge3,\ d\ {\rm odd}}F(X^d)=C(X).
\]
The equation determines coefficients successively. Even coefficients
are zero. At an odd n the coefficient is
\[
 [X^n]F=\sum_{d\mid n}\mu(d)c(n/d)
 =\begin{cases}
 c(p)& n=p^e,\quad p\text{ prime},\ e\ge1,\\
 0&\text{otherwise}.
 \end{cases}
\]
Indeed \(\sum_{p^e\mid n,\ e\ge1}c(p)=c(n)\). Equivalently,
\(F=-\sum_{d\ {\rm odd}}\mu(d)c(d)X^d/(1-X^d)\).
This changes the binary mark's composite support from certain
prime-times-square labels to prime powers alone.

### A rational right side

The denominator of C can be taken to be **\((1-X^2)^{39}\)**,
with numerator degree at most 77. To verify this, expand the unreduced
\(c(2m+1)\) as a polynomial in m over the rationals. The coefficient
of \(m^j\) has two-adic valuation
\[
 j-73+v_2\binom{2^{71}}j=j-2-v_2(j)
 \qquad (1\le j\le 2^{71}).
\]
The identity follows from the odd binomial coefficients in row
\(2^{71}-1\). Terms below degree 40 disappear after 40 forward
differences. At \(j\ge40\) the valuation is at least 35, by checking
through 79 and using \(v_2(j)\le j/2\) thereafter.
The 40th difference of any integer monomial is a multiple of
\(40!\), as seen in the falling-factorial basis. Since
\(v_2(40!)=38\), the 40th difference vanishes modulo \(2^{72}\).

Thus the 39th difference is constant. Evaluating at zero by the
40-term alternating binomial sum gives zero modulo \(2^{72}\).
The 38th difference there is \(2^{70}\). The replay obtains the
numerator by multiplying the first 39 odd coefficients by
\((1-X^2)^{39}\) and truncating below degree 79. Only the right side
C has been reduced to this rational form.

## A 72-bit weighted position

Use the [affine sampler](grid_order_new_theta36_line.md#lines-and-queries)
with \(N=332192810,\ X_0=2^N,\ W=9699690,\ S=4Wq\),
\(K=\lceil X_0/S\rceil\). Draw q once. Draw three independent pairs
\((A,B)\) conditional on q, with A uniform in \([K,2K)\) and B
uniform in \([1,\lfloor K/(2^{18}L)\rfloor]\).
On each line use \(L=2^{24}-1\) labels
\[
 n_i=n_0+iH,\qquad n_0=1+2Wq+SA,\quad H=SB,\quad 0\le i<L .
\]
Every label is 13 modulo 24 and lies strictly between \(X_0\) and
\(3X_0\). For \(z=X^H\) define the reversed weight polynomial
\[
 J_L(z)=\sum_{i=0}^{L-1}(i+1)z^{L-1-i}
       =\frac{L-(L+1)z+z^{L+1}}{(1-z)^2}.
\]
Number the lines \(j=0,1,2\) and denote their respective last labels
by \(T_j\). Set \(T=\max_j T_j\). Request
\[
 [X^T]F(X)\sum_{j=0}^2 2^{24j}X^{T-T_j}J_L(X^{H_j})
       \pmod {2^{72}} .
\]
Read the first nonzero base-\(2^{24}\) digit from the low end.
If the first line containing primes contains just one, and no line
has a composite mark, this digit is
\(g(i)=(i+1)c(n_i)\bmod 2^{24}\) on that line. Earlier lines
contribute zero and higher lines cannot change the digit.

The map g permutes all \(2^{24}\) residues when extended by the
last unused index. Each \(c(n_i)\) is odd since \(n_i=5\bmod8\).
Since \(8\mid H\), the two labels at i and k agree modulo
\(2^{3+v_2(i-k)}\). Each successive squaring gains at least
one bit of agreement. Dividing by \(2^{73}\) leaves
\[
 c(n_i)-c(n_k)=0\pmod {2^{1+v_2(i-k)}}.
\]
Subtracting the codes now gives \(v_2(g(i)-g(k))=v_2(i-k)\)
for distinct indices in the domain. Recover i from low to high,
adding \(2^j\) when the current code disagrees at bit j. Zero
corresponds to the unused index. Try the
[order and discriminant certificate](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime)
at the selected position with a fresh uniform base. Return no
answer on proof failure or all-zero digits.

## A 64-bit version with survivor ranks

For \(\omega(d)\) the number of distinct prime factors, use the
ordinary Lambert series
\[
 I(X)=-\sum_{d\ge1}\mu(d)\omega(d)\frac{X^d}{1-X^d}.
\]
At \(n>1\) its coefficient is exactly one for a prime power and
zero otherwise. Sum over squarefree divisors of n and differentiate
\((1-z)^{\omega(n)}\) at one to obtain the identity.

Use \(L=14,200,000\), screen each of the three lines through
\(Y=2^{29}\) and discard any line with more than \(C_*=2,642,244\)
survivors. For retained lines let \(n_{j,r}\) be the label of the
rth survivor, counting from one. With \(B_*=C_*+1\), request
\[
 [X^T] I(X) \sum_{j=0}^2 B_*^j\sum_r r X^{T-n_{j,r}}
      \pmod {B_*^3}.
\]
Here \(B_*^3=18446724184312856125<2^{64}\). The first nonzero digit
gives a rank under the same single-prime condition on retained lines.
Skip any out-of-range answer. The screen and explicit rank selectors
are extra work compared with the three short rational selectors.

## Probability on a fresh draw

Take the [first two prime moments](grid_order_new_theta36_line.md#numerical-bounds)
conditional on good q. Write \(a=(W/\varphi(W))/\log X_0\),
\(a_-=a(1-2^{-26})\), \(a_+=a(1+2^{-58})\). For prime count P
on a raw line,
\[
 E P\ge La_-,\qquad E[P(P-1)]\le U=(La_+)^2(1+2^{-18})
                 (1.01064+2.003\cdot1.234/668).
\]
An unscreened line has exactly one prime with probability at least
\(p=La_- - U\), by \([P=1]\ge P-P(P-1)\).
The probability of two or more primes is at most \(b=U/2\).

For the deeper screen reduce p by
\[
 La_+\,0.002754+\frac{\lambda}{(C_*-\lambda)^2}+2^{-100},
 \qquad \lambda=1.11 L\cdot0.1634 .
\]
Here the [stride inflation estimate](grid_order_new_theta36_line.md#cost-of-discarding-an-oversized-line)
uses all primes above 10,000 in its tail and holds at this Y.
The first term covers a prime on a high-inflation line.
For other strides omit the screening primes dividing B, increasing
or preserving survivor count. On complete periods its mean and
variance are at most \(\lambda\) by the same pair expansion and
the [Mertens estimate](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
\(\prod_{19<p\le Y}(1-1/p)<0.1634\).

To use this argument beyond the length of a complete period, consider
one or two positions. Each remaining prime p forbids at most two
residues of A. Bonferroni through degrees 79 and 80 bounds the error
of replacing either joint probability by the complete-period value by
\[
 \frac{4^{80}}{80!}+\frac{81(2Y)^{80}}{K}<2^{-200}.
\]
Indeed the sum of forbidden proportions is bounded by twice the
logarithm of the inverse Mertens product above, less than four.
The 80th elementary symmetric sum bounds the gap of the ideal
truncations. Each intersection of j primes uses at most \(2^j\)
classes and there are at most \(Y^j\) choices. Centering at the
complete-period mean, the second moment changes by at most
\(4L^2 2^{-200}<2^{-140}\). Chebyshev gives the remaining two
loss terms. A retained line has the same primes as its raw line.

The lower bound for the first nonempty line to have exactly one
prime is \(p(1+s+s^2)\) with \(s=1-p-b\). Indeed conditional on q
the lines are independent. For true singleton and multiple rates
the formula is exact, increasing in the former and decreasing in
the latter by the first-return recurrence. The worst case counts
every multiple-prime line as a failed proposal.

At each fixed i and B, A runs over K distinct labels.
Composite prime powers here have exponent at least three. The
chance that even one appears among the raw positions is at most
\[
 2^{26}(N+2)2^{(N+2)/3-221243920}<2^{-110512927}.
\]
Subtract this and \(2^{-52}\) for the global q and witness losses.
The resulting bounds are 0.51036674678 and 0.50119808536.

## Exact elimination of powers on the original quartic grid

The [original grid](grid_order_new.md#grid-and-automatic-order) has
\(4096^2\) labels \(n=w^2-w+1,\ w=r^{2M},\ M=3^{13},\ r=uv\),
with \(u=11,\ v=47\bmod90\). Every prime divisor is one modulo
\(D=12M=19131876\) by the order of r. In this family **no label
is a composite prime power**.

Indeed n lies strictly between consecutive squares. As \(r=67\bmod90\),
\(v_3(n-1)=v_3(w-1)=14=v_3(D)\) by lifting the exponent.
Thus if n is a prime power its exponent cannot be a multiple of
three. Otherwise \(n=P^\ell\) for some prime \(\ell\ge5\), with
\(P>1\) a prime power and \(P=1\bmod D\).

In the Eisenstein integers \(\alpha=(2w-1+\sqrt{-3})/2\)
has norm n and is coprime to its conjugate, since their difference
has norm three and \(3\nmid n\). Unique factorization and
\((\ell,6)=1\) give \(\alpha=\beta^\ell\) after absorbing a unit.
Write \(\beta=(x+y\sqrt{-3})/2\). Then
\[
 1=y U_\ell,\qquad
 U_j=\frac{\beta^j-\bar\beta^j}{\beta-\bar\beta}.
\]
The Lucas recurrence with integer trace and norm gives integral
\(U_j\), so \(y=\pm1,\ x^2=4P-3\).
For odd j these are integer polynomials in P by
\(U_1=1,\ U_3=3P-3,\ U_{j+2}=(2P-3)U_j-P^2U_{j-2}\).

Put \(h=P-1\). At \(h=0\), choose \(x=1,y=1\), giving
\(\beta=e^{i\pi/3}\). For the expansion at zero take
\(\beta=e^{i\pi/3}+h-h^2+O(h^3)\). Thus
\[
 U_\ell(1+h)=\begin{cases}
 -1-\ell h+O(h^2),&\ell=5\bmod6,\\
 1-\ell(\ell-1)h^2/2+O(h^3),&\ell=1\bmod6.
 \end{cases}
\]
The omitted polynomial coefficients are integers. The value
\(\pm1\) must equal the constant term since \(h>2\) divides their
difference. In the first case \(D\mid h\mid\ell\), impossible.
In the second \(D\mid h\mid\ell(\ell-1)/2\), so \(2D\mid\ell-1\).
But \(P>D>2^{24}\) and \(n<r^{4M}<2^{53\cdot4M}\) give
\(\ell<53\cdot4M/24<2D+1\), a contradiction.

Consequently the coefficient at \(z=(n-1)/D\) of
\[
 -\sum_{a\ge0}\mu(1+Da)\omega(1+Da)
        \frac{X^a}{1-X^{1+Da}}
\]
is the exact prime indicator. Every divisor is one modulo D, so the
compression follows by writing \(n=(1+Da)(1+Db)\).
For the full grid, weights equal to one-based row-major index and
shifts to the maximum z recover a sole prime's position modulo D.
This takes a 25-bit residue. A second read with unit weights gives
the exact prime count since \(4096^2<D\). The calculation provides
no lower bound for the number of primes on this fixed list.

There is also a totient version for the
[40-bit survivors](grid_order_new_orbit.md#closing-the-orbit-under-the-three-involutions).
At the same z the coefficient of
\[
 \sum_{a\ge0}\mu(1+Da)\frac{X^{a+1+Da}}{(1-X^{1+Da})^2}
\]
is \(\sum_{d\mid n}\mu(d)(n/d-1)/D=\varphi(n)/D\).
It vanishes modulo D at every composite since two distinct prime
divisors each supply D in the totient. At a prime it equals z.
For \(r=\pm1\bmod8\), \(\gcd(z,D)=4\), otherwise it is two, by
\(v_2(w-1)=v_2(r^2-1)\) and the exact three-adic valuation above.
The earlier sweep counted 3,313,553 and 3,315,173 survivors in those
classes, both below \(D/4\). Give rank k within each class code
\(4k\) or \(4k-2\), respectively. Solve for a multiplier of z giving
that code modulo D. The two classes then have disjoint addresses.

## Checks

The replay checked 288 rational-series coefficients, including 32
random 160-bit indices, and inverted 512 independent full-width
addresses. At \(q=61,\ W=6,\ X_0=2^{15},\ L=7\), the reduced
dilation solver and integer divisor series agreed with independent
prime-power enumeration at all 46,483 odd degrees. The 69 lines use
a smaller stride denominator L to allow several strides. On 1,024
groups the weighted word recovered all 296 first singletons. Of
1,019 proposals, 416 gave base-two certificates. A separate rank
test with screen through 13 and capacity four recovered all 295
first singletons. The CPU times above are nine-run medians for
the reduced series alone and all 483 individual tests including
repeated labels.

The quartic checks cover 99 Lucas expansions, both compressed
series at five smaller inputs and 4,096 address calculations using
the actual grid factors modulo \(D^2\). The replay uses the class
sizes from the earlier sweep.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_weighted.py
~~~
