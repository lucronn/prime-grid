# Folding heat terms by multiplication and by complete orbits

The [heat kernel](proth_cm58thermal.md) has two distinct reductions
by known character values.

* Collect all natural-number multiples using primes through \(2^{24}\).
  At prize size the absolute tail past \(\sqrt{3n}/9\) still
  exceeds \(\sqrt{3n}/2^{82}\) on a prime, even for signed time
  mixtures with the large allowance below.
* Use multiplication modulo \(3n\). Complete orbits allow an exact
  collapse modulo four. The required decision on this family is
  whether **\(-1\) is a power of 3 modulo \(n\)**. A positive
  witness by ordinary powering needs an exponent of at least
  \(2^{332192806}\), the length scale of the existing Proth proof.

At \(n=59393\) the multiplicative symmetry of 3 compressed the
sine calculation to a \(29\times29\) matrix. Its \(+1\) space has
dimension 15. The multiplier 2 merges all 29 classes. Computing
the coefficients of those classes still used the full period.
[Single-thread replay](proth_cm58orbitheat.py)

## The exact orbit sum

Let \(S=2^u s,\ s=1\bmod6,\ n=1+58S^2,\ D=3n\), with \(u\ge1\).
Write \(\lambda(a)=(a/n)\) and \(\chi(a)=(a/3)\lambda(a)\).
For squarefree \(n\), the class number is
\[
 h(-D)=-D^{-1}\sum_{j=1}^{D-1}j\chi(j)
       =\sum_{\substack{1\le a<n\\a=1\bmod3}}\lambda(a).
\]
Indeed write \(j=a+kn,\ 0\le k<3\). Since \(n=2\bmod3\), the
three terms give \(\lambda(a)([a=1\bmod3]-1/3)\), and the
character sum is zero. On the unit group modulo \(D\), the
multiplier \(n+3\) has components \((-1,3)\) modulo \(3,n\)
and character one. It is available for free since \(n=17\bmod24\)
forces \(\lambda(3)=-1\).

Let \(o=\operatorname{ord}_n(3)\), necessarily even. Start any
unit cycle at \(a_0=t\), and write
\[
          3a_i=n f_i+a_{i+1},\qquad
          1\le a_{i+1}<n,\quad f_i\in\{0,1,2\}.
\]
These are the base-three digits of \(t/n\), with
\(a_{i+1}=f_i\bmod3\). The cycle contribution is
\[
                -\lambda(t)\sum_{i=0}^{o-1}(-1)^i[f_i=1].
\]

If \(-1\in\langle3\rangle\) then \(3^{o/2}=-1\bmod n\).
Since \(\lambda(-1)=1\), the half-period is even. The second
half replaces each \(f_i\) by \(2-f_i\). The first half has
an odd number of middle digits: their parity equals the parity
of the base-three integer
\((3^{o/2}t-(n-t))/n\), which is odd. Thus **every cycle
contributes two modulo four**.

Otherwise \(t\) and \(n-t\) start distinct cycles with equal
contributions. The middle-digit count in a complete period is
even because \((3^o t-t)/n\) is even. The paired contribution
is zero modulo four. Altogether
\[
        h(-3n)=2[-1\in\langle3\rangle]
                       [\varphi(n)/o\text{ odd}]\pmod4 .
\]

### Why membership alone suffices here

Set \(M=2u+1\), and suppose \(n<(2^M+1)^2\), true throughout
the prize pool. If \(3^k=-1\bmod n\), every local order of
3 modulo \(p\mid n\) has the same two-adic valuation
\(j=1+v_2(k)\). The local Legendre sign is negative exactly
when \(v_2(p-1)=j\). There are an odd number of these factors
with multiplicity since \(\lambda(3)=-1\). Multiplying the
factors modulo \(2^{j+1}\) gives \(v_2(n-1)=j=M\). Thus every
factor is at least \(2^M+1\), forcing primality. Conversely a
prime has \(3^{(n-1)/2}=-1\bmod n\) and the index is odd.
The membership argument also covers nonsquarefree inputs.
Any positive witness obtained by a multiplication chain from 3
needs at least \(M-1\) multiplications by exponent doubling.

## The dimension of the genuine sine symmetry

Assume a prime label. Start the known multiplier group \(H\)
inside \((\mathbf Z/3n)^\times\) with \(-1,n+3\), and optionally
adjoin other known units. It contains \((1,-3)\) by multiplication
and \((1,-1)\) by powering, since \(o/2\) is even. Hence it
contains both signs independently and \((1,3)\). Its index \(r\)
is odd and divides \(29s^2<2^{63}\) at prize size.

Odd vectors \(v\) supported on units with \(v(hx)=\chi(h)v(x)\)
for \(h\in H\) have one coordinate per coset. A complex basis
consists of \(\chi\eta\), with \(\eta\) ranging over the characters
of the quotient. Each is primitive: its modulo-three component
is nontrivial, and the modulo-\(n\) component is a quadratic
character times an odd-order character. The normalized sine
transform exchanges \(\chi\eta\) with \(\chi\eta^{-1}\) up to
Gauss factors. It is an involution and fixes \(\chi\). Only
the trivial \(\eta\) is self-inverse, giving dimension
\((r+1)/2\) for the fixed subspace.

### Every coset occurs early on a prime label

In fact every coset occurs by \(N=\lfloor2^{320}n^{3/8}\rfloor\)
at the target exponent. The following explicit fourth-moment
argument gives the constants. For nonprincipal
\(\eta\bmod n\) trivial on the projection of \(H\), put
\(A=\lfloor n^{1/8}\rfloor,\ B=\lfloor n^{1/4}\rfloor\).
Average the sum on \(1\le x\le N\) over shifts by \(ab\) with
\(1\le a\le A,\ 1\le b\le B\), at cost at most \(2AB\).
Group \(x/a\bmod n\) by multiplicity \(\nu(y)\). Since \(NA<n\),
ratios that coincide modulo \(n\) are equal as fractions.
Thus \(\sum\nu=NA\) and \(\sum\nu^2\le2NA(1+\log A)\):
for a fixed pair of denominators, divide by their gcd and group
by the larger reduced denominator \(j\). There are at most
\(2j\) reduced pairs, \(A/j\) scales and \(N/j\) numerator scales.

For \(V(y)=\sum_{b\le B}\eta(y+b)\), the fourth moment is at most
\(2B^2n+3B^4\sqrt n\). In the expansion only the two pairings
of the four shifts can give a perfect power for this character,
since its order is odd and exceeds one. Otherwise the Weil bound
for a multiplicative character of a polynomial with at most
four distinct roots gives \(3\sqrt n\). Hölder with weights
\(\nu^{1/2},\nu^{1/2},|V|\) and exponents \(2,4,4\) gives
\[
 \frac1N\left|\sum_{x\le N}\eta(x)\right|
 \le\frac{2AB}N+
  \left(\frac{10(1+\log A)n}{NAB^2}\right)^{1/4}<2^{-70}.
\]
Indeed \(NAB^2\ge 2^{316}n\) and
\(10(1+\log A)<2^{30}\). Character orthogonality now gives a
positive count in every coset because \(r<2^{63}\). Divide
out powers of three from a representative if needed, preserving
its projected coset. Both signs modulo three belong to \(H\).

Thus a nonzero periodic vector obeying these multiplier identities
cannot vanish on that initial interval. In particular the
[earlier sine witness](proth_cm58thermal.md) cannot obey all of
them. Representatives alone do not supply their aggregate
coefficients. Computing those coefficients by walking even one
three-cycle on a prime takes at least \(2^M\) positions.

## Ordinary smooth-number folding

This second calculation uses natural-number multiplication,
without identifying arguments modulo \(D\). Use \(T=\sqrt D\)
and the heat kernels
\[
   F_a(x)=e^{-\pi a^2x^2}/(\pi x)+\operatorname{erfc}(\sqrt\pi x/a),
   \qquad F=\sum_a c_a F_a,\qquad\sum c_a=1 .
\]
Set \(B=2^{24}\), \(Q=\prod_{p\le B}p,\ r=\pi(B)\).
Fold the known small-prime signs into
\[
 G(x)=\sum_{b:\ p\mid b\Rightarrow p\le B}\chi(b) F(bx).
\]
Here and below \(p\) denotes a prime. The original sum becomes
\(\sum_{(j,Q)=1}\chi(j)G(j/T)\), and Möbius inversion gives
\(F(x)=\sum_{d\mid Q}\mu(d)\chi(d)G(dx)\).

For a prime label set \(m=2^{70000000}\) and allow any finite
mixture with \(C=\sum |c_a|(1+a)\le3^m\). The claim is
\[
       E=\sum_{\substack{j>T/9\\(j,Qn)=1}}|G(j/T)|
             > \frac{T}{225 B^2(1+\log m)}>T/2^{82}.
\]
The result with \((j,Q)=1\) holds without primality. It controls
absolute truncation, leaving cancellation among different rough
arguments open.

For \(x\ge1/8,\ |z-x|\le x/4\), one has \(|G(z)|\le8BC\).
The exponential pieces at one time cost at most
\(4\prod_{p\le B}(1-1/p)^{-1}\le4B\), bounding the product by
including every integer from 2 through \(B\). The other pieces
cost at most
\[
 \frac{5\sqrt2}4\sum_{b\ge1}
     \operatorname{erfc}(\sqrt{\pi/2}\, b x/a)
     \le \frac{5a}{2\pi x}<7a.
\]
Integrate along rays using \(\Re(z^2)\ge x^2/2\) and then
compare the decreasing sum with its integral.

### Averaged interpolation

Write \(L=\lfloor T/8\rfloor,\ W=16B\,2^r,\ P=8mW\).
Every interval of \(W\) consecutive indices contains at least
\(W/(2B)\) admissible nodes. Inclusion-exclusion gives density
\(\varphi(Q)/Q\ge1/B\) with count error at most \(2^r\), and
at most one multiple of the prime \(n\) needs removal.
At target size \(2mP\le T/128\) even using \(r\le B\).

For each \(N=dj,\ d\mid Q,\ j>L\), interpolate \(G(N/T)\)
on \(2m\) nodes. Center their index windows at
\(N\pm(2l-1)P,\ 1\le l\le m\), taking \(W\) consecutive
indices within \(W/2\) of each center. All exceed \(T/9\).
Average over independent uniform choices of an admissible node
in each window. This average is for a bound, requiring no
numerical evaluation at the prize size.

On the unperturbed grid each central weight has absolute value
at most \(1/(2l-1)\) by the
[balanced interpolation bound](proth_cm58thermal.md).
Each node moves by at most \(P/(16m)\). Each numerator distance
changes relatively by at most \(1/(16m)\), as does each
denominator distance since grid spacing is \(2P\).
The combined increase in a weight is below
\(((1+1/(16m))/(1-1/(16m)))^{2m-1}<2\).
After averaging, a particular admissible index has weight at
most \(4B/(W(2l-1))\) per window. For fixed \(d,l\) and orientation
it occurs in at most \(W/d+1\) windows as \(j\) varies.
Consequently across all interpolants its total absolute weight
is at most
\[
       8B(1+\log m)\left(\sum_{d\mid Q}1/d+2^r/W\right)
             \le9B^2(1+\log m).
\]
This averaging avoids the loss of \(2^r\) from charging every
Möbius term separately.

The contour interpolation formula on the disk above at \(x=N/T\)
bounds the error by
\[
  8BC\left(\frac{2mP}{N/4-2mP}\right)^{2m}
   \le8BC\,3^{-2m}\left(\frac{L+1}{dj}\right)^{2m}.
\]
Sum over \(d,j\), using \(\sum_{d\ge1}d^{-2m}<2\) and
\(\sum_{j>L}((L+1)/j)^{2m}\le1+(L+1)/(2m-1)<T\). The
total error is below \(16BCT3^{-2m}<T/100\).
Finally the discrete sine witness gives
\[
 T/20<\sum_{j>L}|F(j/T)|
       \le\sum_{d\mid Q}\sum_{j>L}|G(dj/T)|
       <9B^2(1+\log m)E+T/100 .
\]
This proves the folded-tail bound.

## Reduced checks

For \(s=1,\ 1\le u\le5\), the direct third-interval Jacobi sum
and the signed middle-digit sums agreed exactly.

| \(n\) | \(h(-3n)\) | Order of 3 | Cycles | Contains \(-1\) |
|---:|---:|---:|---:|:---|
| 233 | 10 | 232 | 1 | Yes |
| 929 | 6 | 928 | 1 | Yes |
| 3,713 | 24 | 1,794 | 2 | No |
| 14,849 | 52 | 7,170 | 2 | No |
| 59,393 | 98 | 2,048 | 29 | Yes |

For the last label all 29 cosets of 3 occurred by index 104.
In the basis \(\chi\) times each coset indicator indexed by powers
of two, the sine matrix has entries \(P_{i+j\bmod29}\) where
\(P_k=D^{-1/2}\sum_{a\in C_k}\chi(a)\sin(2\pi a/D)\).
The replay checked its square, fixed constant vector and trace
one within \(10^{-12}\). Both heat evaluations through \(16T\)
after folding primes through 13 returned 98 within \(10^{-7}\).
On 1,297 rough groups, the absolute tail above \(T/9\) was
\(0.1023966436T\) at time one and \(0.7103181126T\) for the
earlier signed mixture.

The nice-19 single-thread replay used 0.205319 internal CPU
seconds, 1.60 elapsed and 39,010,304 peak resident bytes.
Pilots were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58orbitheat.py
~~~
