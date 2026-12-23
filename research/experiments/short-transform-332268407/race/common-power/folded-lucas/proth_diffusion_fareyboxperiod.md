# A resultant period for sextic Jacobi symbols

Let \(D>0\), \(\nu_2(D)=5\), \(D\not\equiv2\bmod3\), and set
\(F(t)=1+Dt^6\). The [six-coordinate pool](proth_diffusion_fareywindowbox.md)
has \(D=928s^2\) for odd \(s\). For every nonzero
\(G\in\mathbf Z[t]\) of degree at most five write
\[
       J(z)=\left(\frac{G(z)}{F(z)}\right),\qquad
       R=|\operatorname{Res}(F,G)|.
\]
Then \(R>0\) and **\(J(z+R)=J(z)\) for every integer \(z\)**.
This includes zero symbols and negative arguments. A smaller period is
\[
 M=\epsilon\prod_{\substack{p\mid R\\p\nmid D}}p,\qquad
 \epsilon=\begin{cases}1& R\text{ odd},\\4& R\text{ even}.\end{cases}
\]
The product uses distinct primes. One may retain their multiplicities
to compute a period dividing \(R\) without factoring anything.
[Proof checks and timing code](proth_diffusion_fareyboxperiod.py)

## Computing with the period

For \(Y=2^{55\,365\,467}\), compute the resultant by polynomial
arithmetic. Form its odd part \(R_o\). Every prime power of \(R_o\)
supported at a prime dividing \(D\) divides \(D^b\) for
\(b=\operatorname{bitlength}(R_o)\). Use the modulus
\[
             M_*=\epsilon R_o/\gcd(R_o,D^b\bmod R_o)
\]
and reduce \(Y\) into the centered residues modulo \(M_*\).
One ordinary Jacobi symbol at that small representative is the answer.
The zero polynomial is handled directly for the positive power input.

If the coefficients have magnitude at most \(2^B\), the six
complex roots of \(F\) all have magnitude \(D^{-1/6}<1\), giving
\[
        R\le D^{\deg G}(6\cdot2^B)^6 < 2^{6B+356}
\]
for \(D<2^{68}\). The exponentiation takes logarithmically many
multiplications in the exponent, using a modulus with this bit bound.
The final denominator has at most \(36B+2\,204\) bits by direct
substitution. A full Jacobi sign is a potentially useful feature.
Only a zero accompanied by a proper gcd directly eliminates a label.

The code accepts coefficients in increasing degree order.
`period` returns the conservative modulus \(4R\) for callers wanting
that convention. `reduced_period` returns \(M_*\) and `projected`
uses \(M_*\). The radical product \(M\) is used only as a small
independent check.

## Proof by local quadratic symbols

Take a root \(\theta^6=-D\), the field \(K=\mathbf Q(\theta)\)
and its ring of integers \(\mathcal O\). Over \(\mathbf Q_2\) a
root has valuation \(5/6\) in the base normalization. Its degree
must be at least six since its ramification index is divisible by
six. Thus the sextic is irreducible, and \(K\) has one place over
two, totally ramified. Write \(v\) at that place with \(v(2)=6\)
and \(v(\theta)=5\). All archimedean places are complex.

For \(m=\deg G\) put
\[
            \pi_z=1-z\theta,\qquad \beta=\theta^m G(1/\theta).
\]
Their norms are \(F(z)\) and \(R\), respectively, by the root
product defining the resultant. Irreducibility gives \(\beta\ne0\).
The integer \(F(z)\) is coprime to \(6D\). In particular it avoids
the prime divisors of the discriminant of the power basis, whose
absolute value is \(6^6D^5\). At all primes over \(F(z)\) the
order \(\mathbf Z[\theta]\) is therefore maximal. Reduction gives
\[
            \mathcal O/(\pi_z)\simeq \mathbf Z/F(z)\mathbf Z,
            \qquad \theta\mapsto z^{-1}.
\]
Indeed the map on the power basis is surjective and its source
quotient has size \(F(z)\). At \(z=0\) take the empty residue
symbol to be one.

Write \((\beta/\pi_z)_K\) for the product of finite-field quadratic
symbols over prime ideals dividing \(\pi_z\), counted with valuation.
It is zero at common prime ideals. The quotient description gives
\[
 (\beta/\pi_z)_K=
 \left(\frac{z}{F(z)}\right)^m J(z)=J(z)
\]
for \(z\ne0\). Here \(F(z)\equiv1\bmod8\) and
\(F(z)\equiv1\bmod |z|\), so rational reciprocity makes the
extra sign one, including the sign of \(z\) and its powers of two.

Suppose first that \(\beta,\pi_z\) have no common prime ideal.
The quadratic Hilbert product formula over \(K\) and the odd
local formula give
\[
 J(z)=(\beta,\pi_z)_2
       \prod_{\substack{\mathfrak p\mid\beta\\
                        \mathfrak p\nmid 2}}
       \left(\frac{\pi_z}{\mathfrak p}\right)^{v_{\mathfrak p}(\beta)} .
\]
In fact at an odd place with one argument a unit the Hilbert
symbol is its residue sign raised to the other valuation. At
common prime ideals the displayed identity still holds with
the right product interpreted as zero, since \(\pi_z\) is a
dyadic unit. Each odd place depends only on \(z\bmod p\) for
the rational prime below it. A prime dividing \(D\) has
\(\theta=0\bmod\mathfrak p\), and so contributes one.
Every remaining prime in the product divides \(R\).

### The dyadic contribution

If \(z=z'\bmod4\), then \(v(\pi_z/\pi_{z'}-1)\ge17\).
By Hensel's lemma each unit that close to one is a square,
since \(17>2v(2)=12\). This already proves a period
\(4\prod_{p\mid R,p\nmid D}p\). In particular at every
\(z\equiv0\bmod4\) the dyadic contribution is one.

We need a little more to show that the period divides \(R\).
The residue degree at two is one, so
\(\nu_2(R)=v(\beta)\). If the leading coefficient of \(G\)
is even then \(v(\beta)\ge5\), since all remaining terms
contain \(\theta\). This absorbs the factor four.

For odd leading coefficient, \(v(\beta)=0\). We use the following
local observation for units \(1+a,1+b\) with
\(v(a)+v(b)>12\). Then \(1-ab\) has a square root by Hensel.
For \(a\ne0\), set \(t=(1-\sqrt{1-ab})/a\). The identity
\[
                (1+t)^2-(1+a)t^2=1+b
\]
shows \((1+a,1+b)_2=1\) by the norm criterion. The case \(a=0\)
is immediate.

Write \(G(t)=\sum a_j t^j\) and \(a_{-1}=0\). Choose
\(\sigma=\pm1\) congruent to \(a_m\) modulo four and
\(\nu\in\{0,1\}\) congruent to \(a_{m-1}\) modulo two.
Then
\[
          \beta=\sigma\pi_\nu\eta,\qquad v(\eta-1)\ge10.
\]
This follows by comparing the constant and linear terms in
\(\theta\), since all higher terms have valuation at least ten.
The unit \(\eta\) pairs trivially with \(\pi_z\) by the observation
above and \(v(\pi_z-1)\ge5\). The same observation lets us replace
\(\pi_z\) by \(\pi_{z\bmod2}\) when pairing it with \(\pi_\nu\),
since their ratio differs from one by valuation at least eleven.

Finally, \((-1,\pi_z)_2=1\) for every \(z\). The product formula
here has odd contribution \((-1/F(z))=1\), and only one dyadic
place. This takes care of \(\sigma\) and of the remaining
possibility \((\pi_1,\pi_1)_2=(-1,\pi_1)_2=1\).
Thus odd \(R\) needs no dyadic factor. This proves the stated
period in all cases.

For even \(R\) the factor four can be necessary after stripping
the dyadic prime powers. At \(D=928,\ G=1+2t\) one has
\(R=992=32\cdot31\). The values at \(z=0,62,124\) are
\(1,-1,1\), respectively.

## Checks

For \(s=1,3,3073,402\,656\,251\), every nonzero ternary vector
of six coefficients and eight arguments including negative ones
gave 23,296 instances. Direct integer reciprocity agreed with
shifts by \(R\) and by \(-M_*\) on each instance, including
7,310 negative signs and 1,272 zeros. An additional 5,824 shifts
used the radical period at \(s=1\). Separate direct evaluations
checked 240 powers with degrees zero through five. The three
[known gcd witnesses](proth_diffusion_fareywindowbox.md)
all gave zero at the full exponent.

For random raw labels and degree-five polynomials at the target
exponent the replay used seed 2026121812. The following CPU
times include the resultant, period reduction, modular power,
polynomial evaluation and Jacobi symbol. Data generation is
shown separately.

| Coefficient bits | Rows | Negative | Zero | Positive | Generation ms | Evaluation ms |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 1,024 | 531 | 7 | 486 | 2.279 | 21.802 |
| 93 | 1,024 | 499 | 6 | 519 | 2.621 | 27.333 |
| 256 | 128 | 57 | 3 | 68 | 0.401 | 9.005 |
| 1,024 | 32 | 13 | 0 | 19 | 0.193 | 14.864 |
| 4,125 | 8 | 4 | 0 | 4 | 0.277 | 29.772 |
| 16,384 | 1 | 1 | 0 | 0 | 0.302 | 23.883 |

All 16 random zeros separately gave nontrivial gcds below
\(2^{24}\), already covered by the earlier sieve. The full
symbol distribution alone supplies no measured prime enrichment.

The final single-thread low-priority M4 replay used 0.275263
internal CPU seconds, 0.62 elapsed, 0.41 user, 0.06 system and
44,679,168 peak resident bytes. The preliminary run used 0.266892
internal CPU seconds, plus small diagnostics. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyboxperiod.py
~~~
