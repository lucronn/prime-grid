# A digit recurrence for the logarithmic coefficients of the inverse theta series

For \(n=1+29\cdot2^{332192807}\) a 212-state calculation gives the
low 48 bits of a normalized logarithmic coefficient at index \(n\).
The result is **42,524,958,392,849**. This number is a component
of a series expansion. A prime and a composite with the same
exponent agree on its low 93 bits.

The expansion also permits a calculation shared across the entire
candidate progression. A family of terms involving arbitrarily
many factors of binary weights two and three has total parity
**zero at every requested multiplier**. It also gives zero at
the prime \(1+29\cdot2^{93}\), where the complete answer is one.
The unrestricted product still needs a way to sum the remaining
terms. [Replay](proth_diffusion_ghost.py)

## An integral lift of the parameter

Use the Jacobi theta functions in the nome \(q\), writing
\[
 E(q)=\sum_{a\in\mathbb Z}q^{a^2},\qquad
 O(q)=\sum_{a\ge0}q^{a(a+1)},\qquad
 X(q)=q\,O(q)^4/E(q)^4 .
\]
Thus \(\theta_3=E,\ \theta_2=2q^{1/4}O\). Modulo two, \(X\)
reduces to \(t=\sum_{a>0,\ a\ {\rm odd}}q^{a^2}\). By the Jacobi
triple product
\[
 X(q)/q=\left(\prod_{i\ge1}\frac{1+q^{2i}}{1+q^{2i-1}}\right)^8 .
\]
Write \(Q(x)\) for the compositional inverse of \(X\). Then
\(A(x)=(x/Q(x))^{1/8}\) has integral coefficients and constant
one. Use the logarithmic derivative
\[
 B(x)=xQ'(x)/Q(x)=\sum_{n\ge0} b_n x^n,\quad b_0=1,\quad
 xA'(x)/A(x)=(1-B(x))/8 .
\]

With \(z=\sqrt{X(q^2)}=q+O(q^2)\), Jacobi duplication gives
\(X(q)=z/(1+4z)^2\). Indeed
\(\theta_3(q)^2=\theta_3(q^2)^2+\theta_2(q^2)^2\) and
\(\theta_2(q)^2=2\theta_2(q^2)\theta_3(q^2)\), by splitting
two square indices by parity. Hence
\(Q(z/(1+4z)^2)^2=Q(z^2)\) and \(B(x)\,dx/x=B(z^2)\,dz/z\).
Changing variable in the residue for \(b_n\) yields
\[
 b_n=[z^n]\, (1+4z)^{2n}B(z^2)
 =\sum_{\substack{0\le i\le n\\i\equiv n\bmod2}}
       4^i\binom{2n}{i} b_{(n-i)/2}.                         \tag{1}
\]
We also need \(X(-q)=-X(q)/(1-16X(q))\). This follows from
\(E(-q)^4=E(q)^4-16qO(q)^4\), itself a consequence of the same
duplication formulas. For \(G(x)=-x/(1-16x)\) we obtain
\(B(G(x))=(1-16x)B(x)\).

## Three exact valuations

Write \(w(n)\) for the number of one bits and \(\nu=\nu_2\).
Set \(a_n=b_n/8^{w(n)}\). We prove
\[
 \boxed{\begin{aligned}
 \nu(b_n)&=3w(n),\\
 \nu(a_{2n}-a_n)&=5\nu(n)+2 && (n>0),\\
 \nu(a_{u+V}-a_u a_V)&=r-l+1
   &&(0<u<2^r,\ l=\operatorname{bitlength}(u),\
              V=2^r v,\ v\ {\rm odd}>0).
 \end{aligned}}                                               \tag{2}
\]

**Normalization.** Write \(n=2m+\epsilon,\ i=2k+\epsilon\), with
\(\epsilon\in\{0,1\}\). In (1) the shift on the normalized term,
before the binomial, is
\[
 4k-\epsilon-3w(k)+3C,\qquad
 C=w(k)+w(m-k)-w(m)=\nu\binom mk.
\]
When \(\epsilon=1\) the binomial is even. For \(k>0\),
\(4k-3w(k)\ge1\). The sole odd multiplier is at \(k=0\),
where it is 1 or \(n\) according as \(n\) is even or odd.
Induction gives the first line. To compute \(a_n\bmod2^b\)
we can discard \(i\ge\max(12,b)\) since \(4k-3w(k)\ge2k+1\)
for \(k\ge6\). At each depth all child indices are within
\(O(b)\) of the same halved index. Memoization therefore takes
\(O(b\log(n+1))\) states with \(O(b)\) terms per state.
This count omits the bit cost of evaluating the binomials.

**Doubling.** For \(m\) odd, in \(b_{2m}-b_m\) the \(k=1\)
term from (1) after normalization has valuation two and every
\(k\ge2\) has larger valuation. For \(m\) even write \(t_0=\nu(m)\).
Extracting degree \(m\) in \(B(x)=B(G(x))/(1-16x)\) gives
\(\sum_{k=1}^m(-16)^k\binom mk b_{m-k}=0\).
Subtract twice this zero to obtain
\[
 b_{2m}-b_m=\sum_{k=1}^m16^k D_k b_{m-k},\qquad
 D_k=\binom{4m}{2k}-2(-1)^k\binom mk .
\]
Here \(D_1=8m^2,\ D_2=m^2(32m^2-48m+19)/3\).
The corresponding valuations after normalization are \(5t_0+4\)
and \(5t_0+2\). For \(k\ge3\) set \(L=\lfloor\log_2 k\rfloor\)
and \(s=\nu(k)\). Then
\[
 D_k=\frac{-2m}{k}
 \left(\prod_{j=1}^{2k-1}(1-4m/j)-\prod_{j=1}^{k-1}(1-m/j)\right).
\]
For \(t_0\ge L\) both products agree with one modulo
\(2^{t_0-L}\) in the 2-adics. For \(t_0<L\) bound the two
binomials separately using \(\nu\binom ab\ge\nu(a)-\nu(b)\).
In both cases \(\nu D_k\ge1+2t_0-s-L\).
Using \(C\ge t_0-s\), the normalized valuation is at least
\[
 5t_0+1+4k-3w(k)-4s-L>5t_0+2 .
\]
Indeed \(w(k)\le L+1-s\) and \(4k-5L-3\ge3\) for \(k\ge3\).
Only \(k=2\) attains the minimum, proving the second line.

**A gap between two groups of bits.** Induct on \(u+V\) and
put \(g=r-l+1\). Compare (1) for \(u+V\) and \(u\) after
normalization. Replacing \(a_V\) by \(a_{V/2}\) costs valuation
\(5(r-1)+2>g\). For matching indices \(i\le u\) the shifts
coincide. For positive \(i\), Vandermonde gives
\[
 \nu\left(\binom{2u+2V}{i}-\binom{2u}{i}\right)
                 \ge r+1-\lfloor\log_2 i\rfloor\ge g+1.
\]
When \(k\ge1\) the shift is nonnegative, and the even normalized
multiplier raises the child's gap valuation, at least \(g\),
by at least one. A child with zero low part has zero discrepancy.
When \(k=0\) and \(l>1\), the low child has length \(l-1\),
the gap is exactly \(g\) by induction, and its multiplier is odd.
The possible difference of the odd multipliers is \(V\), of
valuation \(r>g\). For \(u=1\) the child has no discrepancy
and that multiplier difference itself has valuation \(g\).

For \(i>u\) write \(m=U+2^R v\) with \(U=\lfloor u/2\rfloor\),
\(R=r-1\). Now \(k>U\). The borrow from the upper part in
subtracting \(k\) gives \(C\ge\max(0,R-\lfloor\log_2 k\rfloor)\)
by binary carries. Thus \(4k-3w(k)+3C\ge R+2\) for \(k\ge2\)
and also for \(k=1,\ R\ge1\). This is strictly above \(g\).
In the last case \(k=1,\ R=0,\ u=1,\ i=3\) and
\(\nu\binom{2n}3=1+\nu(n-1)=2\), also sufficient.
This proves the final line of (2).

### What one can read at the actual exponent

Let \(a_\infty(d)=\lim_{j\to\infty}a_{2^j d}\).
For odd \(d\), precision \(b\) requires only
\(j=\max(0,\lceil(b-2)/5\rceil)\). Consequently
\(a_{1+29\cdot2^m}\equiv a_\infty(29)\bmod2^m\) since \(a_1=1\).
The low 48 bits reported above use \(j=10\). Any fixed number of
initial bits eventually loses the exponent dependence. At exponent
93 the labels 29 and 116 give exactly 93 identical low bits by
(2), because \(116=4\cdot29\). The former is a certified prime,
while the latter factors as
\[
 1+116\cdot2^{93}=6180539\cdot34281866387\cdot5421965836961 .
\]
At the prize exponent the corresponding two coefficients share
332,192,807 low bits. Label 116 is already divisible by 31 there.

## Reconstructing the exact binary product

Use the Artin–Hasse exponential
\[
 \mathcal E(x)=\exp\left(\sum_{j\ge0}x^{2^j}/2^j\right)
   =\prod_{b\ {\rm odd}}(1-x^b)^{-\mu(b)/b}.
\]
The Euler product follows by taking logarithms. It has 2-adically
integral coefficients by the binomial theorem for 2-adic integer
exponents. For odd \(d\) put
\[
 \lambda_d=-8^{w(d)-1}a_\infty(d)/d,\qquad
 \phi_d=\mathcal E(x^d)^{\lambda_d}\bmod2.
\]
Then
\[
 \boxed{\quad A(x)\bmod2=\prod_{d\ {\rm odd}}\phi_d,\qquad
  \phi_d=1+x^{d8^{w(d)-1}}+\text{higher powers}.\quad}             \tag{3}
\]
Indeed the degree \(n=2^j d\) coefficient of the logarithmic
derivative of the product before reduction is \(d\lambda_d\).
Its difference from \(-b_n/8\) has valuation
\(3w(d)-3+5j+2\) by (2). Passing to the ordinary logarithm
costs \(j\) bits, leaving valuation at least two. Exponentiating
gives agreement modulo four. Frobenius and oddness of \(a_\infty(d)\)
give the first positive exponent. Every exponent of \(\phi_d\)
is divisible by that first exponent.

For \(K=m-3\), the unrestricted two-square bit at \(1+h2^m\)
is obtained by taking every \(2^K\)-th coefficient starting at
zero in
\[
                   A(x)S(x),\qquad S(x)=x^2+x^8+x^{32}+\cdots,
\]
then substituting \(x=t(q)\) and reading degree \(h\). This is the
[theta change of variable](proth_eta_paths.md) with \(t/q=A(t)^8\).
The initial shift \(t^4\) there drops out when keeping multiples of
eight. See the [sphere count](proth_diffusion_sphere.md) for the
extra coprimality needed to convert raw parity to primality.

The number of nonconstant factors that start below \(2^K\) is
\(\sum_{r\ge0}\binom{K-3r-1}{r}\), counting \(r\) high bits of
the odd index. This is the number of compositions of \(K-1\)
with parts 1 and 4. Let \(\alpha^4=\alpha^3+1,\ \alpha>1\).
The recurrence bounds that count between \(\alpha^{K-4}\)
and \(\alpha^{K-1}\), by the four initial cases.
The replay verifies \(2^{464}<\alpha^{1000}<2^{465}\) by bracketing
\(\alpha\) between 1.3802 and 1.3803. For \(h=29\), using
\(2^K<29\cdot2^K<2^{K+5}\), the number of factors through the
required degree is therefore between \(2^{154137088}\) and
\(2^{154469745}\). The count concerns literal factor enumeration.

## An entire class summed without enumerating the factors

The first nonzero coefficient of \(S\phi_1\) at a multiple of
eight is at 24, checked by expansion through that degree.
Fix this term. For all \(d>1\) allow the constant term or, only
for binary weights two and three, the first positive term in (3).
Divide degrees by eight. In the new units a singleton contributes
\(1+2^i,\ i\ge1\), and a pair \(8+2^i+2^j,\ i>j\ge4\).
Require all the indicated powers of two in the singletons and pairs
to occupy distinct bit positions. The separate constants can add
with arbitrary carries.

Set \(P=m-6\). For a transformed index \(u2^P,\ 1\le u<2^{28}\),
let \(p\) be the total number of occupied positions and \(r\) the
number of pairs. Then
\[
 J=3+p+6r,\qquad X=u2^P-J,\qquad w(X)=p .
\]
We need even \(X\), so \(p\) is odd. As \(X\) is even and smaller
than \(2^{P+28}\), \(p\le P+27\), hence \(J\le3+4(P+27)<2^P\)
at both large exponents. Writing \(v=w(u-1)\) gives
\[
 p=P+v-w(J-1),\qquad d=w((-J)\bmod16),\qquad n=p-d.
\]
Of the \(p\) positions, \(n\) are eligible for pairing. The parity
of the number of choices is \(\binom n{2r}\bmod2\) because the
number of matchings on any chosen \(2r\) positions is odd.
Thus \(B=2r\) must be an even bit-subset of \(n\).

For each feasible \(p\) and \(d\in\{0,1,2,3\}\), a binary
addition with carry computes the histogram of
\(w(J-1)=w(p+2+3B)\) over all those subsets. Only
\(d=4-w((J-1)\bmod16)\) is accepted. At each bit the running
state stores the remaining carry and the weight emitted so far.
This gives every \(v\) at once. On the actual exponent all
28 counts are even. An independent enumeration of 3,055,616
subsets gave the same counts. Thus this class contributes zero
to the entire final window, even after substitution.

On the prime at exponent 93 the odd classes are
\(v=1,2,7,9,14,23,25,26\). After substitution the contribution at
\(h=29\) is zero. The omitted terms carry the prime's set bit.

## Exact rank when the two families vary independently

Give each \(d>1\) of weight two or three a binary tag replacing
its factor by \(1+z_d(\phi_d-1)\). Set all other factors of
weight at least four to one. For the output at \(h=29\), the
matrix with rows indexed by subsets of weight-three tags and
columns by subsets of weight-two tags has rank exactly
\[
                L-19,\qquad L=29\cdot2^{m-9}.
\]
This applies for \(m\ge10\), either to coefficients of the
multilinear polynomial in the tags or to on/off settings.
The two matrices differ by invertible subset-sum transforms
on each index. Only finitely many factors enter at a finite
precision. The result concerns algorithms supporting independent
tag choices. The requested single product can exploit cancellation
specific to setting every tag to one.

Work in \(z=x^{64}\). A row is a product of selected
\(\phi_d-1\) for \(w(d)=3\), already a series in \(z\).
A column is \(S\phi_1\) times the analogous factors for \(w(d)=2\),
keeping exactly the exponents divisible by 64 and dividing them
by 64. Rows can be taken outside this section. The final output
is a linear functional on the product of row and column.
Its highest index is \(L\), with weight one from
\([q^{29}]t(q)^{29}=1\). Every column has zero constant term.

**Rows.** Modulo \(z^{34}\) the only possible nonconstant factors
come from \(d=7,11,13,19,21,25\). Their products realize exactly
15 distinct nonzero series with distinct initial exponents
\[
 0,7,11,13,18,19,20,21,24,25,26,28,30,31,32 .
\]
The only repeated sum is 32, where every product reduces to
\(z^{32}\) since a later term adds at least seven. All orders
from 34 onward occur. Indeed the subset sums of
\(1+2^i+2^j,\ 1\le j<i\le5\) include \([34,224]\) by direct
enumeration. At each new \(i\ge6\) adding the largest new
summand \(1+2^i+2^{i-1}\) extends this interval without a gap.
The interval length stays at least as large as the next summand.
Thus modulo \(z^L\) the row space has dimension \(15+L-34\).

**Columns.** Write \(X=x^8\) here and let
\(V(X)=\sum_{i\ge0}[x^{8(i+3)}]\, (S\phi_1)X^i\).
Select the weight-two indices \(1+2^{i+1}\) at the set bits
of \(y=4b+w,\ 0\le w<4\). Multiply \(V\) by the factors
\(\phi_d-1\) contributed by \(w\), expressed in \(X\).
The supports through degree 11 are

| \(w\) | Degrees |
|---:|---|
| 0 | 0, 1, 3, 5, 6, 7, 9, 10 |
| 1 | 3, 4, 6, 8 |
| 2 | 5, 6, 8, 10, 11 |
| 3 | 8, 9, 11 |

The higher tag bits from \(b\) contribute
\(X^{s_b}(1+O(X^9))\), where \(s_b=8b+\operatorname{popcount}(b)\).
For each desired order \(i\ge1\) in \(z\), choose \(b\) with
\(d=8i-3-s_b\) in \([3,11]\). This is possible since \(s_0=0\),
the sequence is unbounded and upward steps are at most nine.
For \(d=3,\ldots,11\), take \(w=0,1,0,0,0,1,3,2,2\) respectively.
In each row of the table the first exponent congruent to \(d\)
modulo eight is \(d\), and shifting the earliest entry by nine
passes \(d\). Reinstating the initial \(X^3\) gives a column
starting exactly at \(z^i\).

Pair each row of distinct order \(j<L\) with a column of order
\(L-j\). The submatrix is triangular with unit diagonal. Conversely,
row terms at or above \(L\) are invisible because the columns
have no constant. This proves equality. Factors of weight at
least four start at \(z^{120}\) or later, so leaving them all
included also gives the same rank. At \(m=10\) direct enumeration
of all \(1024\times256\) on/off settings and binary elimination
gave rank 39, as predicted.

## Checks and cost

The [replay](proth_diffusion_ghost.py) compares (1) with 255
independent constant terms of \(X(q)^{-n}\), checks 20,481
separations and 512 doubling valuations, and verifies (3) against
direct substitution through degree 8,191. The recovered raw bits
match all 906 direct circle counts, including 318 ones. Another
implementation using unreduced integers checked 10,100 terms of
the even doubling formula through \(m=200\). Direct pairing
counts on smaller inputs matched 320 histogram queries.

| Precision | Active factors | Product CPU seconds |
|---:|---:|---:|
| 128 | 4 | 0.00015 |
| 512 | 7 | 0.00048 |
| 2,048 | 14 | 0.00246 |
| 8,192 | 26 | 0.01713 |

On one low-priority M4 thread the full replay took 0.5298 CPU
seconds internally, 0.69 seconds elapsed and 38,731,776 bytes
peak resident memory. The shared disjoint-position calculation
at the actual exponent took 0.00622 CPU seconds. All runs used
local CPU only.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_ghost.py
~~~
