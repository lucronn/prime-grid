# Growth of the odd labels after the entire upper XOR

In the [small-cost window](proth_diffusion_core.md), set
\(D=2^j,\ F=R/D,\ k=2j-5,\ K=2^k=D^2/32,\ m=j-3\).
For the formal label expansion at every \(j\ge5\), at least
\(D/4\) distinct labels \((a,c)\) with odd \(c>0\) survive
the XOR over all upper digit paths. This counts labels before
arithmetic identities or factor certificates. A method for
evaluating many labels together could avoid enumerating them.
[Finite-state certificate and direct expansions](proth_diffusion_coretheta.py)

For nonnegative upper digits \(d_i\), write
\[
 u_i=d_i+2u_{i+1},\quad d_i\subseteq 2u_i+1,\quad
 u=u_0,\qquad v=\sum_i4^i d_i.
\]
Here subset denotes containment of set bits. The mask \(C_{k,v}\)
for \(v\le40K\) is obtained from the core terminal table at
\(h=\lfloor v/K\rfloor\), followed by the \(k\) bits of \(v\bmod K\)
from most to least significant, then ten zero steps. For each
path of positive weight the formal contribution in the eight
offset coordinates is \(C_{k,v}(z+z^{-1})^u\) over \(\mathbb F_2\).
The coefficient of \(z^c\) for \(c>0\) specifies the requested
two-square parities. Restricting to odd \(c\) keeps precisely
the terms with odd \(u\), equivalently odd \(v\).

## Four disjoint projections

Take the XOR of coordinates within each of the four pairs
\((1,3),(5,7),(9,11),(13,15)\). For each projection \(\lambda\),
the finite-state certificate establishes all of the following.

- At odd \(v<11K\), \(\lambda(C_{k,v})=0\).
- At \(v=32K+r\) for odd \(0<r<K\), the projection vanishes
  if the \(k\)-bit expansion of \(r\) has at least five zeros.
- At \(r=2^{k-4}-1\), all four projections equal one.

A state is the 18 packed rows indexed by \(q,b\in\{0,1,2\}\)
and \(\epsilon\in\{0,1\}\), with bits at indices 0 through 18.
To read a bit \(e\) apply the [core recurrence](proth_diffusion_core.md)
through index \(18+e\), then shift each row right by \(e\).
Close the reachable set under both possible bits. At every state
tested, append a final one and ten zeros and decode the resulting
vector in the eight independent core signatures. Thus each test
covers all odd suffixes leading to that state.

At \(h=0,\ldots,10\) the closure sizes are respectively
4, 4, 4, 4, 8, 33, 29, 16, 13, 8, 95. At \(h=32\), augment
the state by the number of zeros seen, capped at five.
The closure has 6,907 entries and every state at count five
passes the vanishing test. After four initial zeros at \(h=32\),
the orbit under repeated ones has seven distinct states before
repetition. Every one passes the test for four nonzero projections.

## The least odd weight

For each projection, the smallest odd power of \(Y=z+z^{-1}\)
in the combined polynomial is exactly
\[
                     u_* = D + D/8 - 3.
\]

First suppose \(u\le u_*\) and \(d_j=0\). Digits above \(j\)
are impossible by the budget. At positions \(j-1,j-2,j-3\),
until the first zero, the digit is at most one. Indeed after
previous ones, the budget \(u<9D/8\) allows at most two at
each of those positions. A digit two is impossible since \(u_i\)
would be even and bit one of \(2u_i+1\) would be clear.
For any remaining binary weight \(w\) in positions up to \(i\),
the radix-four weight is at most \(2^i w\). Hence if the
first zero occurs at \(j-1,j-2,j-3\), respectively, the upper
bounds on \(v/D^2\) are strictly below
\(9/32,21/64,43/128\). If all three digits are one,
\[
 v \le 21D^2/64+(D/16)(u-7D/8) < 11D^2/32=11K.
\]
The first mask test kills these paths.

The other case has \(d_j=1\), so \(u=D+w,\ v=32K+r\) with
\(w\le D/8-3\), and \(r\le w^2<K\). For fixed \(r\), ordinary
base-four digits uniquely minimize \(w\) among all nonnegative
expansions. Carrying four units from place \(i\) to place \(i+1\)
decreases \(w\) by \(2^{i+1}\). For ordinary digits the binary
bits of \(r\) in positions \(2i,2i+1\) cost \(2^i,2^{i+1}\)
respectively in \(w\). Among odd \(k=2m+1\) bit words with
at most four zeros, deleting the four highest bits of \(K-1\)
uniquely minimizes this cost. The highest two weights are
\(2^m,2^m\), followed by \(2^{m-1},2^{m-1}\).

The minimizing \(r=2^{k-4}-1\) has a leading radix-four digit
one followed by \(m-2\) threes. Its cost is
\(2^{m-2}+3(2^{m-2}-1)=D/8-3\).
All these digits are admissible, since a three makes \(u_i\)
odd and the two low bits of \(2u_i+1\) both set. The third
mask test gives coefficient one for this unique minimum path.

## From order at one to support

A nonzero binary Laurent polynomial of exact vanishing order
\(n\) at one has at least \(2^{\operatorname{popcount}(n)}\)
terms. Shift it by a monomial and write it as
\(A(z^2)+z B(z^2)\). At \(z=1+s\) the even part is
\((A+B)(1+s^2)\) and the odd part is \(sB(1+s^2)\).
For \(n=2r>0\), \(A+B\) has order \(r\) and its weight is
at most the sum of the weights of \(A,B\). For \(n=2r+1\),
both \(A\) and \(B\) have exact order \(r\). Induction from
\(n=0\) proves the claim.

As \(Y=(1+z)^2/z\), the projected polynomial has exact order
\(2u_*\). Its popcount is \(m\), since \(u_*=2^{m+3}+2^m-3\).
The polynomial is reciprocal and has only odd powers.
Consequently at least \(2^{m-1}=D/16\) positive odd \(c\)
survive in each projection. Each requires a surviving label
in its own pair of offsets, giving the bound \(D/4\).

## A divisor formula for any complete label column

There is also a direct formula for the entire input series of
one label, before applying the masks. Write
\[
 E_c(T)=[z^c]\sum_{u\ge0}D_u(T)(z+z^{-1})^u,\qquad
 D_u(T)=\sum_{\text{paths at }u} T^v .
\]
Then the mask at \(c>0\) is
\(\sum_{v=1}^{40K}[T^v]E_c(T)\,C_{k,v}\).
Write \(c=bt\) with \(b\) a power of two and \(t\) odd, and put
\(T=\Delta(Q)\). The simplest case is
\[
 \boxed{\displaystyle
 T E_b(T)^{1/b}=\sum_{d>0\ {\rm odd}}\frac{Q^{bd^2+d}}{1+Q^{2d}} .}
\]
At degree \(N\), this is the parity of odd positive divisors
\(d\mid N\) satisfying \(bd<N/d\) and \(N/d-bd\) odd.

For any \(t\), use the normalized local theta ratio
\[
 U(Q,v)=\sum_{r\ge0}Q^{2r(r+1)}\sum_{j=-r}^r v^j,\qquad
 W(Q,v)=\Theta(Q^2,v)U(Q,1)/U(Q,v).
\]
Set
\[
 B_{t,d}=[y^{t-1}](1+y)^{(t+d-2)/2}W(Q,1+y)^t.
\]
Then
\[
 \boxed{\displaystyle
 T^t E_{bt}(T)^{1/b}=\sum_{d>0\ {\rm odd}}
         \frac{Q^{bd^2+d}B_{t,d}^2}{1+Q^{2d}}.}              \tag{1}
\]
Since \((1+y)^p\equiv1\bmod y^t\) for every power of two
\(p\ge t\), the weight only depends on \(d\bmod 2p\).
At \(t=1\) it is identically one. Evaluating the remaining
weighted divisor sums against all the masks is open.

### Changing the Laurent coordinate

Use the [bivariate transfer identity](proth_eta_split.md)
\(\sum_u D_u(T)X(Q,w)^{-u}=\Theta(Q,w)\). Define
\[
 A=\Theta(Q^2,w/Q),\quad B=\Theta(Q^2,Qw),\quad
 R=A/B,\quad \phi=w/R^2.
\]
Separating even and odd terms gives
\(\Phi=\Theta(Q,w/Q)=A^2+wB^2\). The Jacobi triple product
for \(\Phi\) gives its logarithmic derivative
\[
 H=w\,\partial_w\Phi/\Phi
 =g(w)+\sum_{i\ge1}(g(Q^{2i}w)+g(Q^{2i}/w)),\qquad
 g(x)=x/(1+x).
\]
Indeed the two variable factors at each \(i\) are
\(1+Q^{2i}w\) and \(1+Q^{2i}/w\), together with \(1+w\)
at the origin. Also \(H=wB^2/\Phi=g(\phi)\). As
\(g(x)+g(x)^2=x/(1+x)^2\), we get
\(X=H+H^2\) and \(X^{-1}=\phi+\phi^{-1}\).
Every nonzero integer power \(\phi^n\) has only Laurent exponents
of valuation \(\nu_2(n)\) because \(\phi\) is \(w\) times a
square. Taking the constant term after multiplying by
\(\phi^{-c}\) now gives
\[
 E_c(T)=\operatorname{CT}_w w^{-c}\Theta(Q,w)R^{2c}.
\]
For \(c=bt\), the theta summation index must be \(b(t-2n)\).
Writing \(r_n=[w^n]R^t\) gives
\[
 E_{bt}(T)^{1/b}=\sum_{n\in\mathbb Z}
                   Q^{b(t-2n)^2}r_n^2 .                       \tag{2}
\]

### Expanding at the pole

Put \(L(Q,v)=\Theta(Q^2,v)/U(Q,v)\). Direct shifts of the
theta indices and pairing them in the denominator give
\[
 R(Q,Qv)=Q^2 R(Q,Q^{-3}v)=\frac{v}{1+v}L(Q,v),
\]
where \(R(Q,w)\) displays the parameter \(Q\). The first
Laurent expansion is about \(v=\infty\), since the leading
denominator is \(1+v^{-1}\). The second is about \(v=0\),
with leading denominator \(1+v\). These expansions are valid
coefficientwise in \(Q\). In each substitution the denominator
has nonnegative \(Q\)-order in every term, and the factor
\(Q^2\) in the second substitution clears the numerator pole.

Raise both to \(t\) and add their coefficients at \(v^n\).
For a monomial \(v^j\) in \(L^t\), the sum of the two
coefficients of \(v^n\) in \(v^j(v/(1+v))^t\) is
\(\binom{t-1-n+j}{t-1}\) modulo two. The outer expansion gives
this for \(n\le j\), the inner one gives the same by binomial
reflection for \(n\ge j+t\), and the intermediate coefficients
vanish. Consequently
\[
 Q^n(1+Q^{2t-4n})r_n
     =[y^{t-1}](1+y)^{t-1-n}L(Q,1+y)^t .
\]
The right side is invariant under \(n\mapsto t-n\) by the
symmetry \(L(Q,v)=L(Q,1/v)\) and the same binomial reflection.
Pair the two terms in (2), taking \(d=t-2n>0\). The common
coefficient is \(B_{t,d}/U(Q,1)^t\), so
\[
 r_n+r_{t-n}=
 \frac{Q^{(d-t)/2}B_{t,d}}{(1+Q^d)U(Q,1)^t}.
\]
Since \(U(Q,1)^2=\Delta(Q)/Q\), this proves (1).

## Replay

The direct expansion uses all odd weights through \(40K\),
including terms far above \(u_*\). The positive support counts
in the four projections are as follows.

| \(j\) | First odd weight in each projection | \((1,3)\) | \((5,7)\) | \((9,11)\) | \((13,15)\) |
|---:|---:|---:|---:|---:|---:|
| 5 | 33 | 162 | 154 | 144 | 156 |
| 6 | 69 | 620 | 600 | 600 | 596 |

For each of the 112 labels with \(bt\le1024,\ t\le31\),
the divisor calculation agrees with direct substitution in
the original digit columns through degree \(\lfloor1024/b\rfloor\)
after taking the \(b\)-th root. All 32,539 coefficients matched.
The low-priority single-thread M4 replay took 1.2516 internal CPU
seconds and 1.41 seconds elapsed, with 64,339,968 bytes peak
resident memory. Exploratory runs are additional. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_coretheta.py
~~~
