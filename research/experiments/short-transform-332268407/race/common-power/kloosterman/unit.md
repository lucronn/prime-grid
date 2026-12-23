# A single carry matrix at arbitrary resolution

Use the [point-count identity](proof.md) with \(p=r+2,\ q=2^r\),
\(r\ge9\) odd. Let \(D=2^K,\ 3\le K\le r-2\). We want the parity
\[
 B_0=\bigoplus_{\substack{|t|<2\sqrt q\\t\equiv1\bmod 4D}}
       \frac{\tau(4q-t^2)}{2}\pmod2 .
\]
At \(K=(r-1)/2\), only \(t=1\) occurs. A zero at that precision
excludes primality. A one still allows certain primes times squares.
At lower precision other traces can flip the answer in either direction.

A logarithm combines the Fourier coefficients from the earlier calculation
into one universal list. This removes the gap-125 restriction, the
separate tags for auxiliary traces and the need to build all \(D\)
classes. For \(0<g=D-r\le r\) a single series works for every exponent.
The implementation calculated its first 1,023 bits. The general
calculation below also covers \(g>r\), including exact isolation.

## A logarithm with the same zero class

Let \(z\) be the Teichmüller lift of \(a\in\mathbb F_q\), including
\(z=0\) at zero. Write \(A_n=\sum_{i=0}^{r-1}z^{n2^i}\). For the
trace-one convolution \(C(a)\) in the earlier proof set
\[
 W(a)=-\tfrac14\log(1-4C(a)).
\]
The map from \(C\) to \(W\) fixes zero and preserves the valuation
of every difference. This follows from the logarithm of the ratio of
the two units, whose first nonconstant term has strictly lowest
valuation. In particular \(C\equiv0\bmod D\) iff \(W\equiv0\bmod D\).

Define
\[
 B(X)=\sum_{m\ge0}\frac{4^m}{(m!)^2}X^m,\qquad
 \gamma_m=-[X^m]\log B(X)/4,\qquad
 \lambda_n=\lim_{j\to\infty}\gamma_{2^j n}\quad(n\text{ odd}).
\]
For \(w(n)\) the binary weight and \(\ell(n)=\lfloor\log_2 n\rfloor\),
the universal expansion is
\[
 W(a)\equiv\sum_{n\ {\rm odd}}\lambda_n A_n\bmod 2^K,\qquad
 v_2(\lambda_n)=\ell(n)+3(w(n)-1).                         \tag{1}
\]
The limit modulo \(2^K\) can be taken at the largest \(2^j n\le2^{K-2}\).
Larger odd indices vanish at this precision.

### From cyclic digits to an ordinary power series

Put \(U(m)=\prod_{1\le j\le m,\ j\ {\rm odd}}j^{-2}\).
For \(d\ge1\), \(U(m+2^d)/U(m)\equiv1\bmod2^{d+1}\).
Indeed the odd factors traverse the units modulo \(2^d\). For
\(d\ge3\), pairing inverses leaves the four roots of \(x^2=1\)
whose product is 1 modulo \(2^d\). Squaring that product gives
1 modulo \(2^{d+1}\). For \(d=1,2\) use the odd-square congruence
modulo eight.
This gives a continuous extension to \(\mathbb Z_2\).

On a word \(e\) of \(r\) bits, extend its digits periodically and put
\(m_i=\sum_{j\ge0}e_{i+j}2^j\) in \(\mathbb Z_2\). On nonzero lifts,
\[
 1-4C(a)\equiv\sum_{e=0}^{q-1}4^{w(e)} z^e
                           \prod_{i=0}^{r-1} U(m_i)\pmod{2^r}.       \tag{2}
\]
For \(0<e<q-1\) the coefficient on the left is
\(-G_e^2/(q-1)\), where \(G_e=\sum_{x\ne0}(-1)^{\operatorname{Tr}x}
\widehat x^{-e}\) and \(\widehat x\) denotes a lift. Apply the
Gross–Koblitz formula at 2. Squaring gives \(4^{w(e)}\) times
the product of \(\Gamma_2(\{2^i e/(q-1)\})^2\). Its arguments run over
the negatives of the \(m_i\), since a rotated word repeats with
denominator \(1-q\). Morita's functional equation gives
\(\Gamma_2(-m)^2=U(m)\) on nonnegative integers and then by continuity.
Finally \(-1/(q-1)\equiv1\bmod q\). The empty word gives 1, the
all-ones word vanishes modulo \(q\), and the constant in \(4C\)
is divisible by \(q\). At zero both sides are 1. See B. Gross and
N. Koblitz, *Gauss sums and the p-adic Γ-function*, Annals of
Mathematics 109 (1979), 569–581.

On a one-sided line of bits the same weights give \(B(X)\) exactly,
because
\[
 \frac{4^m}{(m!)^2}=4^{w(m)}\prod_{i\ge0}U(\lfloor m/2^i\rfloor).
\]
We justify passing between the circle and the line after taking logs.
In each \(U(m_a)\) telescope the successive prefix ratios, writing
the ratio for digits \(a,\ldots,b\) as \(1+\delta_{ab}\).
The one-bit factor is 1. For \(b>a\) a chosen correction has valuation
at least \(b-a+1\), and requires bit \(b\) to be set. Treat each
set bit as one marked site of cost 2 and each correction as a marked
closed interval of cost at least \(b-a+1\). Its weight depends only on
the bits inside that interval.

The logarithm keeps only collections connected by overlap. To see
this, give each site and each interval its own formal marker before
taking the log. For a disconnected collection, set all other markers
to zero. Choices on disjoint supports are independent, so the
restricted sum is a product and its log has no such mixed coefficient.
This also covers repeated markers from different powers in the log.
In a term with \(m\) marked site occurrences the logarithm's denominator
loses at most \(\lfloor\log_2 m\rfloor\) bits since every nonempty
choice has a marked site. Include the division by four.

* A connected interval of \(L>1\) sites needs total interval cost at
  least \(L\). Its valuation is at least
  \(L+2m-2-\lfloor\log_2 m\rfloor\ge L+m-1\).
* For \(L=1\) the lower bound is \(2m-2-\lfloor\log_2 m\rfloor\).
* Terms covering the circle have valuation at least \(r\) after
  division by four. This includes intervals that wind around it.
  Every surviving connected term therefore unwraps uniquely by
  starting at its leftmost site, possibly an unset endpoint.

On the line the series of contributions anchored at zero is
\[
 H(X)=-\tfrac14(\log B(X)-\log B(X^2)).
\]
Removing site zero and all intervals starting there gives exactly
the second term. For an anchored collection its exponent is at most
\(m2^{L-1}\). The bounds above imply every exponent larger than
\(2^{K-2}\) vanishes modulo \(2^K\) for \(K\ge3\). In the one-site
case check \(m=1,2\) separately. Thus \(H\) can be evaluated on
units as a single convergent series. Summing its rotations gives the
logarithm of (2) divided by \(-4\) to precision \(K\le r-2\).
Since \(A_{2n}=A_n\), the coefficients telescope along each doubling
chain to the stated finite approximation to \(\lambda_n\). This
also proves convergence as \(K\) increases.

### Exact valuations

Let \(d_n=\ell(n)+3(w(n)-1)\) and \(b_n=n\gamma_n\). Applying
\((X\partial_X)^2 B=4XB\) gives
\[
 b_1=-1,\qquad n b_n=4\sum_{i+j=n,\ i,j\ge1} b_i b_j\quad(n>1).
\]
Inductively \(v_2(b_n)=d_n\). For \(i<j\) group the two orders,
let \(t=v_2(n)\) and let \(c=w(i)+w(j)-w(n)\) count carries.
The valuation of that pair above \(d_n+t\) is
\(\ell(i)+\ell(j)-\ell(n)-t+3c\).
With no carries this is zero only when \(i=2^t\). With carries it
is at least \(2c-1\), since \(\ell(j)\ge\ell(n)-1\) and
\(\ell(i)\ge t-c\) (a bit below \(t\) forces carries up to \(t\)).
For the diagonal the excess is \(d_n-t\), zero only at powers of two.
Thus exactly one grouped term has minimum valuation, proving the
induction. Division by \(n\) gives \(v_2(\gamma_n)=d_n-t\), constant
along each doubling chain. The limit has that same valuation.

## The untagged transfer and the single bit

Write \(E(v)\) for the Artin–Hasse exponential reduced modulo two,
\(E(v)=1+u\). For each 1-bit \(b\) of \(\lambda_n\), the factor in
\(E(v)^{W(a)}\) from that trace is
\(\prod_{i<r} E(v^{2^b}z^{n2^i})\). This follows by taking logs
before reduction, then applying Frobenius and rotating the orbit.
Form the single product
\[
 Q(x,v)=\prod_{n,b}E(x^n v^{2^b-n}),\qquad
 M_{ij}=v^{j-1}[x^{2j-i}]Q(x,v),\quad i,j\ge1 .
\]
Equation (1) gives \(2^b>4n\) for \(n>1\). The sole zero-cost
factor is \(E(x)\). To compute modulo \(v^g\) it suffices to keep
\(2^b<2g\) and the first \(g\) rows and columns. Indeed each
omitted positive cost is at least \(g\), or a visited column already
costs \(g\). The carry equation is \(2j-i\) as in the earlier proof.
Summing the digits round the circle gives the sum of the outgoing
carries. Hence
\[
 F(v)=\sum_{a\in\mathbb F_q}E(v)^{W(a)}
        \equiv v^r\operatorname{tr}(M^r)\pmod{v^D}.
\]
The empty configuration cancels over the full field. Each surviving
nonempty configuration has a unique cycle of positive carries.
When \(g\le0\) the series vanishes at this precision and \(B_0=1\).

For \(g>0\) put \(T(v)=\operatorname{tr}(M^r)\bmod v^g\).
In the variable \(u\), coefficient \(D-1\) after division by \(1+u\)
extracts exactly the exponents divisible by \(D\), by Lucas' theorem.
Change variables in this formal residue using
\((E(v)-1)^D=v^D(1+O(v^D))\) and
\(v E'(v)/E(v)=\sum_{j\ge0}v^{2^j}\). Removing the artificial term
at zero yields
\[
 \boxed{B_0=1+\sum_{2^j\le g}[v^{g-2^j}]T(v)\pmod2.}             \tag{3}
\]
Only \(1+\lfloor\log_2 g\rfloor\) coefficients enter the last step.
The present algorithm still generates the intervening coefficients.

At \(v=0\) only column 1 survives and \(M_{11}=1\). The simple unit
eigenvalue lifts to \(\rho=1+O(v)\), and the complementary block
is divisible by \(v\). Thus when \(r\ge g\),
\(T=\rho^r=\rho^{-g}\bmod v^g\) because \(\rho^D=1\bmod v^D\).
The left eigenvector with first entry 1 determines \(\rho\) degree
by degree. For \(r<g\) the code instead factors
\(\det(1+sM)\) by successive Schur complements. At carry \(i\)
the pivot is 1 plus the series of walks from \(i\) back to \(i\)
with every internal carry greater than \(i\), by eliminating the
higher carries first. The logarithmic derivative multiplied by \(s\)
gives \(\sum_{k\ge1}s^k\operatorname{tr}(M^k)\) in characteristic two.
The \(r\)-th contribution of this pivot has valuation at least
\(r(i-1)\).

### What happens beyond the first eigenvalue?

All leading principal minors of \(([x^{2j-i}]E(x))\) equal 1.
Write \(E(x)=A(x^2)+xB_1(x^2)\). Its logarithmic derivative gives
\(A=(1+\Theta)B_1\) with \(\Theta(T)=T+T^2+T^4+\cdots\) and
\(B_1(0)=1\). A left null vector at size \(n\) gives a polynomial
\(x^2P(x^2)+xR(x^2)\) of degree at most \(n\) whose product with
\(E\) has even coefficients zero through \(2n\). Thus
\((1+\Theta)P+R=0\bmod T^n\). Taking the norm with the other root
of \(Y^2+Y=T\) gives \(R^2+PR+TP^2=0\bmod T^n\).
Its degree is at most \(n-1\). For nonzero inputs the leading
degrees of \(R^2\) and \(TP^2\) have opposite parity and their
maximum exceeds the degree of \(PR\). This forces \(P=R=0\).

Consequently the \(k\)-th coefficient of \(\det(1+sM)\) has
valuation exactly \(k(k-1)/2\). Only the first \(k\) columns can
give the minimum. At slope \(j-1\), substitute \(s=v^{1-j}Y\)
and divide out the common power of \(v\). The reduction is
\(Y^{j-1}(1+Y)\). The simple root at 1 lifts, giving a unique
eigenvalue \(v^{j-1}\sigma_j\), \(\sigma_j(0)=1\).
The coefficients converge as the matrix grows because the column
costs grow. For each finite precision the trace stabilizes, so
\[
 F(v)=\sum_{jr<D}v^{jr}\sigma_j(v)^r\bmod v^D .
\]
In particular a single shared mode covers \(D\le2r\). At isolation
the displayed sum has \(\lfloor(D-1)/r\rfloor\) terms. This
description leaves possible cancellations in (3) open.

## Measurements and the remaining cost

[The implementation](unit.py) and [record](unit.json) give 53
class-zero bits at \(D=536870912\) for prime exponents with
gaps through 1,023. Of these 28 are odd. The [independent check](check_unit.py)
recovers the logarithm by powering a trace polynomial in the cyclic
ring of order 32,767, verifies the opposite eigenvector to 1,023
bits and extracts each class by binary elimination in powers of
\(E\). All six overlapping four-trace results agree. Sixteen rows
have a verified prime factor \(2kp+1\) with \(k\le300\). Seven of
those composites have odd class zero, including \(p=536870717\)
at the new gap 197, with divisor 4,294,965,737.
The checker also reconstructs all 1,008 series bits at the isolating
resolutions for \(p=11,13,15,17,19,21\) from 1,426 factorizations.
The respective bits are 0, 1, 0, 1, 1, 0. [Recorded checks](check_unit.json)

For \(D=2^h\) the number of odd indices in (1) with valuation
below \(h\) is
\[
 1+\sum_{j=0}^{h-5}a_j,\qquad
 a_0=1,\quad a_{j<0}=0,\quad a_{j>0}=a_{j-1}+a_{j-4}.
\]
The leading and trailing ones of \(n>1\) cost four together.
Each intervening zero costs one and each one costs four. The checker
raises a positive recurrence matrix by repeated squaring with interval
arithmetic. At \(p=337223773,\ h=168611885\) the base-two logarithm
of the count has floor **78,397,513**, down from a lower bound of
273,582,254 for one weight in the original product.

These terms really affect the full series individually at the search
exponents. For \(n>1\) with \(b=v_2(\lambda_n)<h\), remove its whole
trace. The first difference has degree \(r+2^b-w(n)<D\).
Each rotated index needs precisely its complementary singleton bits
to reach that degree without carries. Higher-cost factors cannot
enter at that degree. The \(r\) rotations give odd parity. This
argument concerns the full series. A direct computation of the
sparse sum (3) might avoid the individual terms. Enumerating
the traces or generating \(D-r\) coefficients remains infeasible.

Run in this directory. The checker needs python-flint.

    rtk proxy nice -n 19 python3 -B unit.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check_unit.py
