# Recovering sparse prime indices from small modular products

For the [Riesel block](../folded-square/batch.md) put
\[
 m=332192808,\quad k_0=2^{30}+1,\quad L=2^{27},\quad
 n_j=(k_0+6j)2^m-1\quad(0\le j<L).
\]
A product modulo a 31-bit prime identifies the index if exactly one
input is prime. Eight products identify every prime index if at most
four inputs are prime. The products use divisor progressions and
Möbius weights. Their direct evaluation is still exponential in \(m\).

## Choosing the field

Take the primes
\[
 \ell=1{,}000{,}000{,}289,\qquad q=2\ell+1=2{,}000{,}000{,}579 .
\]
Modulo \(q\) the inputs equal \(a+bj\) with
\(a=965058691,\ b=656903799,\ b^{-1}=698017033\). The indices modulo
\(q\) giving \(0,1,-1\) are \(852393492,1550410525,154376459\), all
outside the block. Also, opposite residues would require
\(i+j=1704786984\bmod q\), impossible since \(i+j\le2L-2\).
Thus every \(n_j^2\) is a distinct nonidentity element of the subgroup
of squares, which has prime order \(\ell\) and generator 4.

For integers \(d\) coprime to \(q\), let
\(\chi(d)=\log_4(d^2\bmod q)\in\mathbf F_\ell\). It satisfies
\(\chi(xy)=\chi(x)+\chi(y)\). Every divisor of every input is a unit
modulo \(q\), and every \(\chi(n_j)\) is nonzero.

## Computing the products by progressions

Let \(X=n_{L-1}\), and let \(\mu\) be the Möbius function. For
\(0\le t<8\) form
\[
 B_t(d)=\sum_{\substack{0\le j<L\\d\mid n_j}}j^t\bmod\ell,\qquad
 Z_t=\prod_{\substack{1<d\le X\\(d,6q)=1}}
 (d^2)^{-\mu(d)B_t(d)}\bmod q ,
\]
where \(j^0=1\) also at zero. The exponents may be reduced modulo
\(\ell\). Divisors sharing a prime with \(6q\) occur in no input.

For each \(d\), the indices start at
\(j_0=(2^{-m}-k_0)6^{-1}\bmod d\) in \([0,d)\) and proceed by \(d\).
If \(j_0<L\), there are \(c=1+\lfloor(L-1-j_0)/d\rfloor\) indices.
To compute all the sums from this progression define
\(S_v(c)=\sum_{i=0}^{c-1}i^v\bmod\ell\). Telescoping gives
\[
 (v+1)S_v(c)=c^{v+1}-\sum_{u<v}\binom{v+1}{u}S_u(c).
\]
Every division here is invertible. Expanding \((j_0+di)^t\) by the
binomial theorem gives \(B_t(d)\) from the \(S_v(c)\). Restricting
the block to either half only changes the progression endpoints.
The group products require no discrete logarithm at individual divisors.

For any input \(n\),
\[
 -\sum_{d\mid n}\mu(d)\chi(d)=
 \sum_{r\mid n,\ r\ \mathrm{prime}}\chi(r)
 \sum_{S\subseteq\{u\mid n:\ u\ \mathrm{prime},\ u\ne r\}}(-1)^{|S|}.
\]
This follows by assigning the term \(\chi(r)\) of each squarefree
divisor to its prime \(r\). The inner sum vanishes unless \(n\) is a
prime power. Each \(n_j\) is 7 modulo 8 and hence not a square.
For an odd power \(r^e=n_j\), the quotient \((r^e+1)/(r+1)\) is odd,
forcing \(r\ge 2^m-1>\sqrt X\). That rules out \(e>1\).
Therefore, writing \(I\) for the set of prime indices,
\[
 \boxed{Z_t=\prod_{j\in I}(n_j^2)^{j^t}\bmod q,\qquad
 A_t=\log_4 Z_t=\sum_{j\in I}\chi(n_j)j^t\bmod\ell.}
\]

## Decoding

If \(I=\{j\}\), take \(z=Z_0^{(q+1)/4}\bmod q\) since \(q=3\bmod4\).
Exactly one of \((\pm z-a)b^{-1}\bmod q\) is in the block and gives
\(j\). No logarithm is needed. If \(I\) is empty the product is 1,
which has no candidate index. Multiple hits can imitate a singleton.
For example, the synthetic sets \(\{0,9\}\) and \(\{76932989\}\) both
give \(Z_0=350919101\). A returned index needs independent verification,
for example by the [deterministic Lucas test](../folded-square/batch.md).

For \(h=|I|\le4\), read \(A_0,\ldots,A_7\) using one table of 31,623
baby steps for the eight discrete logarithms. The Hankel matrix
\(H_s=(A_{u+v})_{0\le u,v<s}\) equals \(V_s W V_s^t\), where
\(V_s=(j^u)_{0\le u<s,\ j\in I}\) and \(W\) is diagonal with nonzero
entries \(\chi(n_j)\). The \(h\) indices are distinct modulo \(\ell\),
so \(V_h\) and \(H_h\) are invertible for \(h>0\). It follows that
\(H_4\) has rank exactly \(h\), even when individual moments vanish.

For \(h>0\) solve
\[
 H_h(c_0,\ldots,c_{h-1})^t=-(A_h,\ldots,A_{2h-1})^t .
\]
The unique solution gives \(x^h+\sum_{u<h}c_u x^u=\prod_{j\in I}(x-j)\),
since substituting the right-hand polynomial satisfies all the equations.
The checker factors this small polynomial in \(\mathbf F_\ell[x]\)
and recomputes all products from the returned indices, including for the
empty set. With more than four hits the rank argument gives no guarantee.

## Discovery model and cost

Under the independent equal-probability model in the Riesel block study,
set \(p_0=3/(H\log 2)\) at \(H=m+30\) or \(m+31\). For one half of
size \(N=L/2\) the singleton probability is
\(u=Np_0(1-p_0)^{N-1}\). Two half-block products give a modeled
**59.642%** chance of at least one singleton, \(1-(1-u)^2\), with at
most two indices to verify. Using all eight products for the full
block gives **79.319%** probability of one to four hits, the sum of the
first four positive binomial masses. Both height choices agree to the
precision shown. These probabilities assume all products can be evaluated.

The direct scan has \((X-1)/3>2^{332192836}\) possible \(d>1\)
coprime to six before the other filters, because \(X=1\bmod6\).
Even one pass in a year would require over \(2^{332192811}\) positions
per second. The implementation also sieves Möbius values through \(X\)
on small examples. Truncating to small divisors destroys the identity.
For example, a prime input contributes only through \(d=n_j\). An
algorithm that already knows the nonempty progressions would have
substantial factor information. The [shared lattice search](../folded-lattice/proof.md)
has a much smaller exponential bound for obtaining the indicators.
The small-field calculation reduces the size of the requested answers.
An efficient way to evaluate them at prize scale remains open.

## Checks

[check.py](check.py) proves the two small primes by trial division and
checks the field conditions at the target parameters. In nine small
blocks with 151 positions including repetitions, the Möbius products
from 397 nonempty progressions matched the products from independent
trial division. The checker verified the power sums for all progressions,
including 28 with multiple indices. It recovered all hits in the six
blocks with at most four, and rejected the three larger sets.

Eight additional tests plant supports in the full-size index range and
use the affine residues to test recovery. These exercise the decoder
and leave the actual prime indices unknown. [Recorded results](result.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check.py
