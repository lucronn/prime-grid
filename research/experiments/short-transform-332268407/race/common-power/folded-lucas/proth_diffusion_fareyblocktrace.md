# A common square-index trace for any batch of labels

For a nonempty subset of the [quadratic pool](proth_diffusion_fareypool.md)
write
\[
 M=332\,192\,807,\quad A_i=29(3073+6i)^2,\quad
 n_i=1+2^M A_i,\quad t=\#\{i\},\quad L=\tfrac12\sum_i(n_i-1).
\]
One binary polynomial gives the [primitive parity](proth_diffusion_fareywhole.md)
on every label in the batch, even when labels share factors. It gives
the [group answer](proth_diffusion_fareyhash.md) as one trace. Its
phase depends only on the order of a root modulo 12.

The explicit polynomial before taking squares is a product of
geometric sums. Taking squares of the indices produces an array
whose exact low-to-high binary representation needs at least
\(2^{332\,192\,806}\) linear states for a power-of-two block.
Changing the weights while keeping the residue conditions and at
most doubling the radius still needs over \(2^{332\,192\,772}\)
states. A direct scalar evaluation remains open.
[Integer and finite-field replay](proth_diffusion_fareyblocktrace.py)

## Fold every label at once

Work over \(\mathbf F_2\). Set \(E_n(X)=1+X+\cdots+X^{n-1}\).
Use
\[
 W(X)=X^{-L}\prod_i E_{n_i}(X)
     =1+\sum_{j=1}^{L} w_j(X^j+X^{-j}).
\]
The product is symmetric, and evaluation at one fixes its central
coefficient. At any selected \(n=n_i\), reduction modulo \(X^n-1\)
gives \(E_n(X)\). Indeed every shift fixes \(E_n\) in the quotient,
and the other factors have value one at one. Hence for each pair of
nonzero residues \(a,-a\), the sum of \(w_j\) for positive indices
in the pair is one.

Form the two ordinary polynomials
\[
 G(Y)=\sum_{j>0}w_j Y^{j^2},\qquad J(Y)=G(Y)+G(Y^3).
\]
For a polynomial \(F\), write \([r]_n F\) for the sum of coefficients
with exponent \(r\bmod n\). By the paired residue property,
\[
 [1]_n G=\tfrac12\#\{x\bmod n:x^2=1\bmod n\}\pmod2 .
\]
This is \(2^{\omega(n)-1}\bmod2\). Each label is \(17\bmod24\),
so 3 has Jacobi symbol \(-1\) and \(3x^2=1\bmod n\) is impossible.
Thus \([1]_n J=[1]_n G\). A prime power \(n=p^e\) would have odd
\(e\) by reduction modulo three, then \(2^M\mid p-1\) because
the geometric quotient is odd. Since \(n<2^{2M}\), this forces
\(e=1\). Both bits therefore equal the prime indicator.

## The trace phase is an order character

For \(d\) coprime to six write \(\delta(d)=(1-(3/d))/2\) using
the Jacobi symbol. This bit is one at \(d=5,7\bmod12\).
For every root \(\zeta\) of exact order \(d\mid n\) in an
algebraic closure of \(\mathbf F_2\),
\[
                  \boxed{J(\zeta)=\delta(d).}
\]

To prove this, \([0]_n J=0\) by cancellation. For \(r\ne0\bmod n\),
count the solutions to \(x^2=r\) and \(3x^2=r\) in opposite pairs.
At \(p^e\parallel n\) with \(p^e\mid r\), either equation has
\(p^{\lfloor e/2\rfloor}\) local solutions. At each remaining
prime the number is zero or even. Thus two or more remaining
primes force even parity after pairing. With just one such prime,
write \(\nu_p(r)=e-k\), \(1\le k\le e\). Odd valuation precludes
solutions. Even valuation gives zero or \(2p^{(e-k)/2}\) roots
for each equation according to the square class of the unit.
Exactly one equation is solvable precisely when \(\delta(p)=1\).
Consequently
\[
 J(Y)\bmod (Y^n-1)
 =\sum_{p^e\parallel n}\delta(p)
   \sum_{\substack{1\le k\le e\\ k\equiv e\bmod2}}
   \sum_{\substack{1\le a<p^k\\p\nmid a}}Y^{a n/p^k}.
\]
The innermost sum at \(\zeta\) is the difference of two full
geometric sums. In characteristic two it equals one just when
\(\nu_p(d)=e-k+1\). The surviving \(k\)'s therefore pick out the
odd valuations of \(d\), proving the phase formula.

Summing over the roots of every label gives
\[
 \bigoplus_i [1]_{n_i}J
      =\sum_i\sum_{\zeta^{n_i}=1}\zeta^{-1}J(\zeta).
\]
This uses additive orthogonality and the oddness of each \(n_i\).
Repeated roots from different labels cancel in pairs. Equivalently
form \(D(Y)=\prod_i(1+Y^{n_i})\) and the formal series
\[
        T(Y)=Y\left((t\bmod2)+YD'(Y)/D(Y)\right)
             =\sum_i Y/(1+Y^{n_i}).
\]
The answer is the coefficientwise dot product of \(J\) and \(T\).
This formula gives the group parity directly. The
[unit permutation sign](proth_unit.md) uses the unit classes of
one modulus and the [cycle construction](proth_divisor_cycles.md)
asks for a high-order pole of a permutation resolvent.

## How far can the common weights be shortened?

Allow any symmetric \(W\) with central coefficient one and the
paired residue property on all selected moduli. Let \(\ell\)
be its radius. Then \(X^\ell W\) must contain
\(P=\operatorname{lcm}_i E_{n_i}\) as a factor. Conversely \(P\)
is reciprocal of even degree and \(P(1)=1\). To see this, the
roots of each \(E_n\) are simple and paired by inversion, excluding
one. Centering \(P\) gives the desired reduction at every \(n_i\),
since a multiple of \(E_{n_i}\) with value one at one reduces to
\(E_{n_i}\). Thus the minimum radius is \(\deg P/2\).

The degree lost in the lcm is bounded by summing pairwise overlaps.
Each pair shares exactly \(\gcd(n_i,n_j)-1\) roots. The GCD
divides \(|A_i-A_j|<2^{63}\) as the labels are distinct and odd.
Hence
\[
      0\le 2L-\deg P < 2^{114}.
\]
For all \(2^{26}\) labels, \(L=105178952057664016769613824
\cdot 2^{M-1}\). The savings in positive positions are below
\(2^{113}\).

## Width of the square-index coefficients alone

For a polynomial \(F\) and dyadic cut \(Q\), let the column \(h\)
and row \(a\) entry be \([Y^{hQ+a}]F\), \(0\le a<Q\).
If a binary linear-state procedure reads the low bits of the
exponent and passes \(w\) coordinates to the high bits, this table
factors through dimension \(w\). The next bounds apply to the
coefficients *after* eliminating \(j\), over any field.

### Any common weights up to twice the original radius

Take \(Q=2^{M+25}\), \(A=(\max_i n_i-1)/2\), and \(\ell\le2L\).
The largest label forces at least \(A\) positive indices with
\(w_j=1\), one per pair. Since \(Q<A/4\) and
\(\ell\le 2t A\le2^{27}A\), deleting \(j\le Q\) and
\(2^{29}\mid j\) leaves more than \(A/2\) indices.

At \(v=\nu_2(j)\le28\), a given square modulo \(Q\) has at most
\(4\cdot2^v\) preimages in a complete period. Divide by \(2^{2v}\),
use the four square roots of an odd square modulo a power of two
of exponent at least three, and restore the free \(v\) bits.
There are fewer than \(2^{28}A/Q\) periods including a partial
one. Thus more than \(Q/2^{59}=2^{M-34}\) distinct low rows occur.
For each selected \(j\), the gap \(2j-1>Q\) makes its column
contain just one square. This proves the bound on \(G\).

For \(J\), each of those columns has at most one additional entry
from \(3k^2\), since such a \(k\) must exceed \(Q/2\).
No positive square equals three times another square. A column
basis for these columns must cover all their nonzero rows. This
gives rank greater than \(2^{M-35}\).

### Explicit product on a power-of-two batch

Set \(R=2^{M+2}\) and \(Q=Rt^2\). Since \(t\) is a power of two,
\[
             X^L W(X)=\frac{\prod_i(1+X^{n_i})}{1+X^t}.
\]
Consequently \(w_{L-it}=1\) for \(0\le i<R\), since
\(Rt<\min n_i\). For these indices \(j=L-it\) we have
\(j>3L/4\) and \(2j-1>Q\) by \(29\cdot3073^2-8>4t\) and
\(29\cdot3073^2>80\). The full column through \(3j^2\) contains
only this entry. Other triple squares are too far away, and
\(3j^2-L^2>Q\).

The residues \(y=j/t\bmod R\) run through all residues. Select
odd \(y<R/4\). Their squares are distinct modulo \(R\), since
equal odd squares imply equal or opposite residues modulo \(R/2\).
Multiplication by three is invertible there. These give an identity
minor of width \(R/8=2^{M-1}\) in the paired polynomial.
The bounds concern constructing separate arrays before contraction.
They allow a different digit order or a direct calculation of the
scalar trace.

## Checks

The replay tested 40 small batches with the product, minimum and
modified weights. Of the 492 reductions, 210 were positive, including
six deliberate tests of the nonprime power 125 outside the target
family. All residue coefficients matched the local formula, and
27 batches had shorter lcm selectors. It checked the order phase
at 778 roots over fields of sizes 256 and 4,096 and enumerated
16 identity minors up to width 128.

One low-priority thread used 0.2137 internal CPU seconds, 0.43
elapsed and 28,229,632 peak resident bytes. A development run
preceded the finite-field checks. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyblocktrace.py
~~~
