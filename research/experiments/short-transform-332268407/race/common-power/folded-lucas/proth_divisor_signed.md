# A single local linear system for the 82-bit prime product

The product of **all** primes in the [67,108,864-candidate family](proth_divisor_order.md)
modulo \(K=134217773^3\) is one uniquely determined coordinate of a
consistent linear system over \(\mathbb Z/K\mathbb Z\). Each equation
involves at most three unknowns. There is also a version over the
three-element field that returns individual prime indicators. Both
are deterministic. They use multiplication by three on an index,
with neither a random seed nor an exponentiated integer in the input.

I tested the system by direct elimination, tracing cycles and
checking primality independently. The scalar extraction still needs
a fast algorithm. Tracing a successful cycle takes at least
\(2^{332192815}\) steps. I also tested whether a linear reader of
the index digits could hold the solution compactly. If there is a
prime, every exact such reader over the three-element field needs
width above **6.5 trillion**, even after reordering the digits.
[Replay](proth_divisor_signed.py)

## A sign instead of a cycle length

Let \(B=2^m,\ n=1+Bh,\ m\ge4\) even, \(h\equiv1\bmod6,\ 0<h<B\).
Then \(n\equiv17\bmod24\). On \(1\le x\le(n-1)/2\) define
\[
    3x\equiv s_x T(x)\pmod n,\quad s_x\in\{-1,1\},\quad
       1\le T(x)\le(n-1)/2,\qquad P e_x=s_x e_{T(x)}.
\]
This is the [multiplication permutation](proth_divisor_cycles.md)
with opposite residues identified and the sign retained. Set
\(r=(n+1)/3\). Then \(T(r)=1\) with positive sign.

The cycle through 1 has negative sign product exactly when
\(-1\in\langle3\rangle\bmod n\). This happens **if and only if**
\(n\) is prime under the stated hypotheses.

* At a prime, 3 is a nonsquare. Its order has 2-part \(B\), so
  the halfway power is minus one.
* Conversely suppose \(3^a=-1\bmod n\). The order at every prime
  \(l\mid n\) has the same 2-part \(2^j\) with \(j=1+v_2(a)\).
  Thus \(l=1+2^j b_l\) and \((3/l)=(-1)^{b_l}\). Since
  \((3/n)=-1\) by quadratic reciprocity,
  \(\sum v_l(n)b_l\) is odd. Multiplying the prime powers modulo
  \(2^{j+1}\) gives \(n\equiv1+2^j\bmod 2^{j+1}\), forcing \(j=m\).
  Each \(l\) is now 1 modulo \(B\). Its cofactor is also 1 modulo
  \(B\) and below \(B\), hence one.

A signed cycle of sign product \(\sigma\) contributes \(1-\sigma\)
to \(\det(I-P)\). At a prime with \(d=\operatorname{ord}_n(3)\)
there are \((n-1)/d\) cycles, all negative, and this number is odd.
A composite has at least the positive cycle through 1. Therefore
\[
         \det(I-P)\bmod 3=-[n\text{ prime}].
\]
The signed formulation avoids extracting the high Laurent coefficient
in the earlier permutation construction.

## Cutting a single equation

For a scalar input \(u\), write the following equations in an odd
modulus, replacing just the row of \(I-P\) at 1.
\[
         y_1=u,\qquad y_{T(x)}=s_x y_x\quad(x\ne r).
\]
The path from 1 to \(r\) gives a unique value
\(v=y_r=\sigma u\). Any unrelated cycle can take the zero vector.
There can be many solutions but **all give the same output**. For
\(u=1\) over \(\mathbf F_3\), the prime indicator is \((1-v)/2\).

For the product use the new family's \(m=332192816\),
\(q=134217773,\ K=q^3\). Process labels \(j\) in increasing order,
starting with \(u_0=1\). Connect the output of each block to the
next by the single linear equation
\[
 u_{j+1}=u_j+c_j(u_j-v_j),\qquad
 c_j=2^{m-1}(1+q)^j\bmod K .
\]
The encoding gives \(c_j=(n_j-1)/2\bmod K\). A positive return
keeps \(u_j\) and a negative one multiplies it by \(n_j\). Thus
\[
                  u_{2^{26}}=\prod_{n_j\ \mathrm{prime}} n_j\bmod K .
\]
This also works after deleting any proven composites. The
[28-bit count and 82-bit position decoder](proth_divisor_order.md)
applies to the result. A recovered prime still needs the independent
Proth check. The required product here is the full family answer
regardless of how the randomized gcd would behave on a particular seed.

## Why storing the solution is expensive

Consider any prime block \(p\) in this family. Write \(H=\langle3\rangle\),
\(d=|H|\), \(I=(p-1)/d<2^{3225}\). The boundary solution at \(u=1\),
extended by oddness and set to zero at zero, is the function
\[
 f(3^j)=
 \begin{cases}
  1&0\le j<d/2,\\
 -1&d/2\le j<d ,
 \end{cases}
 \qquad f(x)=0\text{ off }H .
\]
On every other cycle oddness and a negative return force zero.
The chain inputs are units modulo \(q\), so they only rescale this
function. On a prime block even the **transpose solve** for extracting
the output requires the same vector up to nonzero scale. Indeed
each edge multiplies its value by its sign, so the remaining path
product at any vertex equals the total sign times the prefix product.
All other cycles are invertible. Backpropagating the chain uses
nonzero \(c_j\bmod q\) and unit later multipliers.

Use binary or ternary digits of the position \(x\) in any fixed
order. A linear state of width \(w\) multiplies an initial vector
by a matrix for each position and digit, then applies a final linear
functional. This includes a tensor train. At any cut the matrix of
values, with earlier digits as rows and later digits as columns,
has rank at most \(w\) over the coefficient field. We prove a
rank lower bound over \(\mathbf F_\ell\) for \(\ell=3\) or \(q\).
A reader over \(\mathbb Z/K\mathbb Z\) reduces to one over
\(\mathbf F_q\). Values outside the valid half interval can be arbitrary.

### A Fourier estimate on a box of digits

On the nonzero residues modulo \(p\), expand a complex function
in multiplicative characters with the coefficients normalized by
\(1/(p-1)\). Call the sum of their absolute values its Fourier norm.
The indicator of \(H\) has norm one. The norm of \(f\) is at most
\(2(1+\ln d)\). On \(H\), even frequencies vanish and odd frequencies
\(j\) have magnitude
\(2/(d|\sin(\pi j/d)|)\le1/\min(j,d-j)\) by the geometric sum.
Each frequency extends to \(I\) characters with coefficients divided
by \(I\), preserving the norm.

Write \(g_c(x)=\exp(2\pi i c f(x)/\ell)\) for \(c\ne0\bmod\ell\).
For \(\theta=2\pi c/\ell\) we have
\[
 g_c=1+(\cos\theta-1)\mathbf1_H+i\sin\theta\,f,\quad
 \mu_c=\mathbb E_{x\ne0}g_c=1-(1-\cos\theta)/I.
\]
Its Fourier norm is under \(2^{29}\), since \(p<2^{332200000}\).
Also \(1-|\mu_c|\ge 2/(I\ell^2)>2^{-3281}\), using the closest
nontrivial phase to 1 and the closest phase to minus one for odd \(\ell\).

For radix \(b\in\{2,3\}\) take the largest power \(M_0\) of \(b\)
at most \(p/4\). Restrict to \(M_0\le x<2M_0\), fixing the upper
digits. Vary the first free digits in the chosen order until the
row count \(A\) reaches \(2^{40000000}\). Split the remaining digits
into two groups, one giving \(D\) shifts just reaching \(2^{42000000}\)
and the other giving \(C\) columns. All sums of a row, column and
shift are distinct, with the fixed offset included in the row.
Thus \(ACD=M_0>p/12\), \(p/C<2^{82000007}\).

Suppose \(k\le2^{19}\) distinct rows \(a_i\) admit a relation
with nonzero coefficients \(c_i\). Put
\[
 F(z)=\prod_{i=1}^k g_{c_i}(z+a_i)-\prod_i\mu_{c_i}.
\]
Then \(F(c+d')\) has the same value of magnitude
\(\gamma=|1-\prod_i\mu_{c_i}|>2^{-3281}\) on all column and
shift choices. More generally, for any function of this centered
form with factor norms under \(2^{29}\) and factor magnitudes
at most one, its **average magnitude after summing the values**
\(\gamma=|(CD)^{-1}\sum_{c,d'} F(c+d')|\) satisfies
\[
 \gamma^4\le
 \frac{48p}{CD^2}+
 \frac{(4k\sqrt p+4k)\,2^{120k}+64k}{C}.                 \tag{1}
\]

To see this, take the fourth power via Hölder and extend the column
sum of \(|\sum_{d'} F(c+d')|^4\) to all \(c\bmod p\). Divide by
\(CD^4\). In the expansion, at most \(3D^2\) tuples of shifts have
no singleton, each costing at most \(16p\). Otherwise expand each
centered factor in characters away from the at most \(4k\) zeros
of arguments. The all-principal term has been subtracted, and the
Fourier coefficient norm per centered factor is at most \(2^{30k}\).
All roots from a singleton shift are distinct from those at any
other shift by the digit construction. Every remaining term has
a nonprincipal character at one such root. Expressing all characters
as powers of one generator gives a polynomial with a root of
multiplicity nonzero modulo \(p-1\) and at most \(4k\) distinct
roots. The multiplicative Weil estimate bounds the complete sum
by \(4k\sqrt p\). Exclusions cost at most \(4k\) more per term.
Charge the actual product at excluded arguments separately by
\(64k\). This proves (1), including conjugated factors.

The replay checks that (1) is below \(2^{-1000000}\) at the stated
sizes. This contradicts the lower bound on \(\gamma\). Consequently
sums of \(2^{18}\) distinct rows must all be different, since
subtracting two such sums uses at most \(2^{19}\) rows. For rank \(r'\),
\[
 \ell^{r'}\ \ge\ \binom A{2^{18}}
       \ \ge\ 2^{(40000000-18)2^{18}} .
\]
This gives \(r'>6.5\cdot10^{12}\) over \(\mathbf F_3\) and
\(r'>3.7\cdot10^{11}\) over \(\mathbf F_q\). A single unstructured
dense state at either bound needs more than a terabyte. Storing
whole dense transition matrices would cost far more.

### Real approximation

For the real-valued sign vector on the same type of box, choose
\(A,D\) just reaching \(2^{1000000},2^{10000000}\). Apply (1)
to \(f(x+a_i)f(x+a_j)\) for distinct rows, whose separate means
vanish, and to \(f(x+a_i)^2=\mathbf1_H(x+a_i)\) on the diagonal
after subtracting its mean \(1/I\). The normalized row Gram matrix
differs entrywise from \(I^{-1}\) times the identity by less than
\(2^{-2200000}\). The row-sum bound puts every eigenvalue between
\(15/(16I)\) and \(17/(16I)\). The singular-value bound for the
best rank approximation implies a relative Frobenius error above
one half on this box for every approximation of rank below \(A/2\).

These are limits on representing a solution or its transpose in
these models. They leave direct computation of one output coordinate
open. A [separate argument](proth_divisor_sparse.md) treats changes
to the right-hand side. Testing [short recurrences](proth_divisor_recurrence.md)
on the actual family yields additional verified composites.

## Replay

* Tracing the signed cycles on 47 inputs agreed with independent
  FLINT primality tests in all cases, including 20 primes. For
  small matrices, direct determinants, nullspaces and transposed
  systems gave the predicted results.
* Direct row reduction of five coupled families over each of
  \(\mathbf F_3,\mathbf F_{101},\mathbf F_q\) agreed with integer
  propagation. The family \(17,113,209\) gave 1,921 with one free
  variable. The family \(65,449,833\) gave 449 with four free
  variables. The pair \(833,65\) gave one.
* At \(p=151553\), the binary test box gave ranks 255 and 256
  out of 256 rows, using contiguous and alternating orders.
  At \(p=790529\), where the order of 3 is only 4,096, the
  corresponding ranks were 457 and 446 out of 512.
* Seven planted endpoint sets at full size checked the chain
  and decoder on zero through 256 selected labels. These tests
  supplied the signs synthetically.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_signed.py
