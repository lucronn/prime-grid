# Aligning the guarded theta cut with the cyclic length

## Test · 2026-12-19

On the [shared row](prime_row_shared.md), compare changing
the two **unary coefficient** endpoints to changing
the **factor** endpoints in a finite Jacobi product.
Require exactness or a quantified additional failure
probability at the actual accepted reads. Count boundary
terms after combining all powers of either public symbol.
For the finite corrections try a direct sum over one
coordinate of the ellipse. Use the existing fixed slope
and anchor laws without changing the wheel or proof.

Write \(H=332192840=2k,\ X=2^H,\ l=2^{21}-1\),
\(R=s/96,\ M=lR,\ r=(A-31)/96\), and let \(r_*\)
be the read index of the largest possible anchor. Then
\(0<r\le r_*<R/16\). For \(a=3,16\) and \(b=1,11\),
respectively, put
\[
    \Theta_{a,b}(z)=\sum_{j\in\mathbb Z} z^{a j(j-1)/2+bj},
    \quad F=\Theta_{3,1}=E,\quad G=\Theta_{16,11},
    \quad C=FG .
\]
Indeed \(x=|6j-1|,\ y=|16v+3|\) index the two
positive coordinate lists exactly once. The coefficient
\(C_t\) is the ordinary marker at \(96t+31\). The required
word is \(\sum_{i<l} C_{r+iR} T^i\), with \(T\) the
public degree-21 or degree-42 symbol. In both cases
\(T^l=1\), so one can reduce modulo \(1+z^M\)
before the public quotient. The original common
clips are both through \(U=(l-1)R+r_*\), inclusive.

## Coefficient endpoints

Any two endpoints \(b,c\ge U\) with
\(b+c<(2l-1)R+\min r\) give exactly the same words
at every accepted address. All larger diagonals
reachable at the read residue are among the guards
\(l,\ldots,2l-2\), which exclude every representation
individually. In particular take both endpoints
**through \(M-R/2\)**. If the second clip can depend
on this anchor, use all of \([0,M)\) on the first
side and through \((l-1)R+r\) on the second.

Taking **both** through \(M-1\) adds at most one
unknown bit times \(T^{l-1}\). Its only possible
source is the unguarded diagonal \(2l-1\), at
\(t=(2l-1)R+r\). For **exact repair** form the
tails \(F_c,G_c\) of the two unary lists on
\([M-R,M)\), shifting both down by \(M-R\).
The correction bit is
\[
           [z^r]\big(F_cG_c\bmod (1+z^R)\big).
\]
Indeed both coordinates of every such alias
lie in these tails. Their sum after shifting is
\(R+r\), and the only other possible sum \(r\)
is on guard \(2l-2\) and contributes nothing.
XOR the correction bit times \(T^{l-1}\) into the
word. This single **binary length-\(R\) product**
also serves all reads. It remains costly. Even
the first corner list before local projections
contains more than \(2^{k-29}\) terms. The
interval in \(x\) has length
\[
 \sqrt{24M+1}-\sqrt{24(M-R)+1}>12R/2^k>2^{k-26},
\]
and one integer in three is coprime to six up
to endpoint rounding.

Two alternatives avoid evaluating that correction.

* Keep the original output. At fixed slope the
  extra physical label \(A+(2l-1)s\) is reduced
  modulo \(m\). In particular its residue at a guard
  \(p_g\) is \(g-(2l-1)\), nonzero since the absolute
  difference is at most \(l-1<p_g\). Both unary
  degrees on this diagonal lie in
  \([M-R+r+1,M-1]\), so \(|4x^2-3y^2|<s\).
  In the angle of \((2x,\sqrt3 y)\) this confines
  \(|\cos(2\phi)|<1/(2l-1)\). The relative quadrant
  measure is below \(2^{-21}\) by
  \(2\arcsin(x)/\pi\le x\).
* Alternatively collect parity too, with polynomial
  \((1+T)g_*(T)\) still dividing \(1+T^l\).
  Discard the original last label and let its
  observed bit be arbitrary. Two distinct supports
  of size at most \(t=1,2\) away from this label,
  even with different last bits, would differ in
  at most \(2t+1\) positions. The parity check
  forces an even difference. The first \(2t\)
  power sums vanish by the odd syndromes and
  squaring. For any nonempty difference of size
  at most \(2t\) the first that many equations
  have an invertible Vandermonde matrix times
  an invertible diagonal, a contradiction. Try
  both possible last bits and validate the remaining
  support. The lost true prime at this one position
  costs less than \(2^{-22}\) per accepted draw
  by the reduced progression upper rate
  \(29/((H-27)\log 2)\), its GRH endpoint allowance
  and acceptance above .896.

For the first price, apply the [shell count](prime_cache_edges.md)
to the extra diagonal before guard rejection. The
full mean is below 1.2. Its main term through
\(2^{20}\) is less than one and the new factors
increase it by at most
\[
 \exp\!\left((155611-82025)/2^{20}+.110\right)<1.2
\]
by the [wheel census](prime_row_shared.md). The
main term is independent of the shell's inner radius.
For this shell below \(2X\) the width in norm is
\(mK>X/2^{57}\). Square tiles of side \(2^{k-160}\)
give a relative count error below \(2^{-80}\)
even including the sector rays, as a fraction
of the full shell. Indeed the two arcs, axes
and rays meet fewer than \(64\cdot2^{160}\) tiles,
the shell area exceeds \(X/2^{60}\), and each
residue count in a tile has relative error below
\(2^{-290}\) since \(m<2^{k-456}\).
Dividing the restricted expectation by .896 gives
an extra loss below **\(2^{-20}\) per accepted read**.
Even at four reads the total is below \(2^{-18}\).
These allowances use no independence of the last
bit and the genuine row.

## Finite Jacobi products

Work in characteristic two. The finite triple product
is
\[
\begin{aligned}
 J_{a,b,N}(z)
 &=\prod_{j=1}^N (1+z^{aj})(1+z^{a(j-1)+b})(1+z^{aj-b})\\
 &=\sum_{j=-N}^N z^{a j(j-1)/2+bj}\,
     (q;q)_N {2N\brack N+j}_q,\qquad q=z^a .
\end{aligned}
\]
Here \((q;q)_N=\prod_{j=1}^N(1+q^j)\).
The identity follows by reversing the \(N\)
negative-direction factors and applying the finite
binomial product to the resulting \(2N\) consecutive
powers. For \(u=|j|\) the weight is
\[
        \frac{\prod_{h=N+u+1}^{2N}(1+q^h)}
             {\prod_{h=N-u+1}^{N}(1+q^h)} .
\]
Its first departure from one is at \(q^{N-u+1}\),
including the central term. Thus cutting the theta
at a square-root index and dropping the Gaussian
corrections changes terms far inside the prefix.
For instance at \(N=\lceil\sqrt M\rceil\) all
\(1\le j\le\lfloor\sqrt M/16\rfloor\) already need
their first corrections before degree \(M\) for
either unary. These are distinct first corrections
within each positive list since their exponents
increase by \(a(j-1)+b\) at the next \(j\).

For the combined product the first missing
factor indices are \(d_1=3N_1+1,\ d_2=16N_2+5\).
If distinct, the smaller is the first wrong
coefficient against \(C\). If equal, the first
error is one index later. The two equal factors
square to \(1+z^{2d_1}\) and only the Euler
side misses \(d_1+1\). These are exact finite
prefix comparisons. They do not by themselves
locate the errors on the requested residue.

### Reducing the factors first destroys the word

Write \(M=2^v M_o\), \(M_o\) odd. We have
\(v\ge d-4=111070093\) since both terms in the
physical step are divisible by \(2^{d+1}\).
Among the ordinary Euler factors with index
at most \(M/2^{25}\), those at \(M_o j\),
\(1\le j<2^{v-25}\), contain at least
\[
     \sum_j 2^{v_2(j)}=(v-25)2^{v-26}>2^v
\]
copies of \(1+z^{M_o}\) by Frobenius. Thus the
literal product already vanishes modulo
\((1+z^{M_o})^{2^v}=1+z^M\) and in both public
quotients. Neither guarded zeros nor choosing a
different high endpoint rescues this order of
operations. On the [shared-row subset](prime_row_shared.md)
of more than .575 of slopes, over \(2^{k+396}\)
actual accepted read addresses have a nonzero
word. Any correction to this zero reduction must
carry their entire signal.

## Cutting the factor list halfway

Let \(D\) use every factor of \(E\) and of the
Jacobi product for \(G\) whose **individual index**
is at most \(M/2\). The multiplicity of \(1+z^j\)
in the combined infinite product is even at
\(j=0,5,11\bmod16\), odd elsewhere. Since two
omitted indices already sum to more than \(M\),
for \(t=r+iR<M\) we have exactly
\[
 C_t=D_t+
     \bigoplus_{\substack{0\le h<t-M/2\\
                      h\bmod16\notin\{0,5,10\}}} C_h .       \tag{1}
\]
The low \(D_h\) equal \(C_h\) on this range, and
\(t=5\bmod16\) since \(A=-1\bmod 2^d\) and
\(R=0\bmod16\). This explains the reflected
exclusion classes. The last \((l-1)/2\) slots
have nested boundary sums, the earlier slots
none. Generating \(D_t\) itself still requires
an ordinary truncated coefficient.

After summing (1) with weights \(T^i\), every
appearing \(C_h\) has coefficient
\(\sum_{i=i_0}^{l-1}T^i\) with \(0<i_0<l\).
This is nonzero in each field because both
\(\beta\) and \(\beta^3\) have order \(l\).
At **every** allowed address this includes
all \(h=1\bmod16\) with
\[
                  X/8<96h+31<X/4 .
\]
Indeed the largest bound \(t-M/2\) corresponds
to a physical endpoint \(A+(l/2-1)s>X/4\)
by the actual step \(s=m\Delta-t_{\rm CRT}\)
and \(l s> .99X\). The progression is
\(127\bmod1536\). Under Dirichlet GRH the
[two-endpoint estimate](quadratic_line_radius_strip_grh.md)
gives more than \(2^{H-43}\) primes there.
The main term exceeds \(2^{H-14}/\log X>
2^{H-42}\) and the error is below \(2^{k+29}\).
Every one gives \(C_h=1\). These nonzero
contributions are at lower addresses, outside
the guard argument. This count concerns the
explicit boundary expansion after merging equal
indices, allowing further cancellations in its sum.

### Reducing a boundary sum to one-coordinate counts

There is a direct reduction for the prefix
in (1) with upper bound \(n=t-M/2>0\).
For \(x>0\) coprime to six with \(u=(x^2-1)/24<n\)
put \(Y=\lfloor\sqrt{32(n-u)+8}\rfloor\).
Count the integers \(v\) in
\[
                  -Y\le16v+3\le Y
\]
excluding \(v=3(c-u)\bmod16\) for \(c=0,5,10\).
Indeed \(8v^2+3v=((16v+3)^2-9)/32=11v\bmod16\).
The count uses one interval length and three
floor differences. XOR its parity over \(x\).
This evaluates the entire prefix without querying
the individual \(C_h\). For the last prefix alone,
\(n>X/1024\) and all positive \(x\le2^{k-4}\)
coprime to six qualify. A literal implementation
therefore still visits more than \(2^{k-6}\)
first coordinates, over \(2^{k-73}\) years
even at one bit per visit and 320 decimal GB/s.
The same prefix at several nearby anchors could
share a common subtotal but still needs that first
subtotal and the differences.

These analytic controls leave the existing
16,096,586–17,645,511 second acquisition allowance
for all reads, setup overruns, verification and
retries. No production calculation or timing was
run. A small replay can form the two finite Jacobi
products and their Gaussian weights independently,
compare (1) and the square-root sum at every
eligible residue, and check the two full unary
clips against the predicted sole erased position.
