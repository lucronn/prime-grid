# Finite section ranks inside the Lambert series tower

Work over \(\mathbf F_2\), with \(t=\Delta(q)=\sum_{x>0\ \mathrm{odd}}q^{x^2}\).
Take the tower equations \(x_0=t\) and
\(x_j(x_j+x_{j-1})=t^{2^{j+1}}\), choosing \(x_j=t+\cdots\).
Put \(d_j=2^j-1\), \(W_0=Y_0=1\) and
\[
 W_j^2+W_j W_{j-1}=t^{d_j},\quad W_j(0)=1,\qquad
 Y_j=1/W_j,\quad V_j=t/x_j=Y_j^2.
\]
Indeed \(x_j=t W_j^2\) solves the tower equations with the designated leading term.
For a series \(H\), write
\(\Lambda_a^{(k)}H=\sum_{n\ge0}[t^{2^k n+a}]H\,t^n\) for \(0\le a<2^k\).

## Bounds and scope

Set \(D=2^i\). The following ranks hold after retaining just \(3D^2\)
coefficients of each section.

* The \(D\) sections \(\Lambda_a^{(i)}Y_i\) have rank \(D\).
* For \(5\le k\le i\) the following fixed-offset sections of \(V_i\)
  on odd tails have rank \(i-4\) when \(i\ge5\).
  \[
    \sum_{n\ge0}[t^{2^k(2n+1)-16}] V_i\,t^n
      =\Lambda_{2^{k-1}-8}^{(k)}Y_i .
  \]

The input precision needed is \(3D^3\) coefficients of \(Y_i\) or \(6D^3\)
of \(V_i\). At \(m=332192808\), \(i=110730944\) satisfies
\(6D^3<2^{m+28}\). A shared linear basis for all sections in the first
family would require at least \(2^{110730944}\) elements. The second
family already requires 110,730,940 for its range of depths. These bounds
concern an **intermediate tower layer** at high precision. They leave open
algorithms that exploit the specific final depth \(k=m\), its 27-bit
tails, cross-layer cancellations or a nonlinear representation.

## Field degree and expansions at zero

Let \(L_j=\mathbf F_2(t,W_j)\). It contains the earlier layers since
\(W_{j-1}=W_j+t^{d_j}/W_j\). Each step is quadratic. To prove this
inductively, set \(Z_j=W_j/W_{j-1}\). The equation is
\[
 Z_j^2+Z_j=t^{d_j}/W_{j-1}^2 .
\]
In each earlier quadratic step the relative traces of \(W_h\) and
\(1/W_h\) are \(W_{h-1}\) and \(W_{h-1}/t^{d_h}\) by the sum and
product of the two roots. Thus the trace of \(1/W_{j-1}\) to \(L_0\)
is \(t^{-d_{j-1}}\), including \(j=1\). The right side traces to
\(t^{d_j-2d_{j-1}}=t\). A root in \(L_{j-1}\) would give
\(z^2+z=t\) in \(L_0\) by tracing, impossible by the odd pole at infinity.
Consequently \(L_i/L_0\) is separable of degree \(D\).

At \(t=0\), every Laurent expansion with \(W_{j-1}\) of order
\(\ell\le 2^{j-1}-1\) gives two expansions. The right side of the
equation for \(Z_j\) has positive order \(d_j-2\ell\), hence one
solution of this order by repeated squaring and another with constant
term 1. The two orders of \(W_j\) are \(\ell,d_j-\ell\).
Induction gives exactly one branch of \(Y_i\) of each order
\(0,-1,\ldots,-(D-1)\).

## Sections on every branch

Write \(\Lambda_b=\Lambda_b^{(1)}\). The equations imply
\[
 Y_j=Y_{j-1}(1+t^{d_j}Y_j^2),\qquad
 \Lambda_bY_j=\Lambda_bY_{j-1}
   +t^{2^{j-1}-b}Y_j \Lambda_{1-b}Y_{j-1}.
\]
Together with ordinary product expansion this places all iterated
sections in \(L_i\). On any zero branch they take the sections of the
corresponding Laurent series, allowing negative indices. Indeed applying
the embedding to \(H=\sum_a t^a(\Lambda_a^{(k)}H)^{2^k}\) gives the
unique decomposition by exponent residues.

For the first family, the branch of order \(-\ell<0\) gives a simple
pole in section \(D-\ell\) and no pole for smaller indices. This
triangular system forces every coefficient of a linear relation except
possibly that of section zero to vanish. Section zero has constant term
1 on the principal branch. For the second family put \(s=2^{k-1}-8>0\).
The largest pole order of \(\Lambda_s^{(k)}Y_i\) across branches equals
\(D/2^k\), attained on the branch of order \(-D+s\). These maxima are
distinct as \(k\) varies, so a nonempty sum retains its largest pole.

## Why the finite cutoff suffices

Each \(W_j\) is integral and a unit at every finite nonzero place by
its monic equation and the product of its roots. At infinity, normalize
the pole order of \(t\) to 1 on each extension. The equation gives
\(W_j\) pole order \(d_j/2\) by induction since \(W_{j-1}\) has strictly
smaller pole order. A monomial \(M=t^e\prod Y_j\) therefore has pole
order \(H=e-\sum d_j/2\), allowing negative orders. Repetitions reduce
without increasing \(H\) by
\[
 Y_j^2=t^{-d_j}(1+Y_j W_{j-1}),\qquad
 W_{j-1}=1+\sum_{h<j}t^{d_h}Y_h .
\]
Repeated reduction terminates since a repeated factor is removed or
replaced by one of smaller index. Now at most \(i\) factors remain and
\(e\le H+D\).

The section recursion shows that every monomial of \(\Lambda_bY_j\)
has pole order at most \((1-b)/2\). In the product expansion choose
bit \(b_j\) from each factor. The resulting power of \(t\) outside the
sections is \((e+\sum b_j-b)/2\) for matching parity. Each monomial of
\(\Lambda_b M\) therefore has pole order at most
\(e/2+i/2\le H/2+D\). Starting with \(Y_i\) and reducing repetitions
after each step bounds the pole order of every section at infinity by
\(2D\), with no other possible poles except at zero.

For any nonzero linear combination, its field norm to \(L_0\) has pole
order at most \(2D^2\) at infinity. At zero all \(D-1\) other branches
have pole order at most \(D\). If the first \(3D^2\) principal
coefficients vanished, the norm would have a zero of order at least
\(3D^2-D(D-1)>2D^2\) there. A nonzero rational function with no further
poles cannot have such a zero. This proves both finite bounds.

[Small independent checks](check.py) · [Recorded ranks](ranks.json)

Run `python3 -B check.py` to replay. The check uses integer multiplication
with separated coefficient lanes, verifies the resulting series against
the Lambert sums through \(q^{511}\), and measures rank on \(4D\)
columns for layers 1 through 6. The shorter empirical cutoff is specific
to these controls.
