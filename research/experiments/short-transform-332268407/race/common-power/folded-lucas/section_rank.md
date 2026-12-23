# Binary rank of the square-sign table

Take a prime \(p\) in the [Riesel block](proof.md). Given \(z=t^2\bmod p\),
the [cyclic sign](cyclic_sign.md) returns the bit
\(s(t)=[t\bmod4\in\{1,2\}]\) on canonical representatives.
Allow any answer on nonsquares. Split \(z\) into its 83,000,000 low
bits and the remaining high bits. Every resulting binary matrix of
answers has rank over \(\mathbf F_2\) **greater than
1,722,249,481,250,000**.

This restricts several ways of extracting the exact sign.

* Any sum of products \(f_l(\mathrm{low})g_l(\mathrm{high})\) over
  \(\mathbf F_2\) needs at least this many terms. A linear representation
  reading the bits in order factors through its width at this cut.
  One dense vector at the required width needs **over 215 TB**.
* A scalar \(\operatorname{Tr}(a(\mathrm{low})b(\mathrm{high}))\)
  from \(\mathbf F_{2^e}\) to \(\mathbf F_2\) has binary rank at most
  \(e\), by expanding the trace pairing in a basis.
  A product of binary square matrices followed by matrix trace has
  rank at most the square of the matrix width, since
  \(\operatorname{tr}(AB)=\sum_{l,j}A_{lj}B_{jl}\).
  Its width must be at least 41,499,994.
* For **every** candidate in the block, a separate order argument
  below bounds the degree of the smallest factor of \(X^n-1\) that
  sees the primitive projector. A dense field element in such a
  component takes **over 444 TB**.

The rank bound concerns exact answers on all squares. Sparse evaluation,
nonlinear processing and extracting just the deterministic primality
coefficient by other means remain open. [Code](section_rank.py) ·
[Results](section_rank.json)

## Every small row set realizes both parities

Put \(D=2^{83000000}\), \(V=(p+1)/D\). Use rows \(0\le i<D\) and
columns \(0\le j\le V-2\) for values \(z=i+Dj\), omitting the last
partial column. For any set \(I\) of \(r\) distinct rows with
\(1\le r\le 41500000\), there are columns in which **all** these
values are squares and the sum of the \(r\) answer bits is even,
and others where it is odd.

To see this, take the simultaneous equations
\[
                      t_i^2=i+Dj,\qquad i\in I
\]
over \(\mathbf F_p\). For any nonzero linear combination of \(j,t_i\),
the sum of its additive character \(e_p(u)=\exp(2\pi i u/p)\) over
the affine solutions has magnitude at most \(r2^r\sqrt p\).
For the zero combination the count differs from \(p\) by at most
the same amount.

Here are the constants in this [curve argument](erased_bits.md).
Over the algebraic closure of the constant field the \(r\) linear
polynomials represent independent square classes, by their distinct
simple zeros. The smooth projective curve has degree \(N=2^r\) over
the \(j\)-line and independent sign flips of all \(t_i\). At each
finite branch point only one radicand vanishes. At infinity the
ratios of the radicands are local squares. The \(r+1\) branch points
therefore all have ramification index two, with \(N/2\) geometric
points each. The affine equations are smooth since at most one
\(t_i\) vanishes. Riemann–Hurwitz gives \(2g-2=(r-3)N/2\).

A nonzero linear combination is nonconstant by the independent flips.
At infinity \(j\) has pole order two and the roots have order one.
There is at least one pole of order strictly between zero and \(p\),
excluding an Artin–Schreier phase. The standard Weil bound for an
additive character on a punctured curve has coefficient \(2g-2\)
plus one per puncture and the sum of pole orders. This is at most
\(2g-2+3N/2=rN/2\). At zero frequency, Hasse–Weil and removal of
infinity give error at most \(2g\sqrt p+1+N/2\le rN\sqrt p\).

## Smoothing within the two sign arcs

For \(1\le h<p/2\), define the triangular function
\[
 F_h(u)=\max(1-|u|_p/h,0),
\]
with centered distance \(|u|_p\). Its normalized Fourier coefficients
are \(\big|\sum_{a=0}^{h-1}e_p(ka)\big|^2/(ph)\). They are nonnegative,
sum to one, and its mean is \(h/p\).

Take \(h=(p+1)/4,\ c=(p-1)/2,\ u=4^{-1}t\bmod p\). The canonical
residue \(t\) satisfies \(t\bmod4=\lfloor4u/p\rfloor\) since
\(p\equiv3\bmod4\). Thus \(s(t)\) signals the open middle half
of the \(u\)-grid. Use the two weights
\[
 \begin{aligned}
 T(t)&=F_h(u)+\tfrac12(F_h(u-c)+F_h(u+c)),\\
 U(t)&=F_h(u)-\tfrac12(F_h(u-c)+F_h(u+c)).
 \end{aligned}
\]
The central tent about zero is supported entirely on the positive
cosine arc. The two translated tents are supported entirely on the
negative arc. Hence \(U(t)=(-1)^{s(t)}T(t)\) and \(T(t)\ge0\).
In the \(u\) variable the Fourier multipliers on \(F_h\) are
\(1\pm\cos(2\pi kc/p)\), both nonnegative. Both weights have Fourier
absolute sum one since their value at zero is one. The dilation
permutes frequencies. Their means are \(2h/p>1/2\) and zero.

For columns use \(J(j)=F_{V/2}(j-(V/2-1))\). This is supported on
the chosen complete columns, with Fourier absolute sum one and
mean \(V/(2p)>1/(2D)\). Sum \(J(j)\prod_{i\in I}T(t_i)\) and
\(J(j)\prod_{i\in I}U(t_i)\) over the affine solutions, calling the
results \(A\) and \(C\). Expanding each product gives total Fourier
absolute weight one. The curve bounds imply
\[
 A\ge p\,\frac V{2p}\left(\frac{2h}{p}\right)^r-r2^r\sqrt p,
 \qquad |C|\le r2^r\sqrt p .
\]
Consequently \(A>|C|\) whenever \(\sqrt p>4Dr4^r\).
At the benchmark the left side exceeds \(2^{166096419}\) and
the right side is below \(2^{166000028}\) even at maximum \(r\).
The total weights \((A+C)/2\) and \((A-C)/2\) are both positive.
A root and its negative have the same sign bit. Each positive weight
therefore witnesses a column of the promised parity.

## Packing distinct row sums

Put \(R=20750000\). Any two distinct subsets of at most \(R\) rows
have a nonempty symmetric difference of at most \(2R\) rows.
The odd witness just proved forces the two sums of rows to differ,
regardless of how the nonsquares are filled. If \(d\) is the binary
rank, this Hamming packing gives
\[
  2^d\ge\sum_{i=0}^R\binom{D}{i}
        \ge\binom{D}{R}\ge(D/R)^R.
\]
The last bound follows by multiplying \((D-j)/(R-j)\ge D/R\)
for \(0\le j<R\). Since \(R<2^{25}\), we have
\(d>20750000(83000000-25)\).

## A lower bound for the primitive component

For \(n=k2^m-1\) in the block, \(m=332192808\) and \(2^{30}<k<2^{31}\)
with \(k\) odd. Every irreducible factor over \(\mathbf F_2\) containing
a primitive \(n\)-th root has degree \(d=\operatorname{ord}_n(2)\)
by the Frobenius orbit. Write \(d=qm+r,\ 0\le r<m\).
Because \(2^m\equiv k^{-1}\bmod n\), we have \(k^q\equiv2^r\bmod n\).
Equality in the integers is impossible since \(k>1\) is odd and
\(d>0\). As \(2^r<n\), this forces
\[
      2^{31q}\ge k^q\ge n+2^r>2^{m+30},\qquad
      d\ge m\left(\left\lfloor\frac{m+30}{31}\right\rfloor+1\right)
        =3559744579054392 .
\]
The cyclic polynomial \(X^n-1\) is squarefree. Every factor of smaller
degree sees only nonprimitive roots. On these the primitive projector,
the decision polynomial and the projected square-sign polynomial all
vanish by the [cyclic identities](cyclic_sign.md). Finding a nontrivial
factor of small degree other than \(X+1\) could itself certify that
\(n\) is composite, since a prime has only primitive roots away from 1.

## Exact controls

The replay extracted the primitive component by polynomial gcd on
43 small inputs. It checked both vanishings and compared the Frobenius
period from polynomial squaring with the modular order. All 39 cases
with \(k>1\) met the corresponding degree bound.

Using 16 rows at primes 1,279, 5,119 and 13,567, the replay compared
the cyclic coefficients with explicit square labels. The three binary
matrices had rank 16. Every row set up to sizes 2, 4 and 5 respectively
had both parity witnesses. These are direct counts through the first
failing size. At \(p=442367,\ D=4\), the analytic inequality covers
all ten singletons and pairs. Exact integer sums of the two triangular
products checked both Fourier error bounds and strict positivity
on each side. The low-priority CPU run took 0.29 seconds.

    rtk proxy nice -n 19 python3 -B section_rank.py
