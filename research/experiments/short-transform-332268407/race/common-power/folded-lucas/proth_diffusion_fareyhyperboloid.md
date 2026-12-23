# How many square-and-triangle points can a symmetry join?

The [ternary coefficient](proth_diffusion_fareyternary.md) uses
\[
 r=166\,096\,402,\quad R=2^r,\quad s=3073+6i,\quad 0\le i<2^{26},
 \quad B=Rs,\qquad x^2+8a^2-232B^2=1 .
\]
Each point with \(x,a>0\) contributes one to the raw count for
its label. Negative coordinate signs are identified. Write
\(s_*=402\,656\,251\) for the final multiplier.

Join two such points if some integral linear isometry \(M\) of
the displayed form maps one to the other, allowing signs, with
\[
                        |M_{33}|\le 8\sqrt R=2^{83\,048\,204}.
\]
**Every connected component contains at most four points**, even
along paths of arbitrary length. Restrict to the 67,012,815 labels
with \(i\ge96\,049\). In this induced graph the bound is **two**.

A second test removes the entry bound and excludes all changes of
label or positive point along nine primitive directions, with the
two coordinate directions among them. Three computations of
166,097,002-bit dyadic roots also rule out entire families of
directions specified below. These results limit grouping points
by the isometries. Locating the occupied components and calculating
their combined parity remain open.
[Integer and target-scale checks](proth_diffusion_fareyhyperboloid.py)

## The hyperboloid and its integral group

The homogeneous form has no rational zero except the origin.
Clear denominators and reduce modulo 29. The fact that \(-2\)
is a nonsquare forces \(29\mid x,a\), then \(29\mid B\),
contradicting primitivity. In particular no rational line lies
on this surface, because its direction would be such a zero.

Let \(C=\operatorname{diag}(1,8,-232)\). From \(M^T C M=C\)
one gets \(\det M=\pm1\), \(M^{-1}=C^{-1}M^T C\), and
\(M C^{-1}M^T=C^{-1}\). Thus the inverse has the same third
diagonal entry. Write the third row as
\((\alpha,\beta,d)\), normalizing \(d>0\) by an overall sign.
Its dual norm gives
\[
               d^2-29(8\alpha^2+\beta^2)=1.
\]
The stabilizer of the row \((0,0,1)\) consists of the independent
first and second coordinate signs. Indeed it preserves the plane
\(B=0\), restricts there to an integral isometry of \(x^2+8a^2\),
and preserves the orthogonal last axis. The only vectors of norm
one in that plane are \((\pm1,0)\). Two isometries having the
same normalized row thus give the same positive point.

For a nontrivial row write
\[
 (\alpha,\beta)=\lambda(b,c),\qquad
 \gcd(b,c)=1,\quad Q=8b^2+c^2,\quad d^2-29Q\lambda^2=1 .
\]
Use signed \(b,c,\lambda\). Set \(L=bx+ca,\ E=8ba-cx\). The
identities for a transition from \(B=Rs\) to \(T=Rt\), with \(t\)
allowed either sign, are
\[
 \begin{split}
 T&=dB+\lambda L,\qquad E^2+8L^2=Q(1+232B^2),\\
 \lambda^2(E^2-Q)&=8R^2\Delta,\qquad
 \Delta=2dst-s^2-t^2 .                                      \tag{1}
 \end{split}
\]
Here \(\Delta\ne0\) since an equality would make \(d^2-1\)
a rational square for an integer \(d>1\).

These rows describe actual symmetries in many cases. Whenever
\(d\equiv\sigma\bmod Q,\ \sigma=\pm1\), use
\[
 y=(d-\sigma)L/Q+29\lambda B,\qquad
 (x',a',T)=(\sigma x+8by,\ \sigma a+cy,\ dB+\lambda L).
\]
It takes \((E,L)\) to \((\sigma E,dL+29Q\lambda B)\) and
preserves the form. Squaring a Pell unit always gives
\(d'=2d^2-1\equiv1\bmod Q\). For a reduced-size example,
\((b,c,d,\lambda,\sigma)=(3,1,4233,92,-1)\) takes the point
\((27,-5,2)\) to a point with \(T=2\cdot7729\).

## One Pell sequence for a whole component

At one source point take any two isometries in the stated entry
bound with target heights divisible by \(R\). Their spatial rows
satisfy \(\alpha x+\beta a\equiv\alpha'x+\beta'a\equiv0\bmod R\).
Since \(x\) is odd,
\[
 R\mid\alpha\beta'-\alpha'\beta,\qquad
 |\alpha\beta'-\alpha'\beta|
 \le\frac{\sqrt{(d^2-1)(d'^2-1)}}{29\sqrt8}
 <R .
\]
Thus all nontrivial spatial rows there are collinear.

Let \(e=(0,0,1)\) be a row vector. At each nonsingleton vertex
\(v\) with a fixed choice of signs let \(P_v\) be the plane
spanned by \(e,eM\) for an incident edge \(v\to w\) with
isometry \(M\). Collinearity makes this plane independent of
the incident edge. At \(w\) the inverse edge gives
\(P_w=\operatorname{span}(e,eM^{-1})\), so \(P_w M=P_v\).
Coordinate signs can be absorbed into the edge matrices with no
change to the entry bound. Pulling these planes back along any path
shows that the third row of the entire product lies in the starting
plane. The product itself may be arbitrarily large.

Fix a primitive direction \((b,c)\) for that plane. All normalized
rows from the source consequently have the same \(Q\) and are
indexed by Pell powers
\[
 d_k+\lambda_k\sqrt{29Q}=\epsilon^k,\qquad k\in\mathbb Z ,
\]
where \(\epsilon=d_1+\lambda_1\sqrt{29Q}>1\) is the least positive
norm-one unit with integral coefficients. The radicand is nonsquare
since \(29\nmid Q\) by the nonsquare argument above.

On the first incident edge, \(v=\nu_2(\lambda)\le r/2+3\).
By (1), \(E^2\equiv Q\bmod 2^{2r+3-2v}\). Even \(c\) would give
\(Q=8,12\bmod16\), impossible. Thus \(c\) is odd and
\(Q\equiv1\bmod8\). It follows that \((d_1^2-1)/29\) reduces to
one modulo eight on removing all factors of four. Testing
\(2\le d_1\le695\) leaves only 521 and 695. The former gives
9,360, divisible by 5 exactly once. But any \(8\alpha^2+\beta^2\)
divisible by five has both coordinates divisible by five. Hence
\(d_1\ge695\).

All the reachable heights, including the source, are among
\[
 T_k=d_k B+\lambda_k L
     =\tfrac12(B+L/\sqrt{29Q})\epsilon^k
      +\tfrac12(B-L/\sqrt{29Q})\epsilon^{-k}.
\]
Both coefficients are nonzero. As a function of real \(k\),
\(|T_k|\) is a positive multiple of a translated hyperbolic cosine
or absolute hyperbolic sine with argument slope \(\log\epsilon\).
On either side of the minimum, moving outward by \(j\) integer
steps increases the magnitude by at least a factor
\(\cosh(j\log\epsilon)=d_j\), by the addition formulas.
Two steps cost at least \(2\cdot695^2-1=966\,049>s_*/3073\).
At most two integers on either side can therefore be in the target
range. On the restricted labels \(s>s_*/695\), even one step
exceeds the ratio of extremes. Equal rows give only signs, proving
the component bounds.

## Testing all powers along a fixed direction

Drop the bound on \(d\). The odd part of \(\lambda\) has square
dividing \(\Delta\), whose absolute value is below \(4d s_*^2\).
More generally write \(Q=z h^2\) with \(h\le H\) and put
\(Y=h|\lambda|\). A necessary condition for the positive Pell
solution \(d^2-29zY^2=1\) is
\[
                       Y_{\rm odd}^2<4d s_*^2 H^2.           \tag{2}
\]
Use \(z=Q,H=1\) for a single direction. For the square classes
below take \(H=2^{256}\).

Compute the least positive unit \(x_1+y_1\sqrt{29z}\) by continued
fractions, and denote its positive powers by \(d_k,Y_k\).
In all the tested cases \(x_1\) is odd and \(29z y_1\) is even,
as follows modulo eight for the stated \(Q\)'s.
Then \(\nu_2(Y_k)=\nu_2(y_1)+\nu_2(k)\). Odd powers preserve
the valuation by binomial expansion, and doubling uses
\(Y_{2k}=2d_k Y_k\). Stop as soon as
\[
          Y_k^2\ge4d_k s_*^2 H^2 2^{2\nu_2(y_1)}k^2 .
\]
Indeed \(Y_k^2/d_k=(d_k-1/d_k)/(29z)\) grows by a factor
exceeding \(x_1\ge6\) per step, while \(k^2\) grows by at most
four. Thus every later power also fails (2).

For unsigned primitive \(0\le b,c\le64\) all powers surviving (2)
have \(\nu_2(\lambda)\le13\). Again even \(c\) fails. If \(Q\)
is a square, \(E\) is congruent to \(\pm\sqrt Q\) modulo
\(2^{2r+2-2\nu_2(\lambda)}\) by (1) and oddness. But
\(|E|\le\sqrt{Q(1+232B^2)}<2^{r+41}\). This forces equality
over the integers, contradicting \(\Delta\ne0\).

## Three full-size lifts

For \(z=17,33,73\) take all \(h\le2^{256}\) at once. Equation (2)
leaves respectively 14, 40 and 45 powers, with maximum valuations
of \(Y_k\) equal to 5, 10 and 7. With \(J=r+600\), (1) now yields
\[
                  E^2\equiv z h^2\bmod 2^{J+1}.
\]
As before \(c\) is odd, hence \(h\) is odd. Compute the dyadic
root \(0\le w<2^J,\ w\equiv1\bmod4,\ w^2\equiv z\bmod2^{J+1}\)
by the [half-length Newton lift](proth_diffusion_fareygaps.md).
One of \(E\pm h w\) is divisible by \(2^J\), since the other has
valuation one. There must be an integer \(m\) with
\[
 \left|\frac{w}{2^J}-\frac{m}{h}\right|
   =\frac{|E|}{h2^J}
   \le\frac{\sqrt{z(1+232B^2)}}{2^J}<2^{-563}.
\]
Truncate \(w/2^J\) to its first 560 fractional bits. The distance
to its nearest fraction of denominator at most \(2^{256}\) would
have to be below \(2^{-559}\). All three fail, using exact rational
comparisons. The last column is the floor of the base-two logarithm
of the reciprocal of the observed distance.

| \(z\) | First 64 bits, hexadecimal | Exponent |
|---:|---|---:|
| 17 | 230910b2cb3fb8be | 511 |
| 33 | e08f746d4bc0c3ef | 511 |
| 73 | 368f2f9af7bce38b | 515 |

For example \(z=17\) covers over \(2^{122}\) distinct primitive
directions. Take \(t=17(2j+1),\ 0\le j\le2^{122}\) and
\[
    b=t^2+6t-8,\qquad c=3t^2-16t-24 .
\]
Then \(c+b\sqrt{-8}=(3+\sqrt{-8})(t+\sqrt{-8})^2\), so
\(h=t^2+8<2^{256}\). Both coordinates are odd and their norm
has valuation one at 17. Any other odd prime dividing both
would, after cancellation of \(3+\sqrt{-8}\) modulo that prime,
divide both \(2t\) and \(t^2-8\), impossible. Their different
norms give distinct primitive directions.

## Checks and remaining work

| Maximum of \(\lvert b\rvert,\lvert c\rvert\) | Unsigned directions | Pell growth | Even \(c\) | Square \(Q\) | Three lifts | Open |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 9 | 1 | 3 | 2 | 3 | 0 |
| 64 | 2,521 | 1,701 | 392 | 11 | 20 | 397 |

The 397 remaining directions have 214 squarefree parts.
The replay checked 444 integral transformations and their inverses
on directly enumerated points, including 360 positive transitions
preserving the dyadic valuation of \(B\). It compared the root
implementation to full Newton steps at four smaller precisions.
The three target lifts and direction checks used 2.1637 internal
CPU seconds, 2.55 elapsed, and 623,575,040 peak resident bytes.
Separate component constant checks took 0.33 elapsed including
startup. Earlier pilots included 4.05 internal CPU seconds for
a wider direction scan. All used one low-priority thread with
zero GPU or Colab usage.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyhyperboloid.py
~~~
