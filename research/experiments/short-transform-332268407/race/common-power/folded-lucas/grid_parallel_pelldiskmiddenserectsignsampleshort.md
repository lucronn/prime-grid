# Two short certificates for the paired cubic signs

For both [paired signs](grid_parallel_pelldiskmiddenserectsignsample.md)
the following descents reduce the order required of a supplied
witness. At a prime, either certificate exists.

| Supplied witness | Verification length in bits | How to generate it |
|---|---:|---|
| Residue of order F | 83,049,292 to 85,447,779 | Power with exponent \((N-1)/F\) |
| Elliptic x-coordinate of order H | 41,524,664 to 42,723,908 | Point multiplication by \(Y/H\) |

The lengths are those of F and H. Both checks share a large
initial step, then use scalars of at most 36 bits. The elliptic
producer has a **124,573,886 to 128,171,615-bit scalar**. Combining
production and verification gives a main elliptic scalar near
half the bit length of N. Each elliptic bit costs multiple modular
products and a seed may need replacement. The reduced experiment
establishes correctness on controls. Full-size discovery time and
the cost of a successful seed remain open.

[Replay](grid_parallel_pelldiskmiddenserectsignsampleshort.py) ·
[Earlier fourth-root proof](grid_parallel_pelldiskmiddenserectsignspecial.md) ·
[Earlier eighth-root proof](grid_parallel_pelldiskmiddenserectsigneighth.md)

Write \(B=3sq,\ D=3^{14},\ Y=B^D,\ U=\epsilon Y,\ N=U^2+U+1\)
with \(\epsilon=\pm1\). The proofs use odd B divisible by three,
\(B\ge 5\). The first takes odd \(D\ge3\), the second
\(D\ge5\) equal to one modulo four. For the elliptic construction
we also require a prime greater than three occurring exactly once
in B, and use the [forced cubic power](grid_parallel_pelldiskmiddenserectsignsample.md#the-forced-cubic-value)
at primes. Put \(P=\prod_{\ell\mid B}\ell\) over distinct primes.

## Fourth root over the integers

Let \(F=B^{(D+1)/2},\ R=B^{(D-1)/2}\), so \(F=BR\).
No divisor d with \(1<d<N\) is one modulo F.
In such a split \(N=(1+Fx)(1+Fy)\), take \(1\le x\le y\).
Then \(x<R\) since \(\sqrt N<Y+1\). For \(t=R^2-xy\),
\[
       x+y=Ft+\epsilon R,\qquad
       x^2+R^2=(Bt+\epsilon)Rx+t .
\]
Thus \(t=(x^2+R^2-\epsilon Rx)/(Fx+1)>0\).
With \(C=Bt+\epsilon\), descend from \((x,R)\).
At a positive pair \(u\le v\) with \(u^2+v^2=Cuv+t\),
the other root \(Cu-v\) is nonnegative. Indeed \(v\ge Cu+1\)
would imply \(u^2+v(v-Cu)>t\). It is below u since
\(v/u+u/v>C\). Descent reaches \((0,\lambda)\), so \(t=\lambda^2\).
Reversing gives
\[
    R=\lambda V_j(C),\quad j\ge2,\qquad
    V_0=0,\quad V_1=1,\quad V_{i+1}=C V_i-V_{i-1}.
\]
These terms grow strictly after index one. Modulo every prime
dividing B, the parameter is \(+1\) or \(-1\), so \(V_j\) is
a unit unless \(3\mid j\). This leaves only \(3\mid j\), in which
case \(V_3=C^2-1\) divides \(V_j\) by the recurrence. But
\[
                 C^2-1=B\lambda^2(B\lambda^2+2\epsilon)
\]
has a factor greater than one coprime to B, impossible for R.

For a supplied W check
\[
 z=W^{F/P}\bmod N,\qquad z^P=1\bmod N,\qquad
                 \prod_{\ell\mid P}(z^{P/\ell}-1)\ne0\bmod N .
\]
There is a prime power exactly dividing N where the product is
nonzero. On this component reduction to its prime field preserves
the order of z because P is coprime to N. Thus z has order P and
W has order F at that prime, forcing the prime to be one modulo F.
The descent proves \(N\) prime. At a prime, starting from a
primitive root g and using \(W=g^{(N-1)/F}\) always succeeds.
A failed supplied witness alone cannot reject a prime.

## Eighth root over the Eisenstein integers

Let \(\omega^2+\omega+1=0,\ \mathcal O=\mathbf Z[\omega]\),
\(c=-\epsilon\omega,\ m=(D-5)/4,\ J=B^m,\ H=B^2J\).
Then
\[
      \pi=1-U\omega=1+cH^2 BJ^2,\qquad
      \operatorname{Norm}(\pi)=N .
\]
There is no proper nonunit divisor of \(\pi\) equal to one modulo H.
Suppose \(\pi=(1+Hx)(1+Hv)\) with both factors nonunits.
Writing \(x+v=Ht\) and \(xv=cBJ^2-t\) gives
\[
                  x^2+cBJ^2=t(B^2xJ+1).
\]
If t were zero, \(x^2=\epsilon\omega BJ^2\) would require
\(\epsilon B\) to be a square in \(\mathcal O\), since
\(\omega\) is a square there. Either row prime occurs exactly
once in B. A rational integer square in
\(\mathbf Q(\sqrt{-3})\) is a rational square or minus three times
one. Neither fits this valuation. The reduced controls also have
such a prime.

### Integral reflections

For fixed \(t\ne0\) let y replace J. The equation is preserved by
the two replacements
\[
           x\longmapsto B^2ty-x,\qquad
           y\longmapsto (Bt/c)x-y.
\]
Minimize the sum of absolute values on the orbit, possible by
discreteness. If both coordinates are nonzero, the products of
the two possible roots at each replacement give
\[
      |x|^2\le B|y|^2+|t|,\qquad
      B|y|^2\le |x|^2+|t|.
\]
With \(T=|t|\ge1\) the equation then implies
\[
      B^2T\le\sqrt{B+T}+\sqrt{B(1+T)}+T
            \le (3B+2)T ,
\]
impossible. So an axis is reached.

Reverse the moves, cancelling consecutive equal reflections.
The y-coordinates at each change of y satisfy the recurrence
above with parameter \(L=B^3t^2/c-2\) by eliminating x.
In particular \(|L|\ge B^3-2\).

* Starting with \(x=0,\ y=y_0\) gives \(t=cB y_0^2\) and
  \(y_1=(L+1)y_0\). Subsequent ratios \(y_j/y_0\) grow strictly
  in absolute value and equal \((-1)^j\bmod B\) by the recurrence.
  For \(j\ge1\) such a ratio cannot divide J. Before any change
  of y the only x values are zero and \(Ht\) at \(y=J\), making
  one of the factors one.
* Starting with \(x=\lambda,\ y=0\) gives \(t=\lambda^2\) and
  \(J=(B/c)\lambda^3 V_j(L)\) for some \(j\ge1\).
  For every prime ideal over B, the valuation of \(V_j(L)\)
  equals that of j by the expansion below. Since \(V_j(L)\)
  divides J, it therefore divides j in \(\mathcal O\).
  Growth gives \(|V_j(L)|>j\) for \(j>1\). At \(j=1\)
  we would have \(\lambda^3=cB^{m-1}\), requiring
  \((\lambda/\bar\lambda)^3=\omega^2\), impossible since the
  field lacks primitive ninth roots of unity.

For the valuation, put \(z=L+2\), divisible by \(B^3\). The
recurrence, or expansion of its generating function, gives
\[
 (-1)^{j-1}V_j(-2+z)=
        \sum_{i=0}^{j-1}(-z)^i\binom{j+i}{2i+1}.
\]
The constant is j. For \(i>0\) the numerator of the binomial
includes a factor j, and at a rational prime \(p\mid B\),
\(v_p((2i+1)!)\le i\) since p is odd. The factor \(z^i\)
more than compensates even after multiplying valuations by the
ramification index. This proves the valuation claim.

## The point witness and its production

Use \(E:y^2=x^3+16\) with \(\omega\) acting on x by multiplication.
The residue of \(\omega\) is \(U^{-1}=-U-1\bmod N\).
At a prime N, \(\pi\) has degree N and zero differential,
hence is Frobenius up to a unit. On the two-torsion, Frobenius
multiplies x by
\((-16)^{(N-1)/3}=U=\omega^2\), exactly the action of
\(\pi=1+\omega\bmod2\). This leaves two possible signs.
The rational point \((0,4)\) of order three is fixed by both
Frobenius and \(\pi\), giving the positive sign. Thus
\(E(\mathbf F_N)=E[Y]\).

For the replay scale x and y by four and use the twist
\(d y^2=4x^3+1,\ d=4t^3+1\) with supplied coordinate \(t\)
and point \(Q=(t,1)\). Require d invertible. Use the
[one-coordinate checks](grid_parallel_pelldiskmiddenserectsigneighth.md#a-certificate-using-one-coordinate)
with H as here. In detail require \([H]Q=O\) and each
\(Q_\ell=[H/\ell]Q\) finite. For both roots, or the single root,
of \(a^2+a+1=0\bmod\ell\), require
\(x([a]Q_\ell)\ne\omega x(Q_\ell)\). All inequalities and finite
denominators are checked by invertibility at every prime divisor.
There are no such roots at inert primes. This proves that
\(Q,\omega Q\) form a basis of \(E_d[H]\) at each divisor.
There the Frobenius is the associate of a divisor of \(\pi\)
selected by the displayed orientation of \(\omega\). Since it
fixes the basis, it is one modulo H. The descent gives primality.

At a prime choose a starting coordinate with \(4x^3+1\) square
and nonzero. Project by \(Y/H\), then test the projected coordinate.
The projection reaches all of \(E[H]\) since \(E[Y]\) is rational.
As in the cited proof an \(\mathcal O\)-generator exists by
avoiding the eigenlines at each prime and combining the choices.
As H is odd and exceeds one, the final point has nonzero y.
Rescaling the y-coordinate gives exactly the supplied twist.

## Checks

The replay takes every fourth column starting at the first,
the smallest original row and both signs at degrees 3 and 9.
FLINT found 39 primes and 1,413 composites. All 39 received
fourth-root certificates. Base two worked for 29, with ten
requiring other bases. The elliptic checks at degree nine
accepted nine primes of each sign. An independent affine group
law verified the projections and tested orders. The largest
starting coordinate needed was ten. The replay also rejected
179 composite attempts using every sixteenth column at degree nine.

Two degree-81 controls exercised the longer descent parameters.
At \(B=15,\epsilon=-1\) a 633-bit prime worked with starting
coordinate eleven. At \(B=1707,\epsilon=+1\) a 1,740-bit prime
worked with coordinate four. Both had fourth-root certificates
from base two and independent base-two Pocklington proofs using
\(2Y>\sqrt N\).
