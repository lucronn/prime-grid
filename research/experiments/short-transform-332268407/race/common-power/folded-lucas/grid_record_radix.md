# Excluding signed divisor residues at a smaller power of two

For the [shifted midpoint family](grid_record_neighbor.md) take
\[
 p=110564921,\qquad s=111062969,\qquad
 N=2^s a^2(2^p-1)^2-1
\]
with odd \(1\le a<2^{29}\). No proper divisor greater than one
is \(1\) or \(-1\) modulo \(2^{91230000}\). This removes
**19,832,969 bits** from the earlier modulus exponent. The argument
uses only integer sizes and two-adic valuations. [Replay](grid_record_radix.py)

## The two factor coefficients

Write \(t=91230000,\ h=2^t,\ W=2^{p-t},\ V=2^{s-t}a^2,\ L=VW^2\).
Thus \(N=hV(hW-1)^2-1<h^3L\). Put \(b=p-t=19334921\) and
\(v=s-t=19832969\). The bounds are
\[
 V<2^{19833027}<\sqrt h/2,\qquad L<2^{58502869}<h/16.
\]
A forbidden divisor would give
\(N=(hu-1)(hz+1)\) with positive integers \(u,z\), since the
two residues are opposite. Comparing the first two powers of \(h\)
gives an integer \(k\) with
\[
             u-z=V+kh,\qquad uz=hL-2VW-k.
\]
If \(k=0\), the product \(VW(hW-2)\) has odd valuation \(v+b+1<2v\).
But \(u=z\bmod2^v\) implies equal valuations below \(v\) or both
valuations at least \(v\), a contradiction.

For \(k>0\) put \(w=z\), and for \(k<0\) put \(w=-u\). Then
\(|w|=\min(u,z)\). Since \(uz<2hL\) and
\(|u-z|>|k|h/2\), we have \(0<kw<4L\). Substituting
\(uz=w(w+V+kh)\) gives
\[
              hn=w^2+Vw+2VW+k,\qquad n=L-kw.                 \tag{1}
\]

## The zero remainder

If \(n=0\), multiply (1) by \(w\) to get
\(w^3+V(w+W)^2=0\). Then \(x=-w>0\) and
\(V(W-x)^2=x^3\). Since \(v>b\), comparing valuations forces
\(d=v_2(x)>b\). Thus \(3d=v+2b\) and
\(d-b=(s-p)/3=166016\). Writing \(x=2^d y\) with \(y\) odd gives
\[
                     a^2(1-2^{166016}y)^2=y^3 .
\]
The parenthesis is coprime to \(y\) and has magnitude above one,
which is impossible.

## The nonzero remainder

If \(n\ne0\), (1) forces \(|w|>\sqrt h/2\). Otherwise the first
two terms have combined magnitude below \(h/2\), and the other
two below \(6L<h/2\). Now \(0<kw<4L\) and (1) give
\[
       |k|<8L/\sqrt h<2^{12887872},\qquad
       |n|<24L^2/h<2^{25775743}.
\]
Multiplying (1) by \(k^2\) and replacing \(kw\) by \(L-n\) yields
\[
 hn k^2=L^2+Q,\qquad
 Q=n^2+k^3-Vkn+2VWk^2-2Ln+VLk .
\]
Each of the six terms in \(Q\) has magnitude below
\(2^{91223768}\), giving \(|Q|<h\). Also \(h\mid L^2\), so \(Q=0\).
Consequently, for \(\nu=v_2(n)\) and \(\kappa=v_2(k)\),
\[
          \nu+2\kappa=2v+4b-t=25775622=\zeta.
\]
The last four terms in \(Q\) have valuations above \(\zeta\),
using \(v+\nu+\kappa\ge v+\zeta/2>\zeta\) and \(v+b+1>\zeta\).
At least one of \(2\nu,3\kappa\) is at most \(\zeta\). For the sum
to vanish they must be equal. This requires \(7\mid\zeta\),
whereas \(\zeta=5\bmod7\).

The replay checks the exponent inequalities and independently
tests 134,334 possible carries by the quadratic discriminant on
eight scaled inputs. At \(p=29,s=35,a=9\), direct factorization
finds the forbidden divisor 4,097 at \(t=12\) and none at \(t=13\).
The record bound is sufficient and its optimality remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_radix.py
~~~
