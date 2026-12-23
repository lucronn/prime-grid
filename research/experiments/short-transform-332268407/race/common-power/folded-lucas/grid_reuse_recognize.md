# A scalar recognition test for the M521 grid

The [elliptic grid](grid_reuse_construct.md) admits a scalar test with
at most **335,380,940 modular products** per seed including preparation.
Its main elliptic loop alone used 1,328,770,904 products. A separate
verifier can check a successful scalar checkpoint in 83,875,970 products
and two comparisons. The elliptic point and the scalar checkpoint have
different meanings. [Replay](grid_reuse_recognize.py)

At reduced size, both tests proved the 1,577-digit prime
\[
                  1+\big(9860(2^{521}-1)^5\big)^2 .
\]
An independent Pocklington calculation verified Lucas–Lehmer for
\(P=2^{521}-1\), used the known part \(P^6>\sqrt N\) of \(N-1\)
and verified \(2^{N-1}=1\bmod N\) and
\(\gcd(2^{(N-1)/P}-1,N)=1\). Both neighboring multipliers 9,840 and
9,880 failed base-two Fermat tests. The replay also uses Pocklington
with the larger known part \(P^{10}\).

## A rational descent near the fourth root

Take \(N=1+B P^{2e}\) with P an odd prime, \(P\nmid B\), and
positive integers B, e. Put
\[
 h=2e-3m,\quad d=m-h,\quad F=P^m,\quad K=BP^h,\quad D=F/K=P^d/B .
\]
Require \(0<h<m,\ 3\nmid h\), and for some \(1\le J<P\) require
\[
     D>4,\quad (D-3)^J\ge K B^{J-1},\quad D>B^{2J-1}.
\]
Then **no proper divisor greater than one is 1 modulo F**. This
extends the [integral descent](grid_reuse_proven.md) to nonintegral D.

Indeed \(N=1+KF^3\). If a proper divisor has this form then so does
its complement. Write \(N=(aF+1)(bF+1)\) with \(1\le a\le b\).
Then \(a+b=tF,\ ab+t=KF\) with t a positive integer. Since
\(b\ge tF/2\), \(at<2K\) and \(t<2K<F\). Thus
\(r=at-K=(a^2-t)/F\) is integral with \(0\le r<K\). Put
\(L=Dt^2-2\). From \((K+r)^2-Frt^2=t^3\) we obtain
\[
                     K^2+r^2-LKr=t^3.
\]
Starting at \(w_0=K,\ w_1=r\), set
\(w_{i+1}=Lw_i-w_{i-1}\). Each adjacent pair obeys the same equation.
For a descending positive pair \(u>v>0\),
\(u/v+v/u>L\) gives \(u>(L-1)v\ge(D-3)v\) and the next coordinate
\(Lv-u<v\). The denominators satisfy \(B^{i-1}w_i\in\mathbf Z\)
for \(i\ge1\). If all coordinates through J were positive,
\(B^{1-J}\le w_J<K/(D-3)^J\), a contradiction.

Let the first terminal pair be \(w_{j-1}=x>0,\ w_j=-y\le0\).
Both denominators divide \(B^{j-1}\). Now
\[
                   (x-y)^2+Dt^2xy=t^3.
\]
Multiplication by \(B^{2j}\) gives \(t\mid B^j(x-y)\). When
\(y>0\), the bound \(xy\le t/D\) and the denominator bound give
\(x,y\le tB^{j-1}/D<t/B^j\), so \(x=y\).

Reverse the recurrence with \(U_0=0,\ U_1=1,\ U_{i+1}=LU_i-U_{i-1}\).
Then \(K=xU_j+yU_{j-1}\). Since \(L=-2\bmod P\), we have
\(U_i=(-1)^{i-1}i\bmod P\) for \(i>0\), with all denominators units.
Both \(U_j\) and \(U_j+U_{j-1}\) are units at P since \(j\le J<P\).
Either terminal case therefore gives \(v_P(x)=h\).

* If \(y=0\), \(x^2=t^3\) forces \(3\mid h\).
* If \(x=y\), then \(x\ge P^h/B^{j-1}\), so
  \(t=Dx^2>B P^{2h}>2K\).

Both contradict the assumptions. The condition \(3\nmid h\) matters.
For example \(e=9,\ m=5,\ B=64,\ P=2^{61}-1\) gives \(h=3\)
and the split \((1+4P^6)(1-4P^6+16P^{12})\).

For the target M521 grid \(e=318803,\ B=k^2<2^{88}\). Use
\(m=159460,\ h=159226,\ d=234,\ J=683\). The replay checks the
inequalities using \(D>2^{520d-88}\) and \(K<2^{521h+88}\).
The 5,237-bit example uses \(e=5,\ m=3\).

## Recognition and checking

For a seed a, compute a scalar checkpoint and the final values
\[
        Y=a^{B P^{2e-m}},\quad z=Y^{P^{m-1}},\quad w=z^P\bmod N .
\]
Accept when \(w=1,\ z\ne1\). The order of Y is then exactly \(P^m\).
Some prime power \(q^r\parallel N\) must have this order locally.
As \(q\ne P\), \(P^m\mid q-1\). By the descent q is N. A verifier can
take Y directly. For a prime N, a uniform unit seed succeeds with
probability \(1-1/P\) by cyclicity. If \(w\ne1\) and the seed is a
unit, N is composite. A short order can require a fresh seed.

Repeated powers use the addition chain \(1,2,4,\ldots,512,520\).
Extending repunit length u by an available length v takes v squares
and one product via \((2^u-1)2^v+2^v-1=2^{u+v}-1\). Length 520 takes
519 squares and 10 products. One P-power then costs 531 products
including squares. A pair costs 1,052, since
\(P^2=(2^{520}-1)2^{522}+1\). Thus the initial B-power costs at most
174 products, preparation including its 239,073 pairs costs
251,504,970, and verification with 79,729 pairs and two single
P-powers costs 83,875,970.

The total is 3.96 times smaller than the elliptic doubling work.
Ordinary Pocklington with the full known power of P also permits
a scalar discovery chain of this size. The descent enables the short
independent check and removes the gcd. Under the previous heuristic
of 9,225,778 independent tests and 6.689922 ms per product, the
combined cost is still approximately 656,381 T4-years. This estimate
uses a special-form Mersenne reference for general modular arithmetic.
The target grid has no verified prime yet.

## Checks

* The replay checked all 779,340 prospective splits on 44 small labels,
  240 reverse recurrences including 80 nonintegral pairs, and the
  explicit split above.
* FLINT and the scalar criterion agreed on 1,993 candidates. It
  certified all 24 primes, with one retry.
* On the three 5,237-bit cases, two low-priority CPU runs took
  1.018 and 0.863 seconds for the scalar operation versus 3.032 and
  3.521 seconds for the elliptic operation. Both timings include
  generation and checking. Direct powers separately confirmed all
  intermediate scalar values. These small timings are implementation
  comparisons.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reuse_recognize.py
~~~
