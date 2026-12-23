# One residue class for a projected quarter product

## Result · 2026-12-19

The [registered experiment](prime_shared_inverse.md) asks
for one coefficient of \(Q_{L/4}\) in the two actual
binary quotients. The [quarter identity](prime_shared_collapse.md)
expresses the root-dependent part as an additive sum.
Here we can project **before** visiting those terms.
The six odd classes reduce to a single oriented class,
and repeated solutions with a nonunit first coordinate
have a one-term evaluation. This is a calculation for
the regularized reciprocal factor. Reading the clipped
norm still requires the ordinary boundary information.

Use
\[
 R=Mb,\quad M=2^a\ge512,\quad C=lb,\quad L=CM,\quad
 m_2=M/4,\quad D=R/4=bm_2,\quad l=-1\bmod32,\quad l\mid b ,
\]
where \(b\) is odd. In this note \(D\) denotes the
quarter stride. Fix a field value \(T=z^R\) of order
\(l\), and its unique fourth root \(U\) of order \(l\).
Taking \(T=\beta,\beta^3\) supplies both components of
the public read. For a polynomial \(P\) let
\([r]_R P=\sum_{i\ge0}P_{r+iR}T^i\), with \(0\le r<R\).
This extends to all elements of the quotient by
\(z^R+T\). Suppose \(r=5\bmod16,\ (r,l)=1\).
Define
\[
 \lambda(j)=\frac{U^j}{1+U^j},\qquad
 W(n,v,c)=
 \frac{U^c}{(1+U^n)(1+U^v)}
          \left((c\bmod2)+\lambda(n)+\lambda(v)\right).
\]
Then
\[
 \boxed{\displaystyle
 [r]_R Q_{L/4}=
 \sum_{\substack{0\le n,v<D\\ n=1\bmod16\\ nv=r\bmod D}}
            W\left(n,v,\frac{nv-r}{D}\right).}                 \tag{1}
\]
Negative quotients use inverse powers. Both arguments
are units modulo \(l\), even when they share factors
with \(D\).

### Making the condition on \(b\) explicit

On the [physical wheel](prime_row_shared.md) both
127 and 337 divide \(R\), but the base puts only one
factor of 7 in \(R\). With \(t=2^{d+1}W_0\tau\),
\[
                 R=2^{d-4}(W_0/3)(P\Delta-\tau).
\]
Thus \(l\mid b\) holds on one slope residue modulo
7. It is not automatic. Starting at the first such
slope within the original range, take \(J/8\)
consecutive choices in steps of seven. They fit
inside the original \(J\) positions. This applies
also with the [extra guard](prime_shared_inverse.md).
The marginal and extra-mark bounds are uniform at
fixed slope. In the pair bound at fixed \(x=a+i\Delta\)
the allowed slope indices are still an interval.
Seven is invertible at every guard. The new second
progression modulus has a factor seven extra and its
totient also increases by seven since the old modulus
already contains seven. The endpoint error becomes
at most \(2(l+1)^4 2^{29-365}=2^{-251}\), within
the existing \(2^{-250}\) allowance. The anchor law,
candidate supply and proof lengths therefore keep
their quoted bounds. This is a sampler option for
(1). The direct proof using the two full clips works
on the entire original slope interval.

At a physical address \(A=-1\bmod 2^d\) gives
\(r=(A-31)/96=5\bmod16\). At each prime dividing
\(l\), \(A=1\) gives \(r=-5/16\). In particular
\(r\) is a unit modulo \(l\).

## Proof of (1)

**The base term vanishes at the address.** In
[formula (7)](prime_shared_collapse.md) the base
\(B_q(x)\) depends only on the root order \(q\) and
the local parameter \(z=\zeta(1+x)\). Let \(p\mid l\)
be prime. Since \(p\mid b\), every root above \(T\)
has \(v_p(q)=v_p(l)+v_p(b)\ge2\). Multiplying \(\zeta\)
by a primitive \(p\)-th root leaves the order and
\(T\) unchanged. This twist leaves the base invariant
at all multiplicities. Its coefficient at residue
\(r\) would be multiplied by a nontrivial \(p\)-th
root, hence must be zero.

**Project the individual corrections.** Put
\(Z=z^D,\ Z^4=T,\ w=1+Z/U\), so \(w^4=0\).
In a root component use \(Y=(1+x)^{m_2}=1+y\).
There \(Z/U=Y^b\), so \(y^2=w^2,\ y^3=w^3\).
The paired indices in (7) have form
\[
  n_i=n+iD,\quad n=\rho+j_0m_2,\quad
  0<\rho<m_2/2,\quad \rho\in S,\quad
  0\le j_0<b,\quad 0\le i<l.
\]
Omit \(l\mid n_i\). Even indices give only even
powers. For odd \(n_i\), \(z^{n_i}/(1+z^{n_i})^2\)
differs from \(1/(1+z^{n_i})\) by a square.
Since the residue is odd and multiplication by
\(w^2,w^3\) preserves parity, both fractions have
the same projection here. Use exactly
\[
 \frac1{1+z^{n_i}}
   =\frac{\sum_{0\le v<D}z^{n_i v}}{1+Z^{n_i}} .
\]
All retained denominators are units since
\(l\nmid n_i\). Terms reaching this address satisfy
\(nv=r\bmod D\), so both indices are odd and units
modulo \(l\). Each such term is
\(z^r Z^{c+iv}/(1+Z^{n_i})\) before the multipliers,
with \(c=(nv-r)/D\). We need its constant coordinate
in the basis \(1,Z,Z^2,Z^3\) after those multipliers.

**Sum the \(l\) translates.** Let \(j=j_0+ib\),
\(\chi=[C=3\bmod4]\). Modulo \(w^2\),
\[
 \frac{Z^{c+iv}}{1+Z^{n_i}}
 =\frac{U^{c+iv}}{1+U^n}
    \big(1+(c+i+\lambda(n))w\big).
\]
This uses \(l\mid D\). Both \(w^2,w^3\) have constant
coordinate one. Multiplication by
\((j+\chi)w^2+(\binom j2+\chi)w^3\) therefore gives
the field prefactor above times
\[
           (j+\chi)(1+c+i+\lambda(n))+\binom j2+\chi .
\]
The part depending on \(i\) is
\(i(1+c+\lambda(n))+\binom i2\) in characteristic
two, since \(\chi+\binom b2=1\bmod2\).
For \(V=U^v\) of order \(l\), the sums for
\(i=0,\ldots,l-1\) of \(V^i,iV^i,\binom i2 V^i\)
are respectively \(0,1/(1+V),1/(1+V)^2\).
These follow by taking the first three coefficients
of the finite geometric sum at \(V(1+t)\), using
\(l=3\bmod4\). Summing gives exactly \(W(n,v,c)\).

**Cancel the paired classes.** The weight is symmetric
under exchanging \(n,v\). Negating both modulo \(D\)
changes \(c\) to \(c+D-n-v\), preserving parity.
Each \(\lambda\) changes by one, and the prefactor
is invariant. The lower-half restriction on \(\rho\)
chooses one of the two signs, since odd \(n\) cannot
land at 0 or \(m_2/2\) modulo \(m_2\). Swapping
and negating give orbits of size four, since
neither \(5\) nor \(-5\) is a square modulo 16.
For \(n=\pm3,\pm7\bmod16\), \(v\) belongs to the
same four classes. Two equal contributions in each
orbit cancel. For \(n=\pm1\), \(v=\pm5\) is absent.
Each surviving orbit can instead be oriented by
\(n=1\bmod16\), proving (1).

## One term per admissible first index

Suppose \(g=(n,D)\) divides \(r\). Put
\(n=gt,\ D=gd_0,\ r=gr_0\) and let \(v_0\) be
the least nonnegative residue of \(t^{-1}r_0\bmod d_0\).
All partners are \(v_0+jd_0,\ 0\le j<g\), and
\(c_j=c_0+jt,\ c_0=(tv_0-r_0)/d_0\). Then
\[
       \sum_{j=0}^{g-1} W(n,v_0+jd_0,c_j)
                         =W(t,v_0,c_0).                    \tag{2}
\]
Indeed \(W\) is the value at \(X=U\) of
\(X\,d/dX\) applied to
\(X^c/((1+X^n)(1+X^v))\), since both indices
are odd. Work modulo \((X-U)^2\) before taking
the derivative. Here \(d_0\) is even and a multiple
of \(l\), so \(X^{jd_0}=1\) to this precision.
The geometric numerator sum cancels \(1+X^{gt}\),
leaving the claimed expression. Taking the derivative
after reducing exponents modulo the odd field order
would lose the parity information.

The number of resulting terms is
\[
               \frac18\sum_{g\mid(r,D)}\varphi(D/g).        \tag{3}
\]
For a given \(g\) the units modulo \(D/g\) split
equally among the eight odd classes modulo 16, one
of which satisfies \(gt=1\bmod16\). This grouping
accounts for the entire set of nonunit solutions.

On the physical wheel a zero in (2) requires
\(t=v_0\) or \(t=-v_0\bmod l\), according to
the parity in the bracket. The product equals
\(r/g\bmod l\), so a nonunit group requires a
square test at \(r/g\).
For a unit first index \(g=1\), both \(r\) and
\(-r\) are nonsquares modulo 337. Indeed
\(337=1\bmod4,\ 337=2\bmod5\), and
\(r=-5/16\bmod337\). This proves nonvanishing for
**every original summand in (1) and all unit groups**.
Grouped nonunits can cancel internally, and their
nonvanishing is unnecessary for the cost bound.

The unit part alone has \(\varphi(D)/8\) visits.
As \(D>X/2^{31},\ D<X\), ordering its distinct
prime divisors gives
\(\varphi(D)/D\ge1/(1+\omega(D))>2^{-29}\).
Thus more than \(2^{H-63}\) nonzero unit contributions
remain before combining different first indices.
At just one bit per visit and 320 decimal GB/s
that is over \(2^{H-130}\) years. The 21- or
42-bit result may have extensive further XOR
cancellation. This is a price for the explicit
sum, not a complexity lower bound for the read.

## Reproduction and independent checks

The [local replay](prime_shared_quarter.py) uses
the exact primitive projector in the binary cyclic
ring, a direct binomial product, a separately
expanded geometric base and the Laurent formula
with 1,024-bit series precision before division.
All five admissible odd orders on the registered
panels agreed. All five quarters differed from one
and omitting the cubic sum changed every result.
There were 7,176 distinct nonzero primitive
corrections across the separate panels. The code
checks distinct remainders within each panel,
a sufficient test for distinct binary polynomials.

The [independent C calculation](prime_shared_cycle.c)
uses two packed cyclic buffers, each at most
184,512 bytes, and the original factor list.
It emits the raw 31-turn words. The Python
comparison computes (1) independently in the
field with modulus \(X^5+X^2+1\), evaluating both
the generator and its cube.

| \(b\) | Phase | Reads | Nonzero | Errors dropping parity | Errors using class 3 alone |
|---:|---:|---:|---:|---:|---:|
| 31 | 1 | 960 | 930 | 932 | 930 |
| 31 | 3 | 960 | 924 | 928 | 936 |
| 93 | 1 | 2,880 | 2,792 | 2,800 | 2,804 |
| 93 | 3 | 2,880 | 2,820 | 2,796 | 2,772 |

All 7,680 projected values agreed. The \(b=93\)
panel included 172,800 nonunit-first pairs before
the four lifts at each phase. The additional (2)
replay reduced 153,600 terms to 92,160 groups on
128 row and phase combinations. Keeping the first
partner without adjusting the first index changed
29,728 group values. No physical coefficient was
generated.

~~~sh
clang -O2 -std=c11 -Wall -Wextra -Werror prime_row_wheel.c -o /tmp/prime_full_wheel
clang -O3 -std=c11 -Wall -Wextra -Werror prime_shared_cycle.c -o /tmp/prime_quarter_cycle
run_prime_check() {
  nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B "$@"
}
run_prime_check prime_row_shared.py /tmp/prime_full_wheel
run_prime_check prime_shared_inverse.py
run_prime_check prime_shared_replay.py /tmp/prime_full_wheel
run_prime_check prime_shared_quarter.py
run_prime_check prime_shared_quarter.py /tmp/prime_quarter_cycle 1
run_prime_check prime_shared_quarter.py /tmp/prime_quarter_cycle 3
run_prime_check prime_shared_quarter.py --groups
~~~

