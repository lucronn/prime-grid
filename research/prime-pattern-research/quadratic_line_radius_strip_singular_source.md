# Uniqueness of the square correction under a singular projection

## Protocol · 2026-12-19

Use the [cofactor center](quadratic_line_radius_strip_cofactor.md)
at the original \(X,D,p,e,T,y,P\). Replace the unit
condition at three by \(H=7\cdot3^b\mid v,u\).
Keep the local sieve at every prime through \(2^{24}\),
and the 43 screen. Drop the additional wheel residue
projection. Test whether the copied label \(N_0\)
is still the only square correction.

* Use first the minimal exponent \(b_0=34931722\)
for the three-adic class modulo \(3D\). Seek an upper
bound for the number of offsets having a competing
correction for fixed \(y\). At larger \(b\) seek a
guarantee for every offset, pricing the resulting
supply and including the cut. Give no certified exclusion
to a high-probability estimate.
* Check the small equations at \(p=13,37,61\),
  \(1\le b\le3\), odd \(y\le301,\ (y,3p)=1\)
  and \(v=7\cdot3^b s\), \(s=1,3,\ldots,19\),
  \(p\nmid v\). Test the bound with both signs by
  direct positive pairs and by a congruence enumeration.
  Seek a failure of uniqueness before the bound applies.
  Check the two raw scales with and without a cut
  on a smaller subgrid. These are identities, with
  no yield estimates. Keep only tiny local powers.

## A guaranteed correction with 345 more ternary digits

Choose \(v\) in the same interval \((.22,.26)T\),
now imposing \(3^b\mid v\) in place of the old unit
condition. The factor seven is already in the wheel
and \(7\mid v\) as before. Keep \(v=1\bmod p\) and
the condition modulo eight. Put
\[
 A=p^{2e}(p y^2+3v^2),\qquad N_0=p^{2e+1}y^2,\qquad
 N=A-3u^2,\qquad H=7\cdot3^b .
\]
At \(b_0=34931722\), \(N=1\bmod3D\) is equivalent
to \(3^{b_0}\mid u\), since \(N_0=1\bmod3D\).
The class \(2\bmod49\) similarly requires \(7\mid u\).
For \(b\ge b_0\) take odd multiples \(u\) of \(H\)
and remove \(43\mid u\). Every retained label satisfies
the [trace conditions](quadratic_line_radius_strip_third.md)
and the full sieve through \(2^{24}\). At the larger
\(b\) we take a subset of that original proof class.

In the [comparison of raw scales](quadratic_line_radius_strip_cofactor.md)
the correction requires \(u=p^ew\), by parity of the
valuation at \(p\). The equation remaining is
\[
        3w^2+pz^2=3v^2+p y^2,\qquad H\mid w,v .
\]
Both \(z,y\) are odd units at three. Hence
\[
 z^2=y^2\bmod M,\quad M=3^{2b+1},\qquad
 z=\pm y\bmod 2M .
\]
Moreover \(0<z,y<T/\sqrt p\) since \(A<X\).
At \(b=34932067\), rational logarithm bounds give
\(T/\sqrt p<M\). Thus \(z=y,\ w=v\) exactly. This
is the first exponent satisfying this sufficient size
inequality. The unique correction lies in the band
and passes the 43 screen before the \(p\)-deletion.
For either the complete row or the band, the desired
bit after excluding \(p\mid u\) is \(R_0\oplus R_1\oplus1\)
with consistently scaled masks. The two copies of the
known term still cancel this additional one. The new
argument uses no wheel residue beyond seven on the
outputs.

## Uniform sampling at the minimal exponent

There is also a quantitative statement at \(b_0\),
with \(y\) fixed before the offset is sampled.
The number of other possible \(z\)'s is at most
\(T/(\sqrt p M)+2<2^{1092}\). For each \(z\ne y\)
the positive integer \(w+v\) divides
\[
            m_z=p|z^2-y^2|/3<T^2<2^{221465000}.
\]
This integer divisor and the sign of \(z-y\)
determine \(w-v\), and hence \(v\). The number
of offsets per competing \(z\) is at most \(\tau(m_z)\).
Each of the 54 primes through 256 contributes at
most \(2^{28}\) choices. At larger primes
\(q^r\parallel m_z\) use \(r+1\le2^r<q^{r/8}\).
Thus the total number of bad offsets is at most
\[
        2^{1092+54\cdot28+221465000/8}<2^{27686000}.
\]

The offset period is below \(2^{24286730}3^b\).
The interval has more than \(2^{31079838}\) choices
at \(b_0\) and \(2^{31079291}\) at the larger exponent.
Consequently the probability of a second correction
for a uniform offset at \(b_0\) is below \(2^{-3300000}\).
This bound permits rare exceptions. Only the larger
choice above gives a universal guarantee by this argument.

The interval \((.1,.2)\sqrt X\) contributes more than
\(\sqrt X/(1024\cdot3^b)\) odd multiples of \(H\)
after both exclusions by counting complete periods
or subtracting two individual progressions. They are
distinct in-band labels. This gives more than
\(2^{110730925}\) and \(2^{110730378}\) respectively.
These enormous sums would still require localization
and control of composite marks. Their prime density
and evaluation cost have not been established.

## Replay

The [checks](quadratic_line_radius_strip_singular_source.py)
found 8,451 reduced centers. Two enumerations agreed
throughout. There were 4,074 forced singletons and
25 examples with multiple solutions outside the
sufficient bound. At \(p=13,b=1,v=315,y=5\), both
\((231,103)\) and \((315,5)\) occur in the equation.
The reduced equation controls omit the production wheel.
The 38 comparisons on 785 labels included both cuts
and a multiple-solution example.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_source.py
~~~

The M4 replay used .10 CPU and .13 elapsed seconds,
29,065,216 bytes peak RSS. No production powers, GPU,
cloud or training. Any proof and replay on one eligible
label still need the [modeled 90.23–101.97 T4-days](quadratic_line_radius_strip_third.md),
plus setup and reserve.

