# Minimum addition depth from a single full-order seed

For the first [Eisenstein grid](grid_order_new.md) label, a point of
order D obtained from one full-order seed requires at least **124,648,251**
successive layers of group additions. A first abscissa coincidence that
depends on the seed's finite order requires at least **166,197,702**
layers. Both counts allow free rotations and unrestricted parallelism.
[Affine checks and interval arithmetic](grid_order_new_depth.py)

## Model and probability

Use the prime case of the [twist calculation](grid_order_new.md#producing-a-witness-on-the-correct-twist).
Write \(r=uv,\ w=r^{2M},\ s=(M+1)/2,\ D=r^s\), with distinct primes
\(u,v\equiv2\bmod3\). Assume a prime label, so that the rational group
on this twist equals \(E[w]\). A seed R drawn uniformly from its
nonidentity points up to sign has exact order w except with probability
at most \(1/u^2+1/v^2\). Indeed the points killed by \(w/p\) for either
\(p=u,v\) have proportion \(((w/p)^2-1)/(w^2-1)\), and identifying
opposite points preserves this fraction. This bound is below
\(4.09\cdot10^{-16}\) on the full grid.

Start with R and the identity. At each layer allow any number of sums
or differences of earlier points, with free copies, negations and
rotations by the curve automorphism \(\omega:(x,y)\mapsto(\omega x,y)\).
Allow adaptive choices of operands. The bound concerns producing a point
by these operations. It permits the usual differential addition ladder
with a known difference. A specially constructed seed, an extra point,
a different endomorphism at a different cost, or a test of the actual
field coordinates can require a separate analysis. A supplied
certificate already starts with an order-D point.

## Annihilator and depth

At a full-order seed, \([A]R=O\) for \(A=a+b\omega\in\mathbf Z[\omega]\)
exactly when both coefficients are multiples of w. To prove this, let
\(g=\gcd(a,b,w)\). Then \([A/g]\) kills \([g]R\) of order \(w/g\).
Composing with the conjugate shows \(w/g\mid\operatorname{Norm}(A/g)\).
If a prime p divides \(w/g\), the coefficients of \(A/g\) cannot both
vanish modulo p, so its norm is nonzero modulo p by inertness. This
contradiction gives \(g=w\).

Along any realized computation, every depth-t point is \([A]R\) for
some \(|A|\le 2^t\) in the complex embedding, since the six units have
absolute value one and additions obey the triangle inequality. If the
point is nonidentity and killed by D, then \(w\mid DA\) in the ring.
Thus \(A\ne0\) is a multiple of \(w/D\), and its magnitude is at least
\(w/D\). The bound is attained by multiplying by \(w/D\). A positive
integer n can be formed at addition depth \(\lceil\log_2 n\rceil\)
by recursively adding its two halves in parallel. The original ladder
also reaches this depth in group operations at the odd multiplier
\(w/D>1\).

For two points at depth at most t, equal abscissas (including matching
infinities) imply \(w\mid A-B\) or \(w\mid A+B\). If \(A\ne\pm B\)
as ring elements, then \(2^{t+1}\ge w\). This bound is attained by
comparing the points at \((w-1)/2\) and \((w+1)/2\) in parallel, which
are negatives. Reaching infinity with a nonzero coefficient
requires \(2^t\ge w\).

These are depths for full-order seeds on a prime. An early coincidence
on a composite can still give a rejection if one permits a rare
full-order failure at a prime. The bound gives no estimate of how often
such rejections occur. A deterministic exclusion would need additional
information about the seed.

## Arithmetic and controls

For \(u=70{,}000{,}481,\ v=70{,}000{,}157,\ M=3^{13}\), interval
logarithms give
\[
 \left\lceil(2M-s)\log_2 r\right\rceil=124{,}648{,}251,\qquad
 \left\lceil2M\log_2 r\right\rceil-1=166{,}197{,}702.
\]
A layer of group additions can require multiple field operations.
The counts measure the dependency chain.

Independent affine additions stored the ordinate as \(y\sqrt d\),
where \(d=x_0^3+c\) at the seed. They confirmed full order for all
29 primes in the original 884 cases and all six primes among 128
additional cases. The latter use the first eight primes in each
progression starting at 2,500, \(M=3,9\), and the first admissible
seed from abscissa two onward. The verifier rejected the other 122
inputs. On all 35 primes the produced abscissa agreed with the affine
calculation. With \(L=w/D\), the multiples \(L\) and \((1-\omega)L\)
had exact order D. Neither \(L-1\) nor
\((1-\omega)\lfloor L/2\rfloor\) gave a point killed by D. The
two multiples at \((w\pm1)/2\) had equal abscissas and opposite
ordinates in every case.

A separate comparison against the differential ladder checked 73,665
abscissas over \(p=7,13,19,31,37,43\), \(c=1,\ldots,6\) from every
finite nonzero seed with nonzero d through scalar
\(2(p+2+\lfloor2\sqrt p\rfloor)-1\). This included 6,759 infinities,
2,619 zero abscissas and 35,130 comparisons with nonsquare d. Every
comparison agreed. The full replay used 1.21 CPU seconds on a
low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_depth.py
~~~

