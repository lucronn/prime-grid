# Faster elliptic witness production for the pooled quartics

The signed projection reduced producer time from 10.018 to 7.084 ms
at 3,007 bits and from 15.420 to 11.534 ms at 3,560 bits. These are
medians of six interleaved single-thread CPU runs per method on two
prime controls. At full scale the verifier still accounts for over
98% of the earlier main product count. The improvement saves about
0.44–0.50% of the combined count at the two endpoints, before block
setup and inversions. No prize-size power was run.

[Replay](grid_inspector_producer.py) · [Family](grid_inspector_union.md) ·
[Signed doubling and verification](grid_heritage_witness.md)

## Projection

Write \(P=2^{82589933}-1,\ v=Q_A/P,\ t=8v,\ n=1+(tP)^4\).
The previous Gaussian elliptic argument applies since \(4t^2<P\),
v is odd and prime to three. At a prime n use \(a=4\) for
\(5\nmid v\) and \(a=9\) otherwise. The twist
\[
 (a^3-a)y^2=x^3-x
\]
then has all its points killed by \(t^2P^2\). The abscissa of
\([t^2](a,1)\) gives a certificate whenever the point is nonzero.
A separate verifier tests for order P or \(P^2\), either sufficient by
the Gaussian split exclusion. A zero point requires another seed.

Instead of a general ladder for \(v^2\), first apply six abscissa
doublings to remove the factor 64. Process each factor of v twice.
Every factor is \(u2^k+e\), with \(u=1,e=-1\) for a Mersenne
and \(u=17a_i,k=2220+2i,e=1\) for an auxiliary prime.
At the start of each block normalize the current point to \(R=(a,1)\)
on the twist \(d y^2=x^3-x,\ d=a^3-a\). This is a change of y scale,
which preserves the abscissas of all multiples.

1. Use the previous six-product signed doubling k times to obtain
   \(S=[2^k]R=(x,y)\).
2. For \(u>1\), use a short differential ladder to obtain the
   abscissas z and b of \([u]S\) and \([u+1]S\). With \(f(X)=X^3-X\),
   recover the ordinate of \([u]S\) by the chord identity
   \[
   y_u=\frac{f(z)+f(x)-(b+z+x)(z-x)^2}{2dy}.
   \]
   For \(u=1\) simply take \(z=x,\ y_u=y\).
3. Return the abscissa of \([u]S+eR\),
   \(d((y_u-e)/(z-a))^2-z-a\).

When the seed has nonzero P-component at prime n, the intermediate
points retain it. The factors are coprime to P and the ladder's
positive multiples are below P. Also \(1<2^ku<P-1\) and \(u+1<P\),
so the required chords have distinct abscissas. The replay treats chart
or inversion failures as missing proposals. Certificates carry the
primality decision.

## Product counts and controls

A general ladder uses four products for the initial double and ten
for each remaining bit of \(v^2\), plus 24 products for the six doublings.
The block method uses \(6k\) per long run, with
\(4+10\lfloor\log_2u\rfloor\) more for each auxiliary ladder. These
loop counts treat squares and products equally. The new version also
uses boundary arithmetic and at most four inversions per block, plus
one initial normalization.

| Mask | Blocks | General ladder | Signed blocks |
|---|---:|---:|---:|
| Empty | 26 | 9,165,398 | 5,499,252 |
| Full | 80 | 10,385,898 | 6,234,572 |

The order-\(P^2\) verification loops require 825,899,330 further
products at either endpoint. The [scalar screen](grid_inspector_union.md)
uses about 332 million squares and additional multiplies.

For reduced tests put \(P=2^s-1,\ v=(2^p-1)(1+17a2^k)\). The auxiliary
multipliers in these controls require no primality assumption. FLINT
verified P. Base-three Pocklington with the known \(P^4>\sqrt n\)
proved both candidate primes separately. Independent affine
multiplication, the general ladder and signed blocks agreed on the
two abscissas. Both passed the full order-\(P^2\) verifier. Timing
includes boundary arithmetic and excludes verification.

| s | p | k | a | Bits | Producer speedup |
|---:|---:|---:|---:|---:|---:|
| 521 | 107 | 107 | 775 | 3,007 | 1.41× |
| 607 | 89 | 181 | 51 | 3,560 | 1.34× |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_producer.py
~~~
