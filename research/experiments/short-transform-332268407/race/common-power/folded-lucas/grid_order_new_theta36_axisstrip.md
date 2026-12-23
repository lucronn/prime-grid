# Counting horizontal strips on the binary prefix grid

The [earlier prefix search](grid_order_new_theta36_axisprefix.md) found
the prime **226,582,736,017,597** on a reduced test. Counting a whole
arithmetic strip at once used 65,536 strips in place of 2,172,665
ordinary horizontal rows. The strip calculation recovered the unique pair
\((11579495,2776359)\), taking 148.596 CPU ms against 126.792 ms for
ordinary rows in a single Python run. Each strip costs more arithmetic.

This gives a cube-root enumeration of the binary mark using just
congruences, Euclidean division and integer square tests. The
[earlier cube-root sweep](grid_order_new_theta36_altsum.md) shares work
across labels and uses primality decisions for eligible terms. This
strip implementation works per label. Its full sweep still needs
**at least \(2^{110730936}\) strips per prize-size label**.

[Replay and reduced checks](grid_order_new_theta36_axisstrip.py)

## A public partition of the grid

For one \(n=13\bmod24\) in the [prefix sampler](grid_order_new_theta36_axisprefix.md#sampling-and-decisions),
the mark is the parity of positive pairs \(x^2+12y^2=n\).
Here x and y are both odd. Take the smallest power of four M with
\(M^3\ge8n\). Use one strip for each odd \(1\le v<M/2\), containing
all positive horizontal rows \(y\equiv \pm v\bmod M\).

Sign the coordinates temporarily so \(y=v\bmod M\) and \(x=1\bmod4\).
Each positive pair has exactly one such orientation. The signed x
has a unique residue \(u\bmod M\) with \(u=1\bmod4\) and
\(u^2=n-12v^2\bmod 2M\). Indeed the right side is 1 modulo 8.
Substituting \(u=1+4w\) gives
\[
         w+2w^2=(n-12v^2-1)/8\bmod M/4.
\]
The unique solution modulo two lifts uniquely at each doubling of
the modulus because \(1+4w\) is odd. The replay uses Newton updates
to double the number of valid bits.

Write \(x=u+MX,\ y=v+MY\). Expanding the norm, dividing by \(2M\),
and using \(X^2=X\bmod2\) gives
\[
  (u+M/2)X+12vY=(n-u^2-12v^2)/(2M)\pmod M.
\]
The first coefficient is odd. Divide by it to obtain
\(X+aY=c\bmod M\).

## One discriminant per strip

Find integers \(d,e\) with \(e=da\bmod M,\ 0<|d|\le\sqrt M\) and
\(0\le e\le\sqrt M\). Start Euclidean division with the remainder and
coefficient pairs \((M,0),(a,1)\), using \(0\le a<M\). Stop at the
first remainder \(e\le\sqrt M\). Successive coefficient signs alternate
and the consecutive determinant has absolute value M. Thus the
preceding remainder, which exceeds \(\sqrt M\), times \(|d|\) is at
most M.

Every signed point in this strip satisfies
\[
              d x+e y=d u+e v+Md c\pmod {M^2}.
\]
Cauchy–Schwarz gives
\[
 |d x+e y|^2\le (d^2+e^2/12)n\le(13/12)Mn<M^4/4 .
\]
Therefore this congruence is a single exact line \(d x+e y=F\)
with F the centered residue. Put \(D=12d^2+e^2\). There are at most
two possible intersections, found from
\[
 G^2=Dn-12F^2,\qquad
 x=(12dF+eG)/D,\qquad y=(eF-dG)/D.
\]
For a square test both signs of G, taking zero once. Check integrality
and the two prescribed residues before counting. This last check handles
the case where multiplying by d discarded information. Restore absolute
coordinates. The unique orientation assigns each positive pair to one
strip, including multiple representations of composite labels.

## Size and checks

At \(2^{332192810}<n<2^{332192837}\), the number of strips \(M/4\)
lies between \(2^{110730936}\) and \(2^{110730946}\). The high row
coordinates never need individual visits. Even collapsing every
group of \(2^{64}\) consecutive strips to a single operation would
leave at least \(2^{110730872}\) groups per label. This limits this
enumeration and leaves the task of reading an aggregate symbolically
open.

For \(q=503,\ S=24q,\ r=1+12q,\ X=2^{20},\ K=\lceil X/S\rceil=87\),
the replay took every start \(K\le A<2K\) at strides \(2K,2K+1,3K-1\)
and all six prefixes of \(r+S(A+jB)\). Across 1,566 label visits,
350,784 strips and 596,408 ordinary rows gave the same 1,350 pairs.
There were 310 odd marks and 273 prime visits confirmed by FLINT.
All 552 odd and 1,014 even prefix results agreed with the
[independent strict-divisor-pair formula](grid_order_new_theta36_fast.md#the-bit-and-its-multiplicative-sections).
The fixture timings above compare two Python implementations, excluding
the independent primality check.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisstrip.py
~~~
