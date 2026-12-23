# Lifting the two signed indices in an ordinary run

## Frozen checks · 2026-12-18

For one [pooled run](quadratic_line_radius_pool.md)
predict that the low product address chooses one slope
bit for each new seed bit. Preserve the signed geometric
weights and the integer high carry. Test whether summing
the geometric series over the entire low fiber suffices
for the scalar, or whether it can erase a contribution.
Require equality to the exact weighted scalar with the
carry retained. Reject the unweighted-carry shortcut on
one discrepancy.

* Keep the true width \(n=65536\), reduce to \(k=56\),
  \(L=7\), and use the radius start and the first
  admissible interval modulus under \(2^{11}\).
  Use runs \((j_0,e,v_0,q,m)\) equal to
  \((29,11,0,1,128),(1800,-13,0,1,128)\),
  \((13,8,2,3,42),(32,512,1,7,4)\) and
  \((29,0,0,1,128)\). At every binary depth
  through 16 follow the three low residues of
  \(T(w)\) for \(w=1,-3,48029\). Compare each seed's
  signed slope class with a separate modular inverse,
  check both extreme lifts, carry, and weight exponents
  for \(\beta=\alpha^{13}\). Verify that these runs
  occur inside actual modular affine arrays.
* On earlier positive-point inputs \(k=4,5,\ L=1\),
  take \(n=2,4,8\), every odd start through 11 and
  \(e=-2,-1,0,1,2\). Keep the longest initial run
  of up to four seeds staying in that set with every
  selected slope positive, requiring at least two
  seeds. Use \(v_0=2,q=3\), and \(\beta=\alpha^h\)
  at \(h=0,1,3,7\). At every depth and every low
  residue compare all lifted high coefficients to
  direct summation and the geometric projection.
  Check extraction against direct positive-point
  parity and independent Euler pentagonal products.
  Try treating the high carry as zero, discarding
  fibers of zero projected weight, and omitting the
  mixed product term when both indices move.
* Count nodes, visits and uncomputed high coefficients
  through the final scalar. One low-priority local
  thread, aiming below one CPU second. No target-sized
  powers, new primality labels or accelerator work.

## The scalar for a genuine run

Use \(X=2^{166096417}, A=X-1\), and \(n=2^{16}\).
The [signed slope](quadratic_line_radius_short_word.md)
is \(t=|1+4i|\) with \(-n/2\le i<n/2\). In an
ordinary run put
\[
  0\le s<m,\quad v_s=v_0+qs,\quad
  d_s=u_0+2j_0+2es,\quad D_s=Ld_s,\quad
  Y_{si}=D_s(1+4i).
\]
The seed difference \(e\) can be negative or zero.
The position step \(q\) is positive. The two field
elements are in the order-65,537 group, with
\(\alpha\) a generator. For \(T(y)=(y^2-1)/8\) write
\[
 P(z)=\sum_{s,i}\beta^{v_s}\alpha^i z^{T(Y_{si})},
 \qquad H=X/8-1.
\]
Take the [common binary section](quadratic_line_radius_bilateral.md)
\(B=\Lambda^X_{5X/8-1} E^{27}\), where
\(\Lambda^M_c\sum_j f_jz^j=\sum_j f_{Mj+c}z^j\)
and \(E(z)=\prod_{j\ge1}(1+z^j)\).
The weighted run answer is
\[
 [z^H]B(z)P(z)=
 \bigoplus_{s,i}\beta^{v_s}\alpha^i B_{H-T(Y_{si})}.
\]
Indeed \(1+X(8(H-T(Y_{si}))+5)=A^2-XY_{si}^2\).
The upper index \(H\) consists entirely of ones.
For \(M=2^b\), \(0\le b\le16\), there is no borrow
when subtracting a low address \(r<M\). The exact
answer, **including the high quotient**, is
\[
 \bigoplus_{r=0}^{M-1}
 [z^{\lfloor H/M\rfloor}]
   (\Lambda^M_{M-1-r}B)(z)\,(\Lambda^M_rP)(z).
\]

## Lift one fiber with its weights

The identity
\[
 T(D_s(1+4i))=T(D_s)+D_s^2(2i^2+i)
\]
makes every low address a permutation of the slope
residues for fixed \(s\). The difference of two values
of \(2i^2+i\) is the index difference times an odd
integer. Equivalently, for \(r=T(w)\bmod M\),
solve \(1+4i=\pm w D_s^{-1}\bmod 4M\), choosing the
one sign congruent to one modulo four. Every fiber
has \(mn/M\) slots counting multiplicity.

Use the seed stride
\[
 w_b=\frac{2M}{\gcd(2M,e)},\qquad
 E_b=\frac{Le\,w_b}{2M}.
\]
The stride is one for \(e=0\). It keeps \(D_s\)
fixed modulo \(4M\) and grows by at most two on
each lift. For odd \(e\) start with two seed parities
even at \(M=1\). This is necessary for this affine
parameterization. Using seed stride \(M\) when
\(e\) is odd and \(M\ge2\) shifts \(T\) by exactly
\(M/2\bmod M\), since the difference equals
\(L^2e(M/2)(d_s+eM)(1+4i)^2\).

At one address \(r\), use the lowest seed \(s_0\)
in each residue modulo \(w_b\) that occurs. Take
the least \(i_0\) in the signed interval in its
required slope class modulo \(M\). Write
\[
 s=s_0+w_bh,\quad i=i_0+Mj,\quad D=D_{s_0},
 \quad a=1+4i_0,\quad Y=Da,\quad C=(T(Y)-r)/M.
\]
Here \(0\le h<m_0=1+\lfloor(m-1-s_0)/w_b\rfloor\)
and \(0\le j<n/M\). The product and the entire
high part of the exponent are
\[
 \begin{aligned}
 Q &= Dj+E_bah+4ME_bhj,\qquad Y_{si}=Y+4MQ,\\
 (T(Y_{si})-r)/M&=C+YQ+2MQ^2 .
 \end{aligned}
\]
The prefactor is \(W_0=\beta^{v_{s_0}}\alpha^{i_0}\).
The remaining weight factors as
\((\beta^{qw_b})^h(\alpha^M)^j\). In particular
the mixed product term is invisible in the next
parity test but survives in the subsequent carries.

To lift to \(r+M\delta\), choose
\(0\le h_0<w_{b+1}/w_b\), omitting empty seed
classes. If the stride stays fixed, \(E_b\) is
even. Otherwise \(h_0\) is the new low bit of \(h\).
Since \(D,a,Y\) are odd the slope bit satisfies
\[
 j_0'=(\delta+C+E_bh_0)\bmod 2.
\]
Evaluate \(Q_0=Q(h_0,j_0')\). The new representatives,
carry and prefactor are exactly
\[
 \begin{aligned}
 s_0'&=s_0+w_bh_0,\qquad i_0'=i_0+Mj_0',\\
 C'&=(C+YQ_0+2MQ_0^2-\delta)/2,\\
 W_0'&=W_0(\beta^{qw_b})^{h_0}(\alpha^M)^{j_0'} .
 \end{aligned}
\]
For the root start at \(i_0=-n/2\), \(r=0\).
The next geometric ratios are \(\beta^{qw_{b+1}}\)
and \(\alpha^{2M}\). The construction keeps the
negative signed indices without any wrap in the
ordinary integer exponent.

## Which whole-fiber sums are available?

Let \(G_l(x)=\sum_{j=0}^{l-1}x^j\), evaluated as
\((1+x^l)/(1+x)\) away from one and \(l\bmod2\)
at one. Summing the geometric weights over a fiber
uses \(\min(m,w_b)\) blocks in the identity
\[
 (\Lambda^M_r P)(1)=
 G_{n/M}(\alpha^M)\sum_{s_0}W_0G_{m_0}(\beta^{qw_b}).
\]
The first factor is nonzero since its argument has
order 65,537 and its length is at most 65,536.
As a polynomial in \(\beta^q\) after removing
\(\beta^{v_0}\), this has \(m\) nonzero coefficients.
For uniform \(\beta\) at most \(m-1\) choices can
make it zero, since \(q\) is coprime to 65,537.
This statement describes the projection at one.

One can retain a whole seed fiber at a fixed \(j\)
as a finite weighted theta sum. Set \(a_j=a+4Mj\),
\(C_j=(T(Da_j)-r)/M\), and \(R=\beta^{qw_b}\).
The summand for this slope, including all its seeds,
is
\[
 W_0(\alpha^M)^j z^{C_j}
 \sum_{h=0}^{m_0-1} R^h
  z^{a_j^2(DE_bh+2ME_b^2h^2)} .
\]
For negative \(e\) some relative exponents are
negative but each shifted total is nonnegative.
The quadratic still depends on the slope. For
nonzero \(e\) on the actual radius support, all
\(|Y_{si}|\) are distinct by the
[slope-ratio bound](quadratic_line_radius.md).
Hence **each fiber has exactly \(mn/M\) distinct
high monomials with nonzero coefficients**. Even
a zero geometric sum cannot delete that polynomial.
For the exceptional constant run \(e=0\) all
seed words coincide. One geometric factor
\(\beta^{v_0}G_m(\beta^q)\) really does suffice
for the entire run.

## Cost through the scalar

All addresses at depth \(b\) use
\(2^b\min(m,w_b)\) blocks. Over the seventeen
levels there are at most \(m(2n-1)\) blocks. At
depth 16 each contains a single slope and any
remaining seed lifts. Explicit expansion of a
nonconstant run still reads \(mn\) distinct high
indices, up to 8,388,608. The weighted run is one
linear combination of the corresponding \(B_j\)'s.
If those bits are supplied only by individual
lookups, changing any one can change the answer.
This argument leaves open a joint arithmetic
evaluation using the particular structure of \(B\).

For individual lookups one can avoid a full square
per slot. The sequence \(F_s=D_s^2\) has second
difference \(8(Le)^2\). At fixed \(s\) initialize
the index at \(i=-2^{15}\) by
\(T(D_s)+F_s i(2i+1)\). The subsequent first
difference is \(F_s(4i+3)\) with constant second
difference \(4F_s\). Thus three initial squares
per run suffice by using \(D_0,Le,D_0+Le\), then
shifts and additions for these signed indices.
Charge the full-width additions, field updates,
the actual evaluation of \(B\), and extraction
of the output. Writing a dense prefix through
the largest requested index, above \(X/16\),
already exceeds \(2^{166096346}\) years at one
bit per entry and 320 decimal GB/s.

The [wide full-array budget](quadratic_line_radius_pool.md)
allows 72,048–80,763 modeled seconds per individual
seed word when expanded separately, about 1.10–1.23
seconds per slot inclusive of the high bit lookup.
It reserves 75 days, 1 ms per raw slot and two
25.722–38.582 day paths for proof and independent
replay. Its .55857773 floor requires the unverified
.87 normalized prime mean and acquisition within that
budget. No measured search gain, training, inference
or prime prediction enters these identities.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_pool_lift.py
~~~

The [replay](quadratic_line_radius_pool_lift.py)
used .51 user and .10 system seconds, 1.84 wall
seconds and 34,340,864 bytes peak RSS on the M4.
The first admissible miniature modulus was 2,039.
The five full-width runs gave 10,701 nodes, 21,930
independent low inversions and 42,570 checks of
endpoint carries and weight exponents. These tests
use the actual radius law at a small height.

The separate small positive-point controls use
selected truncated slope ranges, which can contain
equal products. Among 224 weighted runs there
were 72 with all products distinct. The lifted
polynomials matched all 1,120 fibers and the
geometric projections agreed. There were 2,080
slots checked by positive-point counts and 540 scalar checks
against a separate pentagonal construction of \(B\).
Omitting the mixed term changed 111 polynomials.
Fifty projected zeros hid nonzero polynomials and 39
hid nonzero scalar contributions. Suppressing high
carries broke 442 final answers. Deleting projected
zeros broke 28, including eight on distinct supports.
