# Minimum binary product filters for the ternary trace

## Protocol · 2026-12-18

Use the [ternary trace](quadratic_line_radius_ternary.md),
[selector](quadratic_line_radius_orientation.md) and
[complete radius](quadratic_line_radius.md). Try weights
on the product residues that allow every harmless alias.
The cost metric is the number of separated factor channels,
then the number of cross-products in a dense periodic trace
with independently variable inputs. Compare the ordinary
power-of-two congruence on exactly the same boxes. Charge
the representation and the final independent proof separately.

* Predict that on a cyclic principal-unit group of size
  \(U\), the minimum rank over characteristic two with
  a one at offset zero and zeros at offsets
  \(-s,\ldots,-1,1,\ldots,t\), \(s+t<U\), is
  \(1+\max\{j\le s+t:(j\mathbin{\&}s)=s\}\).
  Test by exhaustive completion and direct elimination through
  \(U=8\). Check the actual \(9,25\bmod32\) block, the
  \(7,23\bmod32\) block and several odd steps. Test the
  selected-row restriction by independent elimination and
  a recursion using Lucas digits. Check multiplicative
  cocycles and a nontrivial additive carry on small groups.
* Let \(Q_0=3^{209590343}\) be the first power above \(X^2\).
  For the unshifted decoder trace at \(Q=Q_0/3^r,\ h=Q/3\),
  write an alias as \(N+8hk\). Use both signs of the
  split factors. At \(r=3\) with full boxes, predict
  \((s,t)=(9,18)\), \(U=32\), support \(\{0,20\}\),
  ranks 28 and 16 on all and selected rows per sign.
  At \(r=7\) with the \(23/16\) corner cut, predict
  \((729,1049)\), \(U=2048\), support
  \(\{0,1056,1280,1312\}\), ranks 1760 and 883.
  In the two complete inverse blocks (products one
  modulo 32) predict ranks 7 and 440 respectively.
  Measure separately restricting the cofactor to residues
  inverse to some selected row. Do not infer optimality
  for this extra restriction.
  Reject a mask if it admits a single nonzero offset
  in the stated range. Check the dense periodic count
  by explicit field arithmetic in miniature examples.
* Try to realize every offset on actual allowed inputs
  by choosing a prime first factor in one of the two
  selected classes just below the normalized box limit
  at shell 32. Reduce the target powers only modulo the
  small prime. Test whether a suitable seed exists at
  slope 1 or 16383. Distinguish independent term weights,
  the ordinary divisor parity, optional sieves on the
  cofactor and cancellation in the tagged word.
* Test the first fixed mask on all 65 miniature batches
  at \(a=9,11,\ldots,19\) and the second where its
  modulus divides \(X\), at \(a=15,17,19\). Compare
  direct divisors with projected aliases, including the
  complete tags. Check literal factor products at \(a=9\).
  Use one fewer congruence bit as a control and identify
  any toy ratio where a target mask fails. A failure outside
  the target interval needs an explicit height adjustment.
  One low-priority CPU thread, no training, new prediction
  holdouts, GPU, cloud or target-sized integers.

## Which offsets matter

Put \(X=2^{166096417},\ A=X-1,\ N_t=A^2-X(Lut)^2\).
Every prime divisor of \(N_t\) sees two as a square.
When the prime divides \(Lut\) it divides \(A\), so
two has odd order. Otherwise use the displayed equality
and the odd exponent of \(X\). Every factor is therefore
\(\pm1\bmod8\). Also \(N_t=1+(Lut)^2\bmod3\) is a unit.
Keep \(d\) in the selector \(D\), \(d,e\) units at three,
with \(d=e=\epsilon\bmod8,\ \epsilon=\pm1\). A true
product is \(1\bmod X\). The ordinary target parity
counts one orientation of each divisor pair.

The unshifted trace to the decoder field contributes
\[
 [h\mid de-N_t]\,\omega^{(de-N_t)/h},\qquad
 h=3^{209590342-r},
\]
where \(\omega\) is a primitive cube root of unity and
the value off the indicated support is zero. This follows
by summing the \(h\) conjugates with exponents \(1+3j\).
Thus \(de=N_t+8hk\), with phase \(\omega^{8k}\).
For a power of two \(U\) with \(8U\mid X\), the offset
modulo \(U\) can be read as \(h^{-1}(de-1)/8\bmod U\)
using just the product modulo \(8U\).

The full boxes have \(0<de<BX^2\) with \(B=2\).
For \(B=23/16\), cut the upper corner of the top shell
pairs as in the ternary trace. Every omitted product is
at least \(B^2X^2/2>X^2\). Since \(0<N_t<X^2\), it
suffices to keep offset zero with weight one and set
all other weights to zero in
\[
 -s\le k\le t,\qquad
 s=\lfloor X^2/(8h)\rfloor,\quad
 t=\lfloor BX^2/(8h)\rfloor .
\]
The symbol \(t\) in this interval denotes its positive
endpoint. Slopes are written as subscripts below.
Using \(1.12372<Q_0/X^2<1.12373\) gives exactly
the two intervals in the protocol.

### Necessity for independent terms in these boxes

Both endpoints are attainable. In fact for **every**
offset in each interval, in each sign, there exists an
allowed seed and an actual selected pair at that offset.
The following proof uses only powers reduced modulo
small primes and the certified interval for \(Q_0/X^2\).

1. For \(k<0\) take \(N_1\). The seed bounds give
   \(N_1/X^2>1-2^{-25}>8hs/X^2\). For \(k\ge0\)
   take \(N_{16383}\). Since \(u>\sqrt X/(16384L)\),
   \(N_{16383}/X^2<1/8192\). In either case
   \(0<m=N_i+8hk<(B-2^{-16})X^2\).
2. Use a prime \(p\equiv 8+\epsilon\bmod32\)
   in \(((B-2^{-16})2^{32},B2^{32})\) with
   \(p\nmid A\) and \(A^2+8hk\) a nonzero square
   modulo \(p\). The [finite witness loop](quadratic_line_radius_newton.py)
   checks every offset in both signs using primality and
   Euler's criterion. The two short intervals used four
   distinct witnesses per sign for \(r=3\), and ten and
   twelve for \(r=7\). Here \(p>2^{20}\), so \(L,i\)
   are units and \(X\) is a square modulo \(p\).
   Hence some class of \(u=u_0+2j\bmod p\) forces
   \(p\mid m\).
3. The seed interval has \(J=2^{82292722}\) choices.
   Even requiring \((A,u)=1\) leaves a witness.
   In the specified class there are \(M\ge\lfloor J/p\rfloor\)
   choices. Each prime \(q\mid A\) removes at most
   \(M/q+1\). All such primes exceed \(2^{25}\)
   by the [radius calculation](quadratic_line_radius.md),
   and there are fewer than \(166096417/25\) of them.
   Their union removes less than \(M/4\).
4. Take \(d=p,\ e=m/p\). The first factor is selected
   because \(p-\epsilon=8\bmod32\). The cofactor is
   in the same sign class and \(e<X^2/2^{32}\).
   The normalized first factor is below the cut.
   Also \(3\nmid m\). Whenever \(4\mid k\) the
   cofactor is \(25\bmod32\) for \(p=9\bmod32\)
   and \(23\bmod32\) for \(p=7\bmod32\).
   Those two cofactor classes are entirely unselected.
   Thus each multiple of four is witnessed in the
   corresponding complete inverse block.

The slopes have distinct residues modulo \(h\).
Otherwise \(h\mid (N_i-N_j)/X\), a nonzero integer
of absolute value below \(X<h\). In a test that allows
an arbitrary weight on a box term, isolate the witnessed
pair. Its single surviving tag and phase are nonzero.
This forces all the claimed values of any **common
product-only mask per sign** required to work on every
seed with such weights. The same argument applies when
the two factor inputs may independently isolate rows
and columns. It establishes the constraint on the *value*
at each offset, without requiring arbitrary residues for
the witnessing first factor.

The ordinary parity computation uses fixed term weights.
Other divisors of \(m\) can cancel the witness. Further
sieving can remove the entire offset, for instance when
a prime in \(L\) divides \(A^2+8hk\) and both inputs
are restricted to units there. Seed-specific masks may
have different requirements. The interval still suffices
in all of these cases when the extra restrictions preserve
the true pairs.

## Exact rank and filters

Let the base modulus be \(b=8\) for a sign or \(32\)
for either complete block. Normalize each coset by
dividing by its representative and the other by the
inverse representative modulo \(bU\). The coordinates
now range over \(H=1+b\mathbb Z\bmod bU\), cyclic
of order \(U\) generated by \(1+b\). Over any field of
characteristic two consider a product matrix
\[
 K_{x,y}=w(xy),\qquad F(k)=w(1+bhk),\quad x,y\in H .
\]
Its rank equals the minimum number of terms \(f(x)g(y)\)
whose sum equals \(K\).

Write \(f(i)=w((1+b)^i)\). The columns are all cyclic
translates of \(f\). With \(T\) the unit shift and
\(\Delta=T+1\), we have \(\Delta^U=0\). If the least
\(R\) with \(\Delta^R f=0\) is positive then
\(f,\Delta f,\ldots,\Delta^{R-1}f\) are independent
by applying differences until just the first nonzero
coefficient remains. They span the translates. This
also gives an explicit separation using
\(T^j f=\sum_{\ell<R}\binom j\ell\Delta^\ell f\).
The rank is zero for the zero function.

Modulo two, \(P_j(i)=\binom ij\) depends only on the
low \(\log_2 U\) bits for \(j<U\). By Pascal's identity
\(\Delta P_j=P_{j-1}\), with \(\Delta P_0=0\).
The columns span precisely the first \(R\) Pascal functions.
Their filtration is unchanged on replacing the logarithm
index by the offset. Indeed
\[
 k\longmapsto \log_{1+b}(1+bhk)\pmod U
\]
preserves the valuation of every difference, truncated at
\(\log_2 U\), by \(v_2((1+b)^j-1)=v_2(b)+v_2(j)\)
for positive \(j\). Digit \(i\) therefore changes by XOR
with a function of lower digits. By Lucas, \(P_j\) is
the product of the bits set in \(j\). Replacing bit \(i\)
by any function of lower bits gives monomials of weight
at most \(2^i-1\) in place of weight \(2^i\). Thus
each \(P_j\) maps to itself plus terms of smaller index.
The same argument covers a sign change and a translation.

Now index the window by \(v=k+s\). On \(0\le v\le s+t\)
the prescribed sequence is the single spike at \(s\).
Newton interpolation fixes its coefficient at \(P_j(v)\)
to \(\binom js\bmod2\) for \(0\le j\le s+t<U\).
Set all subsequent coefficients to zero. This proves
attainability and the lower bound
\[
 R_{\min}=1+\max\{j\le s+t:j\mathbin{\&}s=s\}.
\]
In particular \(R_{\min}\ge 1+\max(s,t)\), by applying
the same reasoning on each one-sided subinterval. The
least power of two strictly above \(\max(s,t)\) costs
less than twice this rank. If \(s+t\ge U\) with both
endpoints below \(U\), the full spike is forced.
An endpoint at least \(U\) conflicts with normalization.

For the two target choices the sparse masks in the
protocol attain this optimum. One direct verification
uses \(C(z)=\sum_k F(k)z^k\) modulo \(z^U+1\).
Translation now acts by \(z^{\pm1}\), hence the rank
is \(U-\operatorname{ord}_{z=1}C\). The orders are
4 for \(1+z^{20}\) and 288 for
\[
  1+z^{1280}+z^{1056}+z^{1312}
  =(1+z^{256})(1+z^{256}+z^{512}+z^{768}
                    +z^{1024}+z^{1056}).
\]
The final parenthesis starts at order 32. Since all
retained offsets are multiples of four, the complete
blocks at base 32 have the same masks with indices
divided by four. Their ranks are exactly 7 and 440,
the optima for \((\lfloor s/4\rfloor,\lfloor t/4\rfloor)\).

### The real selector reduces the row count

For \(d=\epsilon+8i\), \(U=2^n\), the possible selected
residues are
\[
 S_U=\{0,U/2\}\ \cup\
 \bigcup_{\ell=0}^{n-2}\{i:i=2^\ell\bmod2^{\ell+2}\}.
\]
The first two classes have selected higher lifts.
Taking units at three preserves every class by CRT.
There are \(U/2+1\) distinct rows. A common shell
such as shell 32 contains all these lifts and its
cofactor prefix contains all columns, even below the
corner cut. The two complete blocks above use
\(i=1\bmod4\) in their respective signs.

On restricting the first side to a set \(S\), the
column span is exactly the first \(R\) Pascal functions
restricted to \(S\). Its dimension increases weakly
with \(R\), so the full-rank optimum also minimizes
this restricted rank. For a direct calculation put
\(m=U/2\) and let \(S_0,S_1\) be the two halves of
\(S\) projected modulo \(m\). At \(R\le m\) recurse
on \(S_0\cup S_1\). At \(R>m\) the first \(m\)
columns span all values on the union. Subtract rows
with the same projection to get the remaining rank
on \(S_0\cap S_1\) at width \(R-m\). The replay
checks this recursion against elimination on actual
product residues.

| Boxes and period | Rank before selection | Exact congruence per sign on \(D\) | Sparse mask per sign on \(D\) |
| --- | ---: | ---: | ---: |
| Full, \(Q_0/27\) | 28 of 32 | 17 | 16 |
| Trimmed, \(Q_0/2187\) | 1760 of 2048 | 1025 | 883 |

The last column is also measured after discarding
cofactor residues outside \(S_U^{-1}\) in multiplicative
coordinates. The measured ranks coincide. Optimality
under simultaneous row and column restrictions remains
open. For an explicit separated implementation one can
retain independent bitset rows and record their XOR
coefficients during elimination. This setup depends
only on the mask, sign and \(h\bmod U\).

### Two types of cocycle

Let \(C\) be a multiplicative group 2-cocycle on a
finite dyadic group \(G\), with trivial action on the
nonzero elements of a finite binary field. Write
\(a(x)=\prod_z C(x,z)\). Multiplying the cocycle
identity over \(z\) gives
\(C(x,y)^{|G|}=a(x)a(y)/a(xy)\). The power map is
invertible by Frobenius. Thus \(C(x,y)=b(x)b(y)/b(xy)\).
After nonzero row and column scalings, twisting a
product mask by \(C\) only replaces \(w\) by \(w/b\).
Zero constraints persist and the central value can
be normalized, so the same bound applies.

For an additive cocycle, allow
\(K(x,y)=w(xy)+A(x)+B(y)+C(x,y)\) on a full cyclic
block. Suppose the fibers \(xy=1\) and \(xy=g\)
are each constant, with \(g\) a generator. By the
cocycle identity
\[
 K(x,yg)+K(x,y)=w(xyg)+w(xy)+C(xy,g)
                  +B(yg)+B(y)+C(y,g).
\]
Taking \(x=y^{-1}\) forces the last three terms
together to be constant. The difference therefore
depends only on \(xy\). Starting at \(xy=1\) and
iterating proves \(K\) itself is product-dependent.
Offset one in the base-32 blocks gives such a generator
because \(h\) is odd. This argument needs both *whole*
fibers fixed. The prime witnesses fix product-only
weights but do not impose these entire fibers on an
arbitrary pair-dependent correction.

## Multiplication cost and replay

Consider dense tables allowing independent values at
every dyadic residue and every unit modulo \(Q=3h\).
For one target \(N\), a row \(d\bmod h\) pairs with
exactly \(e=N/d\bmod h\). On their three lifts the phase
is \(\omega^{(de-N)/h}\omega^{ie}\omega^{jd}\)
for lifts \(d+ih,e+jh\), since \(3\mid h\). This is a
rank-one block. The ternary matrix has rank \(\varphi(h)\)
over the decoder field. CRT separates it from the dyadic
matrix by a Kronecker product. Thus the two masks reduce
the minimum number of cross-products between independent
linear combinations of these inputs from \(34\varphi(h)\)
to \(32\varphi(h)\) and from \(2050\varphi(h)\) to
\(1766\varphi(h)\), respectively. These are reductions
of 5.88% and 13.85% at fixed periods.

For a complete tagged word retain just one lift of every
unit modulo \(h\). The 8192 distinct targets give disjoint
permutation supports with nonzero entries. A row basis
must cover all columns, and each row covers 8192. The
ternary rank is at least \(\varphi(h)/8192\). Both
two-sign ranks above exceed \(X^2/5\) for a single label,
so this arbitrary-table interface still costs more than
\(X^2/40960\) cross-products for a tagged word. Streaming
even one bit per independent input at 320 decimal GB/s
would take over \(2^{332192752}\) years. The projected
cost already exceeds the [budget](quadratic_line_radius.md)
of 17,950–20,120 seconds per batch before the work of
constructing the tables, reading the tags, decoding, retries,
deterministic proof and independent replay. Reusing setup
across all 1024 batches cannot close that gap.

Actual boxed inputs are highly constrained and many
residues are absent within a single shell. Four offsets
can increase work in a direct progression loop. The
rank counts apply to the specified interfaces and leave
implicit evaluation on structured inputs open. No
discovery probability or wall-time gain follows from
these multiplication counts.

The single M4 replay used .60 user and .06 system CPU
seconds, .78 wall seconds and 62,570,496 bytes peak RSS.
It checked 552 masks, 1104 complete orientation blocks,
196 interval minima (64 below the dyadic cost), 2217
multiplicative twists, 552 additive controls and sixteen
literal dense trace matrices. The independent arithmetic
comparisons here are in one implementation.

* At \(r=3\) all 1528 labels and 65 words passed,
  including 24 labels with literal product tables.
  Losing one congruence bit broke 25 labels and ten
  words. One height exceeded the nominal offset interval
  but its extra possible offset was also excluded.
* At \(r=7\) the fixed mask failed on 154 of 1359
  labels and 19 of 36 words. Failures occurred only
  outside its bound, at \(a=15,19\). The surviving
  offset \(-736\) changes \(1073643521\) to \(30601985\)
  at \(a=15\), and \(274876334081\) to \(21417240833\)
  at \(a=19\). Falling back to offset zero modulo
  2048 passed every label. Using only 1024 broke
  17 labels and six words.

For a new height recompute the interval from its actual
period. A next test can delete offsets certified impossible
by wheel primes in both factors and solve the resulting
gapped interpolation problem. This also requires charging
the cost of implementing the two unit restrictions.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_newton.py
~~~
