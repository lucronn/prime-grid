# Matching the two ends of the signed representation tree

## Protocol · 2026-12-19

Target one full raw signed class as in the [whole group](quadratic_line_radius_strip_singular_grid_wholeblock.md).
Use forward prefixes of \(a\) internal signs, a fixed middle
of \(m\) internal signs and reverse suffixes of \(b\) signs
including the terminal one. For two distinct prefixes sharing
their last \(t\) signs and two distinct suffixes sharing their
first \(u\) signs, predict an **exact** determinant valuation
\(m+t+u+4\) on the four signed outputs. Test all pairs
on small rectangular arrays, including no intervening steps,
and prove the formula or stop on a mismatch.

Use multiplicative separation modulo \(2^{m+4}\) and
an exact filter at nine and the remaining bits. Compare the
resulting signed position multiplicities and every child XOR
with direct whole-label arithmetic on exactly the same
positions. Try \(k=12,15,18\) with lags 3, 4, 5 and fresh
\(k=21,24\) with lag 6. Fix the small prefix coefficient
to nine and its width to lag plus four. Include the wrong
extra bit, an unsigned or color-blind control, the actual
two endpoint signs and all composite marks. Record live
prefix and suffix counts, bucket collisions, verification
work, successful paths and occupied cells. Compare costs
against both the original path count and small direct
factorization.

Bound the **worst-case** sum of the verification work by
counting how many middle words can produce any one
collision of prefix keys or suffix keys. Seek a proof
independent of the target, without a random-residue
assumption. Account for table building, memory, output
precision and the \(k=166096422\) case before proposing
any scale-up. No target powers or cloud.

### Second pass after the balanced joins

The two collision sums were equal in all five balanced
splits. Their common values were 312, 1264, 5088, 20416
and 81792. Predict the following exact refinement for
**any** positive outer length \(h\) and middle length
\(m\ge0\):
\[
  S(h,m)=2^{h+m}+2^{2h-2}-2^{h-1}.
\]
Test both directions on all pairs \(1\le h\le8\),
\(0\le m\le7\) with a nonconstant opposite end, and
fresh asymmetric cuts including \(h=9\) and \(m=8\).
For unequal last prefix signs, the ratio of the two
outputs should run once through a complete coset of
\(1+16\mathbb Z\) as the next \(m\) signs vary. Test
the analogous assertion on suffixes. Check all one-bit
extensions for lost coverage. Independently test if the
complex character array of a balanced cut at modulus
\(2^{h+4}\) has exactly orthogonal rows using integer
multiplicity counts. Test primitive and lower conductor
characters and separate this matrix statement from the
single desired cell.

## An exact valuation for every minor

Use the [tree](quadratic_line_radius_strip_singular_grid_tree.md) starting at \(v=(2,3,1)^t\).
An internal sign \(e\) multiplies the state by
\[
 T_e=\begin{pmatrix}0&2&0\\ e&0&3\\-e&0&1\end{pmatrix}.
\]
The last sign contributes the row \((e,1,0)\). Write
\(w(X,B,Y)=R_Y M_B V_X\) for the signed output of prefix
\(X\), middle \(B\) and suffix \(Y\). The last sign is in
\(Y\). For two different prefixes and two different suffixes
of their respective lengths let \(t\) count the common last
signs of the prefixes and \(u\) the common first signs of
the suffixes. The determinant on the four outputs satisfies
\[
       v_2\det(w(X_i,B,Y_j))_{i,j=1,2}=t+m+u+4.             \tag{1}
\]
There is no generic-position condition.

Absorb all the common signs into the middle. Now the prefix
columns \(V,V'\) differ in their last step and the suffix rows
\(R,R'\) in their first step. For \(V=(a,b,c)^t\) at
a fixed length, \(a=2\bmod4\), \(a\bmod8\) is fixed, and
\(b,c\) are odd with fixed residues modulo four. Also
\(b+c=4c_{\rm prev}\) is fixed modulo 16, including the
initial sum four as a separate base case. Thus, using
\(\Delta\) for differences between two words,
\(\Delta b/4=\Delta c/4\bmod2\). After the differing step,
\[
 \frac{\Delta a}{8}=\frac{\Delta b_{\rm prev}}4,\qquad
 \frac{\Delta b}{4}=\frac{\Delta c_{\rm prev}}4+1\bmod2 .
\]
The second identity uses \(a_{\rm prev}+a'_{\rm prev}=4\bmod8\).
Consequently \((V\times V')/8=(0,1,1)^t\bmod2\).
For its first entry, write \(bc'-cb'=b(b'+c')-b'(b+c)\)
and use the common sum modulo 16.

For rows \((x,y,z)\), prepend a sign by replacing the
row with \((e(y-z),2x,3y+z)\). The first coordinate is odd.
For length at least two the last two coordinates are fixed
modulo four with \(y\) even and \(z\) odd. Opposite first
choices give \(v_2(\Delta x)=1\). Therefore
\((R^t\times R'^t)/2\) is \((0,1,0)^t\bmod2\), or
\((0,0,1)^t\) for a single terminal sign.

With \(D=\operatorname{diag}(1,1,3)\),
\(T_e^t D T_e=4D\), \(\det T_e=-8e\). The cofactor
matrix acting on cross products is \(-2eDT_eD^{-1}\).
After removing the two, its reduction fixes \((0,1,1)^t\).
The minor is the scalar product of the row cross product
with the transported column cross product. The residual
scalar is odd in both terminal cases, proving (1).
An independent projective derivation using the
[reverse directions](quadratic_line_radius_strip_singular_grid_backforms.md) gave the same
valuation. Direct enumeration verified 65,110 minors
at dimensions \((a,m,b)=(2,0,1),(3,0,3),(3,1,4),(4,2,4)\).

## An exact algorithm for one residue

For \(s=k-\text{lag}\), \(p=s-1\), the requested signed
output is \(T=(-1)^{k+1}w_0\bmod 9\cdot2^p\), where
\(w_0=1\bmod36\). The signed path convention is fixed
modulo four, so this retains both signs of the normalized
coefficient. For each fixed middle choose reference ends
\(X_0,Y_0\). Abbreviate \(w_{XY}=w(X,B,Y)\). By (1),
\[
   w_{XY}w_{00}=w_{X0}w_{0Y}\bmod 2^{m+4}.
\]
When \(p\ge m+4\), index the prefixes by \(w_{X0}\bmod2^{m+4}\).
For each suffix look up \(Tw_{00}/w_{0Y}\) at that modulus,
possible since every output is odd. Verify each returned pair
at the full modulus, including nine. A smaller modulus can be
used if \(p<m+4\). One more bit in the displayed factorization
can already fail at \(t=u=0\).

### Exact collision cost even for a prescribed target

Take all \(2^m\) middles. Let \(S(h,m)\) be the sum over
middles and keys of squared bucket sizes on one end of length
\(h\), keeping the opposite reference fixed. The inverse and
common multiplier on the lookup side are permutations of odd
residues. In either direction
\[
              S(h,m)=2^{h+m}+2^{2h-2}-2^{h-1}.              \tag{2}
\]
The first term counts the diagonal. For distinct words peel
off the \(t\) identical signs next to the middle. The remaining
two heads of length \(r=h-t\) differ in the sign next to the
peeled segment. Compare their two outputs by their ratio.
As the \(m+t\) intervening signs vary, two ratios differ at
valuation **exactly** \(4+j\) if the intervening strings
agree for \(j\) places starting next to the heads. This
is (1) divided by odd units, reading backwards on the
other side. The ratios thus run through a complete coset
modulo \(2^{m+t+4}\) of one residue modulo 16. Equality
of the two keys occurs for exactly \(2^t\) choices if
that residue is one, and zero otherwise.

It remains to count the ordered heads agreeing modulo 16.
Flipping the sign nearest the peeled segment translates the
output by a fixed \(\pm4\bmod16\) between its two orientations.
On the left this follows from \(2a(y-z)\) for the fixed
following row and the fixed \(a\bmod8\). On the right
the following row varies, but \(y-z\bmod4\) is fixed by
its length. A terminal flip alone gives \(2a\). Each
other single sign flip changes the output by four modulo
eight by the [singleton calculation](quadratic_line_radius_strip_singular_grid_tree.md).
For \(r\ge2\), if counts on the four possible residues
in one orientation are \(n_0,\ldots,n_3\) in steps of
four, the other orientation is a cyclic shift by one.
The ordered pair count is
\(2(n_0+n_2)(n_1+n_3)=2^{2r-3}\). At \(r=1\)
it is zero. Summing \(2^t2^{2(h-t)-3}\) through \(t=h-2\)
proves (2).

Cauchy–Schwarz bounds the total joined pairs by
\(\sqrt{S(a,m)S(b,m)}\) **for every target**. For
\(a=b=m=h\), this is less than \((5/4)2^{2h}\).
There are \(2\cdot2^{2h}\) table insertions and lookups.
A sorted join gives deterministic cost
\(2^{2k/3}\operatorname{poly}(k)\) and working space
\(2^{k/3}\operatorname{poly}(k)\), streaming the middles
and rounding lengths within one. This improves on visiting
all \(2^k\) signed paths. Even after coalescing equal
keys per middle, Cauchy–Schwarz gives at least
\((4/5)2^{2h}\) distinct middle and prefix-key pairs.
The explicit construction at the goal has \(h=55365474\).
It requires more than \(2^{110730947}\) such pairs and
a full batch of \(2^{55365474}\) suffixes. This prices
this enumeration alone. A weighted sum over all middles
could obey another identity.

### Independent checks and actual costs

The [second replay](quadratic_line_radius_strip_singular_grid_middlecheck.py) used
half-coordinates and the direct recurrence for both
directions. It verified (2) in all 132 cases, including
\((h,m)=(9,3),(3,8)\), and all 680 complete ratio
cosets. Each failed to cover both lifts one bit higher.
For a primitive multiplicative character modulo \(2^{h+4}\)
the equal multiplicities in each pair of top-bit lifts
make distinct rows orthogonal at a balanced cut. There
were 2,667 such row comparisons, with 63 failures at
one lower conductor. See the [fast transform](quadratic_line_radius_strip_singular_grid_foldphase.md)
for the resulting algorithm and the physical-sign refinement.

The [primary replay](quadratic_line_radius_strip_singular_grid_middle.py) also measured
a direct method on exactly the same labels by factoring
each \(N=2^{2k+3}-x^2\). For a split prime in
\(1,5,7,11\bmod24\) multiply its exponent plus one.
An odd valuation at any inert prime forces zero.
Otherwise half the product is the number of positive
representations \(X^2+6Y^2=N\). Indeed the reduced
classes of discriminant \(-24\) are represented by
\(X^2+6Y^2,2X^2+3Y^2\), and the second cannot represent
\(N=1\bmod3\). Every norm-\(N\) ideal is principal,
with the four coordinate sign choices giving two ideals
per positive pair. A direct square enumeration also
checked the first two heights separately.

| \(k\) | Lag | Labels | All sign paths | Joined | Pass at two | Full paths | Represented labels | Join CPU ms | Direct CPU ms |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 3 | 10 | 4,096 | 57 | 57 | 7 | 4 | .291 | .051 |
| 15 | 4 | 20 | 32,768 | 217 | 103 | 15 | 8 | 1.069 | .050 |
| 18 | 5 | 41 | 262,144 | 1,042 | 264 | 34 | 20 | 4.304 | .095 |
| 21 | 6 | 81 | 2,097,152 | 4,081 | 546 | 65 | 27 | 17.459 | .228 |
| 24 | 6 | 81 | 16,777,216 | 16,678 | 622 | 110 | 36 | 73.533 | .410 |

All 233 labels including 115 negative representatives
agreed, with 29 marks including two composites. All
596 descendant and parent bins agreed. The dyadic check
alone had 1,592 paths versus 231 with the color. The
one-bit overextension failed on 56 actual path products.
Both tables were slower than direct small-label arithmetic.
Neither small-label cost is an estimate for full-size
primality or square-mark decisions.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_middle.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_middlecheck.py
~~~

The primary run used .18 M4 CPU, .20 wall seconds and
27,312,128 bytes peak RSS. The second used .35 CPU,
.37 wall seconds and 15,908,864 bytes peak RSS.
