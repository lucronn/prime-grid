# One geometric factor for 16,350 translated rows

At 8,371,200 positions, each group can use 64 independent starts,
16,350 equally spaced copies of each start and four columns. With
exact answers to the [pilot and 22-bit position query](grid_order_new_theta36_axisrounds.md),
the lower bound for certifying a prime is **50.0508%**. Keeping the
original 256 rows per group instead takes 32 starts and eight copies
for **50.1812%**.

One edit to a difference table can update a suffix of translated
rows. The reduced four-column reader used **1,358,592 edits** for
both rounds. Depositing each translated row separately on that same
layout would take 7,404,326,400 deposits. Each edit writes two cells,
and a lookup now computes a prefix XOR. A second reader uses one
integer square root to cover the full set of translations at each
smaller coordinate, with constant storage in large integers. Both
readers still have square-root loops at prize size.
[Reproduction script](grid_order_new_theta36_axispanel.py)

| Independent starts m per group | Translates t | Columns w | Within-column pair bound | Across-column pair bound | Success above |
|---:|---:|---:|---:|---:|---:|
| 32 | 8 | 16,350 | 0.000000297 | 0.001181512 | 50.1812% |
| 32 | 1,635 | 80 | 0.000069260 | 0.001166815 | 50.0147% |
| 48 | 10,900 | 8 | 0.000307979 | 0.000459505 | 50.0944% |
| 64 | 16,350 | 4 | 0.000346487 | 0.000221548 | 50.0508% |

## Exact shape of the mask

Use the [certified product q](grid_radial_seed.md#distribution-of-the-product),
\(N=332192810,\ X=2^N,\ W=9699690,\ S=4Wq,\ r=1+S/2\) and
\(K=\lceil X/S\rceil>2^{221243920}\). Set
\[
 Y=2^{25},\quad L=\prod_{19<p\le Y}p,\quad Q=S/24,\quad \ell=QL .
\]
Draw B uniformly from the multiples of \(tL\) in
\([2K+(t-1)L,3K)\). In each of two independent groups given B and q,
draw m starts \(A_h\) independently and uniformly in \([K,2K)\)
subject to \(\gcd(r+SA_h,L)=1\). Give each start 512 attempts, then
abort on exhaustion. For \(0\le h<m,\ 0\le v<t,\ 0\le j<w\) use
\[
 n_{hvj}=r+S(A_h+vL+jB),\qquad
 k_{hvj}=(n_{hvj}-13)/24=c_h+v\ell+jd,\quad d=QB.
\]
Here \(c_h=(r+SA_h-13)/24\). Every label clears the full wheel,
and \(c_h+(t-1)\ell<d\). The slot number is \((ht+v)w+j\).
There are \(mtw=4185600\) slots per group, counting repeated labels
with their own tags. Every label is 13 modulo 24 and lies between X
and \(2^{27}X<q^3\).

Write \(C=\max_h c_h,\ T=C+(t-1)\ell+(w-1)d\).
For the [binary mark](grid_order_new_theta36_line.md#which-coefficient-to-read)
\(P(z)=\prod_{i\ge1}(1-z^i)^{13}\) and original register element u,
the group word equals
\[
 [z^T]\,\frac{P(z)}{1+u^{-1}z^d}
 \left(\sum_{h=0}^{m-1} u^{htw+w-1} z^{C-c_h}\right)
 \left(\sum_{v=0}^{t-1} u^{vw} z^{(t-1-v)\ell}\right).
\]
Expanding the denominator at each translated start includes exactly
w addresses. Use unit weights for the first group's parity. Select
that group when odd and the second when even. Decode the selected
word by the [two register tables](grid_order_new_theta36_axisrounds.md#one-pilot-bit-and-a-position-word)
and submit at most one label to the [order proof](grid_radial_order_tree.md#certificate)
with an independent uniform base.

## Probability with dependent translations

Use \(C_y=\prod_{p\le y}p/(p-1)\). Directed integer products give
\(30.86403440541138<C_Y<30.86403440541139\). GMP gives 48,402,897
bits for L. The acceptance probability H is within \(2^{-1000}\)
of \(C_{19}/C_Y\) by complete periods. Write \(H_-,H_+\) for
the resulting endpoints. The [unscreened single-position bounds](grid_order_new_theta36_circle.md#the-moment-bound-with-a-common-stride)
\(a_-,a_+\) apply at every fixed B and offset because varying the
start traverses K consecutive integers and all labels lie in the same
size range. A prime implies acceptance. Thus for J the number of
primes among the \(tw\) slots of one start, uniformly in B,
\[
 l=tw a_-/H_+\le E(J\mid B)\le h_*=tw a_+/H_-.
\]

For \(E[J(J-1)]\), use two bounds averaged over B.

* For different columns, partition the possible values of
  \(B/(tL)\) into \(2^{44}\) balanced consecutive bins as in the
  [original row calculation](grid_order_new_theta36_axisrounds.md#bounds-for-the-screened-rows).
  The address variable of the earlier column spans at most
  \(K(1+2^{-18})\) consecutive values in each bin. The first prime
  has unscreened density at most \(a_+\) on that interval. With this
  variable fixed the second label has step \(StL|j-j'|\).
  Its prime support is contained in the primes through Y and those
  of q. Each bin has at least \(2^b\) points for
  \(b=221243920-48402897-\operatorname{bits}(t)-46\).
  Brun–Titchmarsh and the one acceptance condition give the bound
  \[
   D_1=t^2w(w-1)(1+2^{-18})\frac{a_+}{H_-}
                    \frac{2C_Y(1+2^{-492})}{b\log 2}.
  \]
* Within one column the difference is the fixed \(S(v-v')L\).
  Apply the [fixed-gap Selberg square](grid_order_new_theta36_stride.md#a-prime-pair-bound-for-fixed-stride)
  to K consecutive choices of the start, with \(z=2^{110620000}\).
  Its extra gap product is exactly \(C_Y/C_{19}\) since
  \(0<|v-v'|<Y\) and the wheel already contains those primes. This
  gives
  \[
   D_0=\frac{wt(t-1)}{H_-}
      \left[\frac{2C_{19}C_Y(1+2^{-492})^2}{(\log z)^2}
                 +\frac{z^2(1+\log z)^2}{K}\right].
  \]

Given B the independent units are the m starts. Each has
\(\Pr(J=1\mid B)\ge E[J-J(J-1)\mid B]\), with all other starts
empty with probability at least \((1-h_*)^{m-1}\). Average the
singleton probability over B to get
\(s=m(l-D_0-D_1)(1-h_*)^{m-1}\) as a lower bound for a singleton
in a group. First-group parity of primes is even with probability
at least \(e=(1+(1-2h_*)^m)/2\) at every B. The lower bound is
\(s(1+e)\) less the [same composite-mark loss](grid_order_new_theta36_axisrounds.md#bounds-for-the-screened-rows)
with the new Y and H, \(2^{-40}\) for q and the witness, and
\(2^{-120}\) for exhausted starts. This calculation never assumes
independence within a panel.

## Three edits cover a translated run

For the positive-coordinate representation let \(a=(x^2-1)/24\)
and \(b=(y^2-1)/2\), with x coprime to six and y odd. Sweep x
downward. Enter each b once as \(a+b\le T\) first holds. At anchor h
let \(\epsilon=[c_h<b\bmod d]\) and
\[
 k=c_h-(b\bmod d)+\epsilon d
       =s+\ell(pt+f),\qquad 0\le s<\ell,\qquad 0\le f<t.
\]
The translated partner keys are \(k+v\ell\bmod d\). At fixed low
residue s these occupy a suffix of block p from f onward and a
prefix of the next block before f. Since \(t\ell\mid d\), a wrap
to zero can occur only at the block boundary. The contribution of
the carry \(\epsilon\) then drops by one.

Divide the stored tag at within-block position i by \(u^{iw}\).
The suffix now has constant weight
\(u^E,\ E=(ht-f)w+\lfloor b/d\rfloor+\epsilon\), and the prefix
has weight \(u^{E+tw-\mathrm{wrap}}\). A suffix costs one toggle at
its start. A nonempty prefix costs two, at zero and f. At \(a\bmod d\)
take the prefix XOR within the block and multiply the result by
\(u^{iw+\lfloor a/d\rfloor}\). For matching pairs this reconstructs
the exact slot weight. The tests multiply in the two register fields
by adding exponents for nonzero elements.

The reader maintains an XOR per chunk of 128 entries as well as the
differences. Each lookup reads the completed chunk sums and the
partial chunk. Storage still scales with d. In the four-column
layout \(T<X/2\), while the original 256-row layout has
\(T>16349X/12\). This cuts both coordinate loop lengths by more
than 52 times at full size. Counting the two cell updates per edit,
the new sweep needs fewer than one thirty-fourth as many deposit
cell updates as the old 256-row sweep. Lookup costs differ.

## One root per smaller coordinate

There is also a table-free path for the prize-size parameters.
For one anchor and column let \(C'=c_h+jd,\ D=(t-1)\ell\).
The [q size bound](grid_radial_order_tree.md#certificate) gives
\(D<2^{159351796}\) and \(C'>X/32\), so \(3D^2<C'\).
To count \(a+b=C'+v\ell\) put \(E=C'+D\).

* For \(a\le b\), enumerate the allowed x with \(2a\le E\).
  Choose only the largest odd y satisfying \(y^2\le2(E-a)+1\).
  Any valid b is at least \(C'/2\). Its successor increases b by
  \(2y+2>D\), so the chosen y is the sole possibility.
* For \(b<a\), enumerate odd y with \(2b<E\). Choose only the
  largest x coprime to six satisfying \(x^2\le24(E-b)+1\).
  Any valid a is at least \(C'/2\). Its successor increases a by
  at least \((x+1)/6>\sqrt{C'/3}>D\).

Check the ordering and require \(a+b-C'\) nonnegative and divisible
by \(\ell\). The quotient gives v directly. XOR the slot tag at
each hit. This costs \(O(mw\sqrt{wX})\) integer operations for the
group, counting each square root as one operation. Even a single
column starts above \(X/32\), so the smaller-x loop alone still
exceeds \(2^{166096402}\) steps.

## Checks

At \(W=6,\ q=257,\ K=22,\ L=5\), 128 reduced draws checked 256
group words and all pilot bits against dense Euler products and
direct prime-times-square counts. The 51 proposed labels passed
the base-two order certificate and FLINT.

The one-root route was checked separately on all 65,400 labels at
\(c=22906492246,\ \ell=5,\ d=45813108750\) with 16,350 translates
and four columns. The run found 71,264 representations and 9,266
marked slots in 0.500 CPU seconds. Independent divisor counts agreed
at every position, giving word 0x2c29f4.

The full-count control used \(W=6,\ q=1,\ X=2^{26},\ L=5\),
\(d=6540000\) and 128 disjoint panels split into two groups. Use
32 consecutive panels per legal residue modulo five and shuffle
their order. This tests distinct labels with small integers. The
[independent prefix table](grid_order_new_theta36_axisjoin.md#a-single-progression-for-all-starts)
gave 869,264 and 869,582 marks and words 0x17916b and 0x12fd64.
The even pilot selected group two and decoded slot 3,999,949.
FLINT confirmed **277,359,421**. With so many marks this was an
incidental hit outside the singleton guarantee.

One Python run including the final FLINT check took 0.373 CPU seconds.
Direct FLINT testing found 418,307,293 on attempt 15 in about 2 µs
as the median of 101 runs. The independent verification ran separately.
The 5,450-fold reduction in the number of deposit events compares
two ways to process this same four-column layout.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axispanel.py
~~~
