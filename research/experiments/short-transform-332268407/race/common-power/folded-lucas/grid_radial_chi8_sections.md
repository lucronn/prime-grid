# A finite rank bound at a radial coefficient split

On the [revised radial grid](grid_radial_theta.md) use the verified
512-bit field prime r from [record 23](grid_radial_eisenstein.md).
Write \(\chi_8(d)=(2/d)\) for odd d and zero for even d. For
\[
              A(n)=\sum_{d\mid n}\chi_8(d)d\bmod r
\]
a linear coefficient extractor handling **all compatible starts** at
one screened address needs dimension **greater than \(2^{135306}\)**
across a middle digit split. This holds for binary digits and digits
in radix r, at the actual prize height. It also holds for the exact
zero indicator of A.

Specifically, fix the step q, row, surviving scale a, walk moves,
and the two extra draws of that row. Vary its walk coordinate only
by amounts preserving the small-prime screen. For a cut R coprime to
the auxiliary H below, put
\[
             n=Ru+v,\quad 0\le v<R,\quad
             2^{112000000}\le R\le2^{218000000}.
\]
Any matrix on prefix u and suffix v agreeing with A at those
positions has the stated rank over \(\mathbf F_r\). Examples are
\(R=2^{166096405}\) and \(R=r^{325000}\). Its columns are the
sections \((A(Ru+v))_u\). A sum of products of prefix and suffix
functions needs at least this many terms. The same bound applies to
a digit-by-digit linear calculation whose intermediate coordinates
across the cut give such a factorization. It permits algorithms that
specialize to the saved draw or combine digits in a different order.

The proof uses composite inputs, including deliberate false zero
signals. It concerns exact coefficient or zero extraction. An
algorithm allowed to ignore composite zeros when searching for primes
has a weaker requirement. The [earlier unbounded argument](grid_radial_eisenstein.md)
addressed fixed state counts as height grows. The finite construction
below uses the actual field and one screen-preserving interval.
[Replay](grid_radial_chi8_sections.py)

## Available interval

Let \(D_0\) be the odd primorial through 65,536 and P the odd
primorial through 262,144. In the [walk](grid_radial_walk_budget.md)
the row coordinate ranges over \(M>2^{221245904}\) consecutive
integers. Incrementing it by \(4P/D_0\) increases k by \(4P\).
Thus the correction
\[
 t_a=[(U-ak)D_a^{-1}]_{4a},\qquad
 n=1+2q(ak+D_a t_a+4a^2 Pz)
\]
keeps \(t_a\) fixed. The new progression step is
\(Q=8qaP\). Each label is \(5\bmod8,\ 1\bmod q\), below
\(2^{332192854}\) and coprime to Q. Coprimality follows from survival
and the fact that every prime in a divides the screen primorial.

Use the coordinate class through the chosen screened position.
Since \(P<2^{377192}\), \(Q>2^{110852885}\), even after discarding
the two partially covered endpoint steps the span exceeds
\(2^{330000001}\). We may therefore use every integer in a fixed
class \(c\bmod Q\) throughout a consecutive interval of that length.
The walk shifts permute the start coordinate for the chosen row.

## Making all off-diagonal entries vanish

Take \(p=524287\), prime above the screen limit. The replay certifies
256 distinct primes \(h=1+kr\) for \(k=4\bmod8\). They are all
\(5\bmod8\) and exceed \(2^{512}\). It checks
\[
 2^{h-1}=1\bmod h,\qquad \gcd(2^k-1,h)=1,\qquad h<(r+1)^2 .
\]
At each prime divisor the order of 2 is then divisible by r, proving
primality. The last k is 349,740 and the k values sum to 41,301,928.
Let H be the product of the 256 primes. It has 135,307 bits and
\((4/5)H>2^{135306}+1\). For each h the local factors are
\(A(h)=1-h=0\) and \(A(h^2)=1-h+h^2=1\) in the chosen field.

Put \(J=QH,\ D=QpH^3<2^{111636055}\). Choose a baseline \(b\) in
the first \(Z=2^{330000000}\) integers of the interval, satisfying
\[
          b=c\bmod Q,\quad b=0\bmod p,\quad b=H^2\bmod H^3 .
\]
The moduli are coprime, giving \(K\ge Z/(2D)>2^{218000000}\)
baselines. Write \(b=Ru_0+v_0\). For \(0\le i<H\) take
\[
     u_i'=u_0+iJ,\qquad e_i=[-RiJ]_D,\qquad v_i'=v_0+e_i .
\]
Require \(v_0<R-D\), so all suffixes fit. The excluded fraction is
at most \((Z/R+2)/K<2^{-465}\) since each excluded interval has
length D and contains at most one baseline. Distinct i give distinct
suffixes since \(D/J=pH^2\) and R is coprime to H.

Every \(n_{ij}=Ru_i'+v_j'\) stays in the progression. The increments
are multiples of Q below \(RD+D<Z\). On the diagonal
\(n_{ii}=b\bmod D\). For \(i\ne j\) some \(h\mid H\) does not divide
\(i-j\). Then
\[
          n_{ij}=b+R(i-j)J\bmod D
\]
has exactly one factor of h. Multiplicativity gives \(A(n_{ij})=0\).

## Keeping most diagonal entries nonzero

For each fixed i the diagonal is \(H^2 w_i\), where
\(w_i=1\bmod H\) and \(w_i\) is divisible by p and exceeds p.
This uses \(n_{ii}>2^{332192810}\) and the size of H. Thus
\(A(n_{ii})=A(w_i)\). Also \(w_i=1\bmod r\) and \(w_i\) is odd.
As b moves by D, \(w_i\) moves by \(QpH\).

The [field factorization](grid_radial_eisenstein.md) gives
\(r-1=2st\) with s,t primes exceeding every possible prime-power
exponent plus one. If \(A(w_i)=0\), some prime \(\ell\mid w_i\)
has \(\chi_8(\ell)\ell=-1\bmod r\). Indeed the local geometric
sum can vanish only at a nontrivial root of unity of order dividing
both \(r-1\) and the local exponent plus one. Thus \(\ell\) and
\(w_i/\ell\) are both \(1\bmod r\) or both \(-1\bmod r\).
The smaller is a nontrivial odd divisor \(d=2jr\pm1\), bounded by
\(Y=2^{166096427}\).

Because \(w_i\) is coprime to QH, \(\gcd(d,QpH)\le p\).
Among the K baselines the fraction with \(d\mid w_i\) is at most
\(p/d+1/K\). Summing over the two signs and using at most Y
possible divisors gives
\[
       \Pr_b[A(w_i)=0]\le
       \frac{p(1+\log Y)}{r-1}+\frac{Y}{K}<2^{-464}.
\]
This count uses every baseline, defining the diagonal arithmetically
as \(b+RiJ+e_i\) even when the suffix would overflow. Charge the
discarded baselines separately. Averaging over i and b leaves one
valid baseline with more than \(4H/5\) nonzero entries on the
diagonal. Keeping those rows and columns gives the rank bound.
For the zero flag the submatrix is the all-ones matrix minus the
identity, losing at most one in rank.

## Grouped labels and scaled indices

For the [grouped labels](grid_radial_chi8.md) take P through
\(2^{20}\), \(p=1048583\) and \(2^{113000000}\le R\le2^{217000000}\).
Fix the row, scale, moves and additional draws as before. Increasing k
by \(4P\) leaves the group choice and its correction fixed and advances
n by \(Q=8qaP\). With the recorded q, the available span has lower
exponent 330587860. Now \(D<2^{112769792}\) and
\(K>2^{217230207}\). The suffix overflow fraction stays below
\(2^{-465}\), and the bound on a bad diagonal is below \(2^{-463}\).
These estimates give the same strict rank bound for this family.

The scaled index is \(m=bn\) with b fixed at this address, \(b<2^{90}\).
The coefficient at m equals A(n) times a fixed nonzero field element.
If an extractor at m has rank d across the cut, partition the suffixes
of \(n=Ru+v\) by \(c=\lfloor bv/R\rfloor\). For fixed c, the prefix
and suffix of m are \(bu+c\) and \(bv\bmod R\). Restricting columns
to that carry uses at most d terms. Summing over the b possible carries
costs at most bd, so \(d>2^{135216}\) for both the scaled coefficient
and its exact zero flag. This argument concerns a single fixed scale
over the compatible starts. It also permits a method that tolerates
errors on the constructed composites.

## Small checks

The replay independently enumerates all positive divisors of each
reduced label and compares FLINT matrix ranks with the surviving
diagonal count. Each off-diagonal entry was zero. The smaller fields
serve to check the construction and need not have the large field's
bound on accidental diagonal zeros.

| r | H | Rows | Binary cut rank | Radix r cut rank |
|---:|---:|---:|---:|---:|
| 7 | 29 | 29 | 20 | 21 |
| 13 | 53 | 53 | 41 | 46 |
| 7 | \(29\cdot197\) | 8 sampled | 4 | 6 |

The field validation, 256 certificates, integer bounds and small
checks took about 0.43 CPU seconds on one thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_radial_chi8_sections.py
~~~
