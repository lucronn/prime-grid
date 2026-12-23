# Reading two norm series together by carries

A shared binary recurrence produced all **48 parity readings** on four
reduced panels without forming a list of leftover squares. For the
largest panel it visited
1,648,265 paired states to replace 74,610 list entries. At prize size
this recurrence reaches \(2^{166096403}\) distinct pairs **per selected
form** before the last digit.

For the [combined norm polynomial](grid_parallel_pelldiskmiddenserectblend.md),
I also tested whether a different state basis or bit order could
compress those calculations. At the actual grid sizes a linear
representation of its coefficients needs width greater than
\(2^{39000000}\) in **every permutation** of the input bits, even
after the local square screens below. This applies to the aggregate
polynomial for any given nonempty mask. A method computing only the
final coefficient could avoid this representation.

[One-thread replay](grid_parallel_pelldiskmiddenserectcancel.py) ·
[Grid definitions](grid_parallel_pelldiskmiddenserectangle.md) ·
[Related bound on a general eta section](grid_parallel_pelldiskmiddenserectmod4.md#rank-after-arbitrary-zero-sections)

## The direct recurrence

Let K be the largest selected label. Choose an odd subset \(J_n\)
of \(\{8,16,48\}\) at every selected n. The binary series are
\[
 X(q)=\sum_{x>0,\ x\text{ odd}}q^{x^2},\qquad
 H(q)=\sum_n\sum_{b\in J_n}\sum_{1\le y\le\sqrt{(n-1)/b}}
                      q^{K-n+by^2}.
\]
The requested \([q^K]XH\) is the XOR of the ordinary marks
\(\tau(n)/2\bmod2\). Those marks can also occur at a prime times
a square. An individual proof is needed before accepting any prime.

Match the binary digits of \(K-x^2\) and \(K-n+by^2\) from low to
high. For either expression \(s+d z^2\) retain a coordinate prefix
u below \(P=2^k\) and a carry \(c=\lfloor(s+d u^2)/P\rfloor\).
Choosing the next bit e gives
\[
     w=c+de(2u+P),\qquad \text{digit}=w\bmod2,\quad
     c'=\lfloor w/2\rfloor,\qquad u'=u+eP.
\]
Reject prefixes above the coordinate cap, and require the low bit
of x to be one. When \(u'+2P\) exceeds the cap, the coordinate is
finished. Reject zero and keep just the carry. For every state pair,
take transitions with equal digits and XOR weights on identical
destination pairs. A separate bit per form permits every choice of
the sets \(J_n\) after one run. Both expressions are nonnegative and
below K, so its bit length suffices.

Each panel used \(n=1+2^{a+4i}3^{c+4j}\), \(i,j\in\{0,1\}\).
Divisor counts independently verified the final weights.

| a | c | Positive y entries across forms | Peak state pairs | Pairs visited |
|---:|---:|---:|---:|---:|
| 6 | 1 | 514 | 2,008 | 10,667 |
| 6 | 5 | 4,660 | 18,556 | 101,887 |
| 10 | 5 | 18,650 | 74,384 | 410,910 |
| 14 | 5 | 74,610 | 298,128 | 1,648,265 |

For the prize grid put \(h=166096403,\ R=2^h,\ D=2^A3^B\)
with \(A=166096406,\ B=104795165\). Then \(D>48R^2\), so all
coordinate caps exceed or equal R. After \(k=h-2\) digits every
one of the \(2^k\) prefixes of y still admits extension, including
zero. Each right side \(n-by^2=1\bmod8\) admits exactly four
square roots modulo \(2^k\). All x prefixes still admit extension.
At this step both coordinate prefixes are still present. Different
labels with the same b and prefixes have different carries since
their shifts differ by nonzero multiples of D. Thus there are
exactly \(4\cdot2^k=R\) pairs per form at this step, even if
the same output bit is used for all of them. This count is for the
implemented recurrence before optional local screening.

## Width of an arbitrary linear representation

Allow any fixed permutation of the binary digits of the index v.
The coefficient \([q^v]H\) is to be read as a row times one matrix
per digit times a column. Each matrix can depend on the bit value,
position and full selected mask. The maximum intermediate dimension
is the width. At every cut between digits, the matrix with entries
\([q^v]H\), indexed by assignments on the two sides, has rank at
most the width. Fixing some digits just restricts this matrix.

For each label and form also permit a separate modulus
\(1\le M\le2^{300000000}\), coprime to that label. Zero out any
entry of the form for which \(n-by^2\) fails the square test
modulo M. The bound concerns the coefficient function with these
zeros included.

First restrict to \(0\le v<4R^2\) by setting high bits to zero.
All labels smaller than K have shift at least D, so this keeps
only K. Select any \(b\in J_K\) and put \(\ell=v_2(b)\).
Fix the low \(\ell+3\) bits to those of b. The signature selects
exactly the odd y for this b. The three signatures are distinguished
by valuation three or four and odd part one or three modulo eight.
The nonzero positions are consequently precisely
\[
                   v=b y^2<4R^2,\qquad y>0\text{ odd},
\]
with the optional square test. All have \(y<R\).

In the interval \(R/8<y<R/4\) there are \(R/16\) odd y.
After the square test more than \(2^{150905879}\) still occur.
Indeed apply the [Fourier count](grid_parallel_pelldiskmiddenserectblend.md#how-many-terms-pass-local-square-tests)
on the \(R/16\) consecutive parameters in \(y=2t+1\).
At odd primes this is an invertible change of variable, preserving
the local density and Fourier bound. The lower bound on the base-two
log of the main term drops by four to 150,905,880. The error remains
below \(2^{150172260}\).

### Low bits first or high bits first

Split at modulus \(L=2^{\ell-1}R\). The indicated y give distinct
low indices \(v\bmod L\). Otherwise \(y^2=z^2\bmod R/2\) would
give \(y=\pm z\bmod R/4\), impossible there for distinct y and z.
They also give distinct high indices \(\lfloor v/L\rfloor\), each
containing only one hit from the entire restricted form. Indeed
consecutive odd coordinates at and above the first indicated y have
square gaps at least \(R/2\), including the gap to the preceding
odd coordinate. Multiplying by b gives gaps at least L.
This yields an identity submatrix up to permutation, also for the
reverse bit order. The width is at least \(2^{166096399}\)
without screens and greater than \(2^{150905879}\) with them.

### Any order

Of the \(h-3\) positions from bit \(\ell+3\) through
\(\ell+h-1\), stop when precisely half have been read. Any fixed
assignment on one side permits at most
\[
             U=4\cdot2^{(h-3)/2}=2^{83048202}
\]
nonzero entries on the other. In fact the indicated bits, together
with the fixed low signature, identify \(y^2\bmod R\) after removal
of \(2^\ell\) and inversion of the odd factor. Each completion has
at most four odd roots below R. This bounds both row and column
degrees.

Two distinct rows have at most \(V=2^{16937741}\) common nonzero
columns, and likewise with rows and columns exchanged. A common
column gives \(b(y^2-z^2)\) equal to the fixed nonzero difference
of row values. The ordered coordinates are determined by factoring
\((y-z)(y+z)\), so the count is bounded by \(\tau(m)\) for some
\(m<2^{2h+2}\), or zero. For primes through \(2^{20}\) use
\(e+1\le16\cdot2^{e/20}\), verified through 29 and then by the
ratio of successive terms. For larger primes use \(e+1\le p^{e/20}\).
Thus \(V\) follows from
\(\tau(m)\le16^{82025}m^{1/20}\).

Suppose the cut rank is at most r. There are at most r rows of
degree greater than \(rV\), since among any \(r+1\) such rows each
would have a private column. The same holds for columns. Removing
all these rows and columns costs at most \(2rU\) nonzeros.
The remaining matrix has at most r basis rows, each with at most
\(rV\) entries. Their union covers every active column. Each column
also has at most \(rV\) entries. Therefore the original number of
nonzeros obeys
\[
                           m_0\le 2rU+r^3 V^2.
\]
With \(r=2^{39000000}\) the right side is below \(2^{150875483}\),
contradicting the screened count. Without screens even
\(r=2^{44070000}\) gives less than \(R/16\).

## Reduced rank experiment

For the two labels 193 and 3,073, the replay computed all 4,096
ranks obtained by splitting the 12 index bits into two sets. For
each set S the minimum peak along paths reaching it is the larger
of its rank and the minimum peak among immediate predecessors.
This covers all \(12!\) bit orders. Rank factorizations of successive
cuts attain the resulting peak by keeping a basis of the possible
suffix functions at each step. Independent direct checks verified
18 identity submatrices for smaller R.

| Forms at both labels | Support size | Width in ordinary order | Minimum width |
|---|---:|---:|---:|
| 16 | 16 | 6 | 6 |
| 8 | 21 | 8 | 7 |
| 48 | 8 | 6 | 4 |
| All three | 45 | 12 | 10 |

The rank argument addresses a reusable representation of H,
including representations followed by contraction with X. It leaves
open a computation that uses the two series jointly from the start
and never represents the coefficients of H separately.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectcancel.py
~~~

