# A small auxiliary sphere at a prescribed first coordinate

## Protocol · 2026-12-18

Try the reduced five-coordinate Gram calculation proposed
by prime-researcher from the [fraction](quadratic_fraction.md).
Instead of the narrow random first coordinate take
\(A=(m/2^j)X-1\) with \(m\) odd and
\(3/4\le m/2^j\le7/8\). Adjust the spacing origin
to \(Z_0=(A+1)/(2\sqrt2 R)\) and keep its old width,
wheel and full second-coordinate draw. Check endpoint
size, pairwise coprimality and which proofs and supply
bounds survive. The \(3/4\) choice already fails at
313. Search by increasing \(j\le12\), then \(m\),
using only small residues and a segmented prime scan
through \(2^{25}\). Record the simplest passing value.
Use one residue vector per segment shared across all
multipliers. Cross-check any reported factor and the
prime count. No target-size powers or products.

For \(T=2\sqrt X,\ S=T/2,\ W=4(A+1)/T\), form
the two orthogonal columns of the rank-eight lattice
and the two rows \(P,Q\) of the resulting quaternion
matrix. Test the dual row \(D=(\lambda P-Q)/S\),
the Gram conditions on the two trace-free Hermitian
matrices from \(P^*P,D^*D\), the nearest residue
rule and the converse. Check the predicted count
of \(8\sigma(A)\) accepted five-vectors before
the determinant. For \(T=8,16,32,64\) and all
eligible \(A<T^2/4,\ A=-1\bmod 2T\), enumerate
the first five-vectors by Jacobi shells. Reconstruct
every passing point and the complete signed
determinant distribution with the correct weights.
Use direct four squares as an independent control,
including the other sign, noncoprime labels and
all repeated vectors. Count all rejected inputs.
Check the reduced auxiliary sphere and its coset
at every accepted point. For target parameters
count admissible small directions without enumerating
products at full size. Compare the cost of acquiring
the remaining four-dimensional shells and evaluating
the determinant with the fixed selection allowance.
Include a local control on omission of the unit
orientation at odd primes. No predictive holdouts.

## An explicit first coordinate

The simplest passing dyadic in the declared interval
has \(j=8,\ m=195\), giving
\[
        A=195\cdot2^{166096414}-1,\qquad
        Z_0=\frac{195X}{512\sqrt2 R}.
\]
The [segmented replay](quadratic_small_gram.py) put
every ratio over \(2^{12}\), from 3,072 to 3,584
in the numerator. At each odd prime \(p\le B=2^{25}\)
mark the progression of numerators congruent to
\(((p+1)/2)^{166096422-12}\bmod p\). All products
fit below \(2^{50}\). Among 513 values, 476 were
excluded with an individually rechecked divisor
and 37 passed. The next two reduced ratios are
\(397/512\) and \(797/1024\). The original \(3/4\)
endpoint minus one fails since \(2^{166096420}=209\bmod313\).
The 2,063,688 odd-prime count agrees with the
[quotient sieve](quadratic_spectrum.md).

As before, draw \(Z=hL_{\rm wheel}\beta\) in
\([Z_0,Z_0+X2^{-55})\) and require \((A,\beta)=1\).
There are over \(2^{86502890}\) accepted choices by
the [interval and gcd estimates](quadratic_neighbors.md).
Expected attempts are below 1.25. With 128 draws
of at most 256 binary proposals each the failure
probability is below \(2^{-240}\). Use integer square
comparisons for the endpoints. With \(a=m/2^j\)
and \(r_0=a/(2R)\), the rational checks give
\[
 (a-2^{-100})^2-(r_0+3/2^{56})^2(2R-1)^2>2^{-27},
 \qquad r_0(2R+1)>a .
\]
Thus the \(R=13332059\) distinct positive odd slopes
are again exactly the desired size and the next
one gives negative norm. The [original proof](quadratic_single.md)
and pairwise coprimality use only the wheel, gcd,
residues and size. The [one-bit bound](quadratic_fold_sieve.md)
also transfers. It uses \(A<X,\ (A,hL_{\rm wheel})=1\),
the lower norm bound, the length and step of the
second interval, and \(X/(hL_{\rm wheel})<2^{56}V\)
for the count \(V\) of integers in it. All hold
after translating that interval. The new first
coordinate is fixed, so the original average over
first coordinates is unavailable.

## A pair of integral frames

Use \(T=2\sqrt X,\ S=T/2,\ W=4(A+1)/T,\ b=(T-W)/4\).
For an integer four-square vector \(\lambda\) take
the [two orthogonal columns](quadratic_fraction.md)
\((p,q)^t,(p',q')^t\) in smaller-first-norm order.
Use uppercase \(P=(p,p'),Q=(q,q')\) for the rows.
Then
\[
 PP^*=QQ^*=T,\quad PQ^*=0,\quad P^*P+Q^*Q=TI .
\]
There are eight choices of unit for each column.
The row \(D=(\lambda P-Q)/S\) is integral,
\(D=Q\bmod2\), and
\[
        DD^*=W,\qquad DQ^*=-2,\qquad DP^*=2\lambda .
\]

For a five-vector \(V=(v,r)\), with \(r\) a
quaternion, write
\(H(V)=\left(\begin{smallmatrix}v&r\\\bar r&-v\end{smallmatrix}\right)\).
Then \(H(V)^2=|V|^2 I\). Define
\[
 P^*P=SI+H(V),\qquad D^*D=(W/2)I+H(Y).
\]
In particular \(V=(Np-S,\bar p p')\), with odd
negative first coordinate. By squaring the two
matrices, \(|V|=S,\ |Y|=W/2\). The real trace of
their product is \(N(DP^*)=TW-4\), hence
\(V\cdot Y=TW/4-2\). Since \(D=Q\bmod2\) and
\(Q^*Q=SI-H(V)\), \(Z=(Y-V)/2\) is integral and
\[
     |Z|^2=b^2+1,\qquad V\cdot Z=-Sb-1.
\]
The first entry \(Z_0\) here means a vector component.
It is odd because \(Nd=Nq\bmod4\) for the first
entries of \(D,Q\), \(W\) is divisible by eight
and \(Np\) is odd. Multiplying
\(D^*D-P^*P=2(H(Z)-bI)\) on the left by \(Q\)
gives \(D=-Q(H(Z)-bI)\). Modulo two, \(D=Q\) and
\(q'\) is invertible, forcing all four remaining
components of \(Z\) even. Finally
\[
             |Z+(b/S)V|^2=1-2b/S=W/T<1 .
\]
Each component is therefore the unique nearest
integer of its required parity, if one exists.
In the toy boundary case \(W=T\) the equations
instead force \(Z=(1,0,0,0,0),\ v=-1\).

### Converse and normalization

For each integral \(|V|=S,\ -S<v<0\) odd,
\(Nr=(S+v)(S-v)\). These two norms are odd and
coprime, so \(\bar p p'=r,\ \bar q q'=-r\) have
eight solutions each at the specified complementary
norms. The columns have squared norm \(T\) and
zero inner product, giving the required row identities.
If \(Z\) passes, set
\[
             D=-Q(H(Z)-bI),\qquad \lambda=DP^*/2 .
\]
Use \(QH(Z)Q^*=-2V\cdot Z=2Sb+2\), obtained by
the real trace. Then \(DQ^*=-2,\ DD^*=T-4b=W\)
and \(D=Q\bmod2\). Thus \(\lambda\) is integral
and \(4N\lambda=TW-4\). Multiplying
\(P^*P+Q^*Q=TI\) by \(D\) gives \(\lambda P=Q+SD\),
the original fraction condition. This proves
the inverse in both directions.

Each \(V\) has 64 row choices. Each \(\lambda\) has
64 column choices. Hence exactly **\(8\sigma(A)\)**
five-vectors pass before testing the determinant,
from \(T^3/2\) possible initial vectors by the
same odd divisor convolution as the fraction.

## A sphere and one four-dimensional coset per direction

Put \(g=(S,b),\ M_1=S/g,\ c=b/g\) and
\(L=M_1Z+cV\). For the chosen fixed coordinate,
\[
 M_1=512,\quad c=61,\quad |L|^2=M_1(M_1-2c)
          =2mM_1=199680,\quad V\cdot L=-M_1.
\]
The parity condition on \(Z\) is equivalent to
\(L=cV+M_1e_0\bmod 2M_1\), where \(e_0\) is the
first coordinate vector. Given \(V\), its only
possible \(L\) is the centered residue since
\(|L|<M_1\). In the other direction for each fixed
\(L\) with odd first component put \(U=2mV+L\).
The exact conditions become
\[
 \begin{split}
  U\cdot L&=0,\qquad |U|^2=2mM_1 A,\\
  U&=2m c^{-1}(L-M_1e_0)+L\pmod{4mM_1}.
 \end{split}
\]
The inverse \(V=(U-L)/(2m)\) is integral and
satisfies the required norm, dot product and
congruence by expansion. This leaves a rank-four
lattice coset at a prescribed squared length. The
ordering can be enforced on \(v\) or on \(L_0\)
using the swap below.

### Unit orbits and the extra symmetry

Independent right units on the columns send
\(r\) to \(\bar\epsilon r\epsilon'\) and do the
same on the last four coordinates of \(L\). For
a quaternion of norm seven modulo eight this gives
32 different vectors. Its four nonzero entries are
three odds and one twice odd. Conjugating a coordinate
axis by an odd-norm quaternion cannot give another
axis, since the off-diagonal rotation numerators are
even. Conjugating it to itself or its negative would
require at most two nonzero entries. Thus the
stabilizer is the two simultaneous central signs.
The sign product of all four entries is unchanged
by either unit. The same 32-element count applies
to the independent left units acting on \(\lambda\).

Let \(a=(1+j)/\sqrt2,\ f=ia\), where \(i,j,k\)
are now Hamilton units. Apply
\[
               P\mapsto aPa,\quad Q\mapsto fQa,\quad
               D\mapsto fDa .
\]
These are integral signed permutations on each
entry. On the original vector the map is
\(\lambda\mapsto f\lambda\bar a=(-d_0,a_0,b_0,c_0)\)
for \(\lambda=(a_0,b_0,c_0,d_0)\). It preserves
the signed determinant. On \(r\) and the quaternion
part of \(L\) the map is conjugation by \(\bar a\),
a quarter-turn reversing the sign product. Its
square is covered by the unit action. This doubles
the orbit to 64. Interchanging columns negates the
first component and conjugates the last four.
One may take \(L_0>0\) instead of \(v<0\), since
neither can vanish, and still select the sign
product using the quarter-turn. This removes the
half-space restriction on the remaining coset.

For a reconstructed \(\lambda\) write the first
and third pure coordinates of \(\lambda j\bar\lambda\)
as \(2I,2K\). Both \(I,K\) are odd. Independent
left units realize all sign choices of these two
components, and the right units send \(j\) to
\(\pm j\). Thus the four formal signed values
\(\pm(I+K),\pm(I-K)\) occur equally over all row
choices. In the original count each nonzero eligible
signed value in a 64-orbit contributes 16 before
the four-square normalization, hence **one**
after it. Only one of the two magnitudes can be
zero modulo four. The finite checks keep the
multiplicities also for collisions at zero.

### Counting the auxiliary directions

For positive odd \(l_0\le445\) the remaining norm
\(199680-l_0^2\) is seven modulo eight. Jacobi's
formula and the symmetries give
\[
 \sum_{l_0>0\ {\rm odd},\ l_0^2<199680}
                  \sigma(199680-l_0^2)/8
       =\mathbf{4423680}.
\]
There are 566,231,040 signed vectors before taking
the symmetries. This is a count of directions to
check, independent of the occupancy at the exact
target norm. The sum before division is 35,389,440.
The prime-researcher check gives the same count
from 14 terms at 780, multiplied by \(8^4\).
For \(4\mid n\), count five-square vectors at
\(4n\) with exactly four odd entries. Choosing a
distinguished odd entry counts them four times,
giving \(5\cdot2\cdot8\sum_{s>0\ {\rm odd}}\sigma(4n-s^2)\)
before dividing by four. Choosing the even entry
\(2t\) instead gives \(5\sum_t(r_4(4h)-r_4(h))\),
\(h=n-t^2>0\). The difference is \(16\sigma(h)\)
for \(h\) odd and zero otherwise. Equating counts
proves the factor eight at each quadrupling.

### Why the label is still costly

For any odd \(p\ge7\) avoiding \(A\), a norm-one
quaternion acting on the left of \(Q,D,\lambda\)
preserves \(V,Y,L,U\) locally. It acts transitively
on norm-\(A\) quaternions by the multiplier
\(\lambda'\bar\lambda/A\). Nonzero \(x,y\) with
\(x^2+y^2=A\bmod p\) exist by the binary norm
count. The points \((x,0,y,0)\) and \((x,y,0,0)\)
have determinants zero and \(xy\) respectively.
Local frame equations alone cannot settle the odd
label. Integral factor recovery fixes more data.

There is also no rational simultaneous isometry
up to scale between the ordinary four-square form
and this hyperplane metric. Its determinant square
class is \(199680\), by adjoining the perpendicular
vector \(L\). More strongly, a rational self-adjoint
operator with square \(2I\), as for the quadratic
observable \(2D(\lambda)\) relative to the ordinary
norm, is impossible on the hyperplane. Such an
operator makes the rational four-space a two-space
over \(\mathbb Q(\sqrt2)\) with metric the trace
of a symmetric bilinear form over that field.
Indeed define the field-valued pairing by trace
duality against all field scalars, using self-adjointness
to move a scalar between arguments. Its rational
determinant modulo squares is the norm of the field
determinant, since the trace discriminant occurs
twice. Inert primes would have even valuations.
But \(199680=2^{10}\cdot3\cdot5\cdot13\), and each
of those odd primes is inert. This rules out that
quadratic pullback. A coefficient identity or
computation using global orientation data remains open.

## Price and replay

At the original 1 ms doubling projection, all work
through selection has **4.55617 seconds per direction**
on average after the two proof paths and reserve.
This includes acquisition, extraction, discarded
work and recovery. A full scalar norm count for
each coset would still need a label filter. Listing
even the surviving \(8\sigma(A)/64\) integral
orbits costs more than \(2^{166096418}\) visits.

For fixed \(A\) and uniform accepted \(\beta\), the
local split-prime exclusion is \(2/q\) for \(q\nmid A\)
and zero otherwise. Relative to the [original
estimate](quadratic_single.md) the single-slot multiplier
is
\[
 \prod_{q>B,\ (2/q)=1}(1-2/(q(q-1)))
 \prod_{q\mid A,\ (2/q)=1}(1-2/q)^{-1}.
\]
The [split secants](quadratic_fold_sieve.md) imply
a lower bound \(1-2.044\cdot10^{-9}\) and upper
bound 1.128 using at most \(\lfloor166096422/25\rfloor\)
prime divisors. The equal independent sensitivity
range is 4,584,306 to 5,171,097 tests or approximately
**355,250 to 400,722 T4 GPU-years** with one replay
and the original reserve. This interval varies an
unknown local correction. Neither endpoint measures
a speedup. The prime moments, representation mean
and actual hardware rates for this fixed start
are unverified.

Run [the replay](quadratic_small_gram.py) with the
[one-core command](quadratic_prefix.md). It checked
149,760 initial vectors, 1,118,464 Gram trials and
55,552 reconstructed vectors at 15 norms. All 868
reduced orbits reconstructed the full counts in
2,045 signed bins, matching direct four squares.
All 142 finite local changes preserved norm while
changing the zero test. The measured wheel and
direction work took 0.248 CPU seconds inside the
program, the frame controls 3.441 seconds. No
target integer was constructed.
