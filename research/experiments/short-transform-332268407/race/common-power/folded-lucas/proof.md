# One Lucas product for 134,217,728 Riesel numbers

For the [Riesel block](../folded-square/batch.md) set
\[
 m=332192808,\quad Q=2^m,\quad K=2^{30}+1,\quad L=2^{27},
 \quad k_j=K+6j,\qquad n_j=Qk_j-1\quad(0\le j<L).
\]
Every input has 100,000,009 digits. Trial division through \(L\)
eliminated 122,135,208 inputs. Of the 12,082,520 remaining inputs,
none has a perfect cube as multiplier. The small factors already
eliminated all 35 cube cases.

The method below replaces the exponential divisor scan for the
[first modular product](../folded-moments/proof.md) by one Lucas
chain and a polynomial calculation. A single residue of the answer
also identifies up to four prime inputs. The cost of the chain on a
very large modulus still rules out the dense implementation.

## A common Lucas chain with no smoothness restriction

Write \(C_i(x)=z^i+z^{-i}\) for \(x=z+z^{-1}\). These are integral
polynomials with \(C_0=2,\ C_1=x,\ C_{i+2}=xC_{i+1}-C_i\).
They obey \(C_{ab}=C_a\circ C_b,\ C_2=x^2-2\).
Take \(P\) to be the product of any subset of the inputs, and set
\[
 x=C_{2^{m-2}}(4)\bmod P,\qquad
 F(x)=\prod_{j<L}C_{k_j}(x),\qquad
 \boxed{G=\gcd(P,F(x))=\prod_{j:\, n_j\mid P,\ n_j\ {\rm prime}} n_j .}
\]
All \(L\) traces can be kept even if \(P\) contains only a subset.

For prime \(n_j\), its own trace vanishes by the
[Lucas criterion](../folded-square/batch.md#independent-proof-for-a-selected-index).
Indeed \(n_j\equiv7\bmod24\), and the norm-one element
\(\alpha=2+\sqrt3\) has \(\alpha^{(n_j+1)/2}=-1\).
Conversely let a prime \(q\mid n_i\) divide any trace in the product.
The order of \(\alpha\) modulo \(q\) in the quadratic extension
then has 2-part exactly \(Q\), since \(k_j\) is odd and
\(\alpha^{2^{m-1}k_j}=-1\). Frobenius fixes or inverts \(\alpha\),
so \(q\equiv\pm1\bmod Q\). The cofactor \(n_i/q\) must have the
opposite residue. If nontrivial, both factors would be at least
\(Q-1\), whereas \(n_i<(Q-1)^2\). Thus \(q=n_i\).
A prime input cannot divide any other input since they lie within
a factor of two. This proves the gcd identity including multiplicities.

For the full block, or any subset containing all its primes, the
Möbius calculation gives \(Z_0=G^2\bmod 2000000579\).
All nine small blocks gave the same value by the two methods.
An odd final length can be padded with one additional odd multiplier
in the trace product without including an extra input in \(P\).

## Pairing both halves of each row

Let \(L=2DR\) and put \(D=R=8192\). The multipliers in row \(b\)
are \(A_b\pm T_i\), where
\[
 A_b=K+12Db+3(2D-1),\quad T_i=3(2i+1),
 \quad 0\le i<D,\quad 0\le b<R.
\]
The identity \(C_{A-T}C_{A+T}=C_{2A}+C_{2T}\) gives
\[
 H(Y)=\prod_{i<D}(Y+C_{2T_i}(x)),\qquad
 F(x)=\prod_{b<R}H(C_{2A_b}(x)).
\]
Each list of traces follows a second-order recurrence since
\(C_{a+d}+C_{a-d}=C_d C_a\). Build \(H\) by balanced multiplication
and evaluate it with a monic remainder tree. This needs
\(O(\mathcal M(D)\log D+\log K)\) scalar ring operations when \(R=D\),
where \(\mathcal M(D)\) is the cost of degree-\(D\) multiplication.
Monic divisions work with composite moduli and repeated points.

[Implementation](product.py) · [Independent sequential scan](direct.cpp)
· [Recorded comparison](result.json)

The large index test used two actual divisors of inputs,
\(2147481143\mid n_{12362132}\) and \(2147481199\mid n_{8296211}\).
For these known primes the Frobenius orders allow exponent reduction
modulo \(q-1\) and \(q+1\), respectively. In the joint calculation
we reduced modulo their least common multiple. This shortcut requires
the known factors. The paired result modulo their 62-bit product
was **3947610033244297838**. Two independent sequential scans using
quadratic arithmetic for initialization matched its residues at every
tested modulus. They took 0.878 seconds combined. The joint scalar
polynomial calculation took 0.0382 seconds, a ratio of 23.0 on one
low-priority Mac CPU thread. This times the multiplier stage after
computing the initial trace. Both calculations covered the whole
multiplier range at small moduli. The prime product at full precision
remains unknown.

## Locating up to four primes from 667 bits

Since \(m\equiv128\bmod667\), a single residue
\(G\bmod(2^{667}-1)\) is the reduction of
\[
 W=\prod_{j\in I}(2^{128}k_j-1),
\]
where \(I\) denotes the selected prime indices. If \(h=|I|\le4\),
then \(W<2^{636}\) and \(W\ge2^{128h}\), with equality for the
empty product. Thus the residue is the integer \(W\) itself, and
\(\lfloor\log_{2^{128}}W\rfloor=h\).
The coefficient of \(T^i\) in \(\prod_{j\in I}(k_jT-1)\) has
known sign \((-1)^{h-i}\) and magnitude bounded by
\(\binom hi2^{31i}<2^{128}\). Read each signed coefficient modulo
\(2^{128}\), subtract it, and divide by \(2^{128}\).
Reversing the polynomial and multiplying by \((-1)^h\) gives
\(\prod_{j\in I}(T-k_j)\). Its integer roots recover the indices.
Larger hit sets may alias, so a proposed prime needs a proof.
The independent density model in the moment calculation gives 79.32%
for one through four hits assuming access to this residue.

## A shorter certificate for the survivors

The [descent for odd multipliers](suffix.md) improves the sufficient
length below to 83,066,149 doublings. The argument here gives the
earlier bound used in the original period calculation.

Let \(s\ge4,\ 3s\le m,\ B=2^s\) and
\(n+1=k2^m\le B^{7/2}/2\), with \(m\) even and \(k\equiv5\bmod6\).
If a proper divisor is \(\pm1\bmod B\), then **\(n+1\) is a cube**.

Indeed write \(n=(Bx+\epsilon)(Bv-\epsilon)\), with
\(1\le x\le v,\ \epsilon=\pm1\). Equality would give a square
\(n+1\), impossible modulo three. Since \(B^2\mid n+1\),
\(v=x+Bt\) for a positive integer \(t\). Thus
\[
 (n+1)/B^2=x^2+\epsilon t+Btx,\qquad
 tx\le B^{3/2}/(2(B-1))\le (8/15)\sqrt B.
\]
Both \(x,t\le tx\), so \(x^2+t\le (64/225+2/15)B<B\).
The left side is a multiple of \(B\) by \(3s\le m\).
Consequently \(\epsilon=-1,\ t=x^2\) and \(n+1=(Bx)^3\).
Removing its power of two shows that \(k\) is a cube.

The conditions matter. For \(n=125\cdot2^{54}-1\) the prime
\(1310719=5\cdot2^{18}-1\) survives this residue constraint.
For \(n=131\cdot2^{12}-1=65\cdot8255\), taking \(s=6\)
satisfies the size bound but violates \(3s\le m\).

Here \(s=94912240\) works for every surviving multiplier. For
**any** starting residue \(a\) and positive odd \(u\), the congruence
\[
 C_{2^{s-2}u}(a)=0\bmod n
\]
proves primality. At each prime divisor take a root of
\(Z^2-aZ+1\). The zero trace forces its order to have 2-part
\(2^s\), so that divisor is \(\pm1\bmod B\) and must be \(n\).
The usual witness takes \(u=k,\ a=C_{2^{m-s}}(4)\), allowing an
independent check after **94,912,238** doublings and a short ladder.
Obtaining it this way still needs **237,280,568** prior doublings.
A failed check at an arbitrary residue is inconclusive.

## The precise period at a cut in the chain

With \(r\) doublings left, consider the function on arbitrary inputs
\[
 f_r(a)=\gcd(P,F(C_{2^r}(a))).
\]
For a prime \(q\mid P\), its local gcd component is nonconstant
exactly when \(q\equiv\pm1\bmod2^{r+2}\). Necessity follows from
the order argument. For sufficiency choose a primitive \(2^{r+2}\)-th
root in the cyclic split or norm-one group. Its trace lies in
\(\mathbf F_q\) and gives zero at every odd multiplier. At \(a=2\)
every trace is 2. Consequently every period must be divisible by \(q\)
in this case, since a nonzero shift modulo \(q\) visits all residues.

For the noncube survivors and \(s-2\le r\le m-2\), the least positive
period is **exactly \(G\)**. The only active prime divisors are the
prime inputs themselves, each occurring once. At \(r=0\), every prime
factor is active, so any period is divisible by the radical of \(P\).
This describes the modulus needed for a uniform reduction of arbitrary
trace inputs. Finding the least period in the first range would itself
recover the prime product.

For a prime input the polynomial for the shorter check across all
multipliers has degree less than \(2^{s-2+27+31}\). Thus the chance
a uniform residue modulo that prime succeeds at any multiplier is
less than \(2^{-237280542}\). Guessing a checkpoint cannot plausibly
replace its computation.

## Cost and controls

The [sieve](sieve.cpp) and its [independent checks](sieve.py)
verified all 316,416,794 factor occurrences with forward powers after
constructing progressions with inverse powers. The [sieve record](sieve.json)
includes the bitmap hash and counts. Distinct survivors are coprime
since a common prime would divide their nonzero index difference
of magnitude below \(2^{27}\).

One dense residue for the survivors needs at least 501.7 TB.
Even for only 4,788,179 survivors, the modeled count for 50% at
\(e^\gamma\log(2^{27})/\log n\) per independent trial, reading
and writing one dense residue per doubling takes over **13,089 years**
at 320 GB/s. This estimate allows free arithmetic and polynomial
evaluation. Chunking the modulus preserves the modeled total byte
traffic. The estimate applies to dense storage and a read and write
each step. The missing operation is a way to compute the small
prime-product residue without that chain. [Calculation](scale.py)
· [T4 bandwidth](https://www.nvidia.com/en-us/data-center/tesla-t4/)

[Checks](verify.py) compared 560 rectangles with direct recurrence,
276 product tests on 92 blocks with FLINT primality, and 640 synthetic
decodes at prize-size indices. The suffix argument passed 26,654 proper
divisor checks and 182 valid certificates including both signs.
The local period criterion matched all 684 field and cut combinations.

Run from this directory with Python 3.12, python-flint and a C++17 compiler.

    rtk proxy nice -n 19 python3 -B sieve.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B verify.py
    rtk proxy nice -n 19 python3 -B scale.py
