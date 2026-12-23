# A 30-bit prime signature from four odd auxiliary primes

The [signed sphere](grid_parallel_sqjointmarks.md) counts representations
\(x^2+y^2=n=2\cdot3^e-t^2\) with x odd. If a calculation can also
supply the **primitive norm**
\[
                    z=(x^2+y^2)/\gcd(x,y)^2
\]
at each incidence modulo the integer below, a single XOR recovers a
joint signature of the prime core at every marked label. The four
auxiliary primes are \(5,17,257,65537\). Their four quadratic signs
leave \(2^{26}\) possible signatures within each sign pattern over all
admissible prime inputs. The signature has exactly 30 bits of capacity
in total. The count on a cell gives the XOR over all its marks.

The missing step is passing from the supplied sphere coordinates to
the primitive norm. I found two single-incidence examples that agree
on every input residue in the test but have different signatures.
A second bound concerns digit-by-digit evaluation of the proposed
per-incidence weight. [Replay](grid_parallel_sqjointaux.py)

## The normalization

Set \(P=5\cdot17\cdot257\cdot65537=(2^{32}-1)/3\).
Since n is five modulo 24, the gcd is coprime to six and
\(z=5\bmod24\). There is a unique odd j modulo \(2^{16}\) with
\[
                   z^j=5\bmod 2^{18}.
\]
Indeed five generates the units that are one modulo four, by
\(v_2(5^{2^k}-1)=k+2\), and z is an odd power of five.
Use the signature \(F(z)=z^j\bmod P\), with j positive.
Each auxiliary field has multiplicative group order dividing
\(2^{16}\), so for every positive odd k,
\[
                             F(z^k)=F(z).
\]
If \(j'\) normalizes \(z^k\), then \(kj'=j\bmod 2^{16}\).
At a component where z vanishes, both powers vanish too.

At each t XOR the same encoding of \(F(z)\) for each positive
representation with odd x. Group by \(g=\gcd(x,y)\). At fixed g
the representations are the primitive ones of \(z=n/g^2\).
An inert prime in z would divide both coordinates. When all primes
split, each maximal prime power is assigned to one of the two
Gaussian conjugates. Identifying conjugation and the units gives
\(2^{\omega(z)-1}\) positive odd-first representations. Here z is
nonsquare since \(z=5\bmod8\).

Only a single prime power z contributes. Its exponent is odd, so its
base p is the squarefree part of n. For
\(n=p^{2u+1}v^2,\ p\nmid v\), these contributions come from
\(g=v,pv,\ldots,p^u v\). Each gives \(F(p)\). Thus the XOR is
\(F(p)\) at every raw mark, precisely the case u even, and zero
elsewhere. This includes \(p\mid g\). The signed walk and the
positive convention give identical gcds.

For the new primes at the huge exponent all auxiliary components
are units. Encode each residue by subtracting one, using 2, 4, 8 and
16 bits respectively. Maintain the ordinary parity bit separately.
For the small examples the replay used the integer residue modulo P
as the encoding so zero components are permitted. In either case,
when removing inherited marks, transfer their signatures along the
**same coordinate map** as the marks, since the prime is unchanged.
An unweighted parity transfer need not preserve these weights.

## Why this signature is maximal for a class of weights

Consider an arbitrary vector weight w on the primitive norm modulo
\(2^{18}P\). Suppose its XOR on all positive odd-first incidences
must equal \(w(p)\) at a raw mark and zero otherwise, for every
integer \(n=5\bmod24\). Take \(n=p^{2u+1}\) and compare the
identities at u and \(u-1\). The preceding primitive count forces
\(w(p^{2u+1})=w(p)\) for every u. Every unit residue equal to five
modulo eight occurs at such a prime p, by adjoining \(p=2\bmod3\)
and applying Dirichlet's theorem. Hence the weight must be constant
under all odd powers on those residues.

Each normalized unit has binary component five. All
\(\varphi(P)=2^{30}\) odd-modulus unit components are possible
independently by the same progression argument. The weight must
therefore factor through F. The four quadratic signs of F are
the original signs of p. Exactly half of each component has either
sign. These are counts for arbitrary primes in the progression.
The particular target sphere may restrict them further.

More generally take odd modulus \(L=\prod_{q>3}q^{a_q}\) and binary
precision \(b\ge 2+\max_q v_2(q-1)\), with \(b\ge3\).
First raise the input to the odd part of the exponent of
\((\mathbf Z/L)^\times\). Then normalize its binary component to
five as above. The odd powering first removes all odd-order
components and is bijective on the 2-primary ones. The remaining
normalization is invariant under simultaneous odd powers.
This leaves exactly
\[
                  2^{\,\sum_{q\mid L}v_2(q-1)}
\]
distinct unit signatures. Every possible tuple of 2-primary
components occurs because the starting binary component can be
chosen so the first power gives five. Thus higher powers of any
one odd auxiliary prime give no additional capacity in this model.

## Recovering the gcd from the raw residues

At the [large target](grid_parallel_sqjointmarks.md), take
\(M=27\cdot2^{28}P=10376293539045703680\). Then
\(T=2\cdot3^E=15251194969974\bmod M\).
The following residues satisfy the target equation modulo M, with
the t residue in the first guaranteed class:
\[
 (t,x,y)=(5189377725000843265,\ 3120979580811008617,\
          3843071638178365450)\bmod M.
\]
Here \(x=1,\ y=0\bmod65537\). Two positive lifts of the same
circle residues are as follows.

| g | x | y | \(F(p)\bmod65537\) |
|---:|---:|---:|---:|
| 1 | 262528318056953600617 | 3843071638178365450 | 1 |
| 7 | 189894263283633674857 | 24595658716269772810 | 47,492 |

In each row \(p=(x^2+y^2)/g^2\) is prime by FLINT. Each norm has
exactly one positive odd-first representation since seven is inert.
Both pairs already have coordinates one modulo three. Thus a universal
circle rule using only the raw residue triples cannot recover even
whether this component of the signature is one. The examples satisfy
the sphere equation locally. Membership on the particular integer
sphere is a stronger condition.

## Cost of streaming the primitive-norm predicate

Consider an algorithm reading equally long ternary digits of x and y
together, at the fixed input residues above. Require it to output the
single bit \([F(z)\ne1\bmod65537]\) on every such positive pair.
A separation of that bit into products of functions of the high and
low digits needs **more than \(2^{128}\) terms** even on 376-trit
inputs. This concerns a per-incidence calculation before further
restrictions on membership, and also lower-bounds the number of
states of a deterministic high-to-low or low-to-high digit reader.

Write \(X=3^{128}\). Among primes \(X/3<p<X\), discard
\(p=\pm1\bmod65537\). The remaining count exceeds \(X/(2\log X)\):
subtract \(1.25506(X/3)/\log(X/3)\) from \(X/\log X\), then subtract
\(4X/(65536\log(X/65537))\) for the two classes.
[Rosser–Schoenfeld prime counts](https://doi.org/10.1215/ijm/1255631807)
· [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)

Keep a common residue r modulo M by pigeonhole. There are
\(N>X/(2M\log X)\) retained primes \(p_i\). Use the least positive
\(b=x/r\bmod M\) where x denotes the prescribed residue. With
\(W=3^{169}\), the column inputs \(x_j=b p_j\) are below W.
Choose each row \(y_i=10+A_i W\) to satisfy
\[
 y_i=y\bmod (M/27),\qquad y_i=1\bmod b,\qquad y_i=0\bmod p_i .
\]
The CRT applies since b is coprime to M, \(p_i>b\), and all three
moduli are units at three. The prescribed residue modulo 27 is ten.
Take \(0\le A_i<(M/27)b p_i\). Then \(y_i<3^{376}\) by
\(M<3^{41},\,M/27<3^{38}\). Every row has the same low 169 trits
and every column has all high trits zero.

The gcd of the pair is \(p_j\) when \(p_j\mid y_i\), one otherwise.
The norm is one modulo 65537, so the normalized primitive norm
differs from one exactly in the first case. This uses the excluded
prime classes and the odd normalizing exponent. Thus the matrix of
the bit has diagonal ones and at most two ones in any row, since
\(3^{376}<(X/3)^3\). Every row basis must cover all columns, hence
its rank over any field exceeds \(X/(4M\log X)>2^{128}\). A state
at the cut separates the halves by summing over its possible values.

## Checks

The integer walk at all odd exponents through 23 visited 265,720
incidences. Direct factorization checked **216,960 labels**, including
32,548 marks and 32,516 distinct unit signatures. Eight additional
tests included repeated core factors through \(5^9\) and \(29^5\).
The smaller auxiliary moduli 91, 1,183 and 425 yielded 8, 8 and 64
distinct unit signatures by exhaustive enumeration. The replay also
built an actual 51-by-51 matrix at the same target residues, using
\(b=7,\ W=3^{48}\). It had binary rank 51.
A low-priority run used 0.91 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_sqjointaux.py
~~~
