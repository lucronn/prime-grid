# Exact exchange parity on a sparse strip

I constructed two strips of **19,683 positions** with a common
order-based primality proof, an exchange that stays in the strip,
and exactly one fixed point. Every selected position has exactly
one restricted representation, and it is primitive. The restricted
parity is odd on each strip. All labels have 100,000,001 through
100,000,004 decimal digits and pass trial division through four
million.

On the first strip **all 19,683 labels are composite and every
unrestricted circle mark is zero**. The same two trial primes prove
this across the strip. On the second strip every label survives both
tests. Its primality decisions are open. Thus keeping the certificate
congruence on both axes can lose the entire prime signal.
[Offline replay](grid_parallel_sqjointclosed.py)

## A restricted sphere with an exact count

Use the [known prime](https://www.mersenne.org/primes/?press=M136279841)
\(P=2^{136279841}-1\). Write \(F=UP\) for a positive integer U
smaller than P, take odd \(L<P/4\), and set
\[
 T=2+(FL)^2,\quad t=1+Fj,\quad N_j=T-t^2 .
\]
The actual choices below have \(8\mid U\), \(3\nmid UL\). Restrict
the sphere to signed t and x with both congruent to 1 modulo F,
and positive y. This keeps the exchange \(t\leftrightarrow x\)
and the constraint \(N_j=1\bmod F\).

Write \(x=1+Fk\). The equation \(t^2+x^2+y^2=T\) becomes
\[
 y^2=F^2(L^2-j^2-k^2)-2F(j+k).
\]
In particular \(P\mid y\), so reducing modulo \(P^2\) forces
\(j+k=0\bmod P\). Both absolute indices are at most L by size.
Consequently \(k=-j\), and all incidences are exactly
\[
 v^2+2j^2=L^2,\qquad y=Fv,\quad v>0,\qquad
 N_j=(1-Fj)^2+(Fv)^2 .
\]
Exchange sends j to \(-j\), with only \(j=0\) fixed. Each eligible
j has one v. The signed normalization counts a positive odd x only
once since \(F>2\).

Put \(q_1=4000037,\ q_2=4000081,\ D=(q_1q_2)^2\). Take the nine
distinct primes \(a^2+2D^2\) at
\[
 a=135,183,189,237,357,531,999,1095,1281
\]
and let L be their product. In the norm-Euclidean ring
\(\mathbf Z[\sqrt{-2}]\), each prime supplies the three choices
\((a+D\sqrt{-2})^2,\ a^2+2D^2,\ (a-D\sqrt{-2})^2\)
for a factor of \(v+j\sqrt{-2}\). Unique factorization and the sign
\(v>0\) give exactly \(3^9\) positions. Each j is divisible by D.
Reducing the norm modulo three gives \(3\mid j\), \(3\nmid v\).
All the labels are 17 modulo 24.

## Two explicit scales

Let \(B=4(C\#/3)\prod_{j\ge0}v_j\) for \(C=4000000\), with the
product over the nonnegative selected j. Here \(C\#\) is the
primorial through C. The product suffices since \(v_j=v_{-j}\).
B has 21,396,749 bits and is coprime to \(3D\). Take U a multiple
of B with \(U=1\bmod3\) and
\[
 2^u\le U<2^{u+1},\qquad u=29814979 .
\]
Every selected representation is primitive since \(v_j\mid U\) and
\(\gcd(1-Fj,F)=1\). All primes through C except three divide F,
and each label is two modulo three. With L of 1,589 bits and
\(2j^2<L^2\), the bounds
\[
 (FL)^2/4<N_j\le1+(FL)^2,\qquad
 2^{332192812}< N_j<2^{332192820}
\]
give the digit range by interval arithmetic.

At either pivot q, all j satisfy
\(N_j=1+(UPL)^2\bmod q^2\). For the first strip let i be the
root of \(-1\bmod q^2\) obtained by Hensel lifting the FLINT root
modulo q. Set \(U=i(PL)^{-1}+q\bmod q^2\). The added q gives a
single power of q in each label. For the second strip set
\(U=0\bmod q^2\). For each strip take the least U meeting all its
conditions. The replay built both full U values and checked the
two-squares expansion separately at every position.

| q | First strip, common residue modulo \(q^2\) | Second strip |
|---:|---:|---:|
| 4,000,037 | 11,243,648,002,782 | 1 |
| 4,000,081 | 7,343,276,698,342 | 1 |

Each prime factor of a primitive sum of two squares here is one
modulo four. The pivots are the first two such primes after C.
Consequently the second strip passes trial division through
4,000,081. On the first, the number of positive representations
with odd first coordinate is \(\prod_{\ell\mid N}(1+v_\ell(N))/2\)
by Gaussian factorization. The numbers are nonsquare modulo three.
The two exact valuation-one factors make each count even. The
primitive count \(2^{\omega(N)-1}\) is also even. At a prime,
both of these full counts would be one.

SHA-256 of the minimal big-endian bytes of U in the two strips,
respectively, is

~~~text
9917d3255ce06440b78fd9b4a4b13071a93941f63c3ee16a73d6eeb7061a5cff
a530d8bdb1b5dcf53da7bac132ebccc8c0b4b6058350112b3c4413d8f960eda7
~~~

## Order certificate on every selected label

No selected label has a proper divisor greater than one congruent
to one modulo P. Otherwise write
\(N_j=(1+cP)(1+dP)\) with \(c,d\ge1\). Then
\[
 c+d+Pcd=P U^2(L^2-j^2)-2Uj .
\]
Since \(2UL<P\), integrality gives \(cd\le U^2L^2\), hence
\(c+d\le U^2L^2+1\). The bound \((UL+1)^2<P\) forces
\(c+d=-2Uj\) and \(cd=U^2(L^2-j^2)\). Their discriminant would be
\(-4U^2v^2<0\).

It follows that a unit w satisfying \(w^P=1\bmod N_j\) and
\(\gcd(w-1,N_j)=1\) certifies primality by the order at each prime
divisor. At a prime a random nonzero base a gives such a witness
\(w=a^{(N_j-1)/P}\) except with probability \(1/P\). Construction
still uses an exponent of around 196 million bits and the check
requires 136,279,841 squarings using \(w^{2^{136279841}}=w\).
The second strip has no demonstrated fast selection method.

## Matching the ends of the labels

Each prescription for U selects one class modulo \(3DB\). Since
\(3D\) has 90 bits, each class gives at least \(2^{8418140}\)
scales in the allowed interval. All labels across scales are distinct.
Equality would imply \(Uj=U'j'\bmod P\), hence equality as integers
by size. Substitution then gives \(U=U'\) and \(j=j'\).

There also exist at least \(2^{5096210}\) pairs of first and second
strips matching the **first and last million decimal digits** at
every corresponding position. For this existence argument impose
\(10^{1000000}\mid U/B\). It is coprime to \(3D\), so each class
now has period \(3DB\,10^{1000000}\). Partition the allowed interval
into consecutive full periods and a remainder. There are at least
\(2^{5096211}\) full periods. Pair the two scales within each. Their
labels all end in the same million-digit block.

For fixed j the label increases strictly with U. Across the four
possible decimal lengths, there are at most \(4\cdot10^{1000000}\)
leading-block ranges. Each boundary can separate at most one pair.
Even summing over the 19,683 positions discards fewer than
\(2^{3321946}\) pairs. This count concerns the additional scales.
The two explicit digests above use the original prescriptions.

## Reduced transfer check

For \(P=2^{31}-1\), the replay used products of nonempty subsets of
11, 17 and 19 and \(U=4,8,16,32\) where the size inequality held.
All 26 restricted counts were odd. **17 of 26** unrestricted counts
were even. Across 198 positions there were nine full marks and seven
primes. Independent FLINT primality and the order test at base three
agreed on all 198. Direct enumeration checked the norm positions and,
for six strips, every possible signed pair of coordinates. A complete
replay took about one CPU second on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointclosed.py
~~~
