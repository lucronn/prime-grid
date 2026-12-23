# What scaled copies of the cancellation groups can recover

The [screened list](grid_record_extension.md) contains 316,736
midpoints. Under the [common companion condition](grid_record_companion.md)
below, every subset of their central bits can be toggled in a formal
divisor table while preserving all of the following data.

* The divisor-class Hecke recurrences at every odd prime through
  **1,073,676,289**, including every repeated power.
* The complementary-divisor symmetry and parity of the total
  divisor count.
* Every translated [cancellation group](grid_record_layer.md)
  for every queried midpoint \(b\) and every positive integer
  dilation \(h\) with \(bh\le2^{249022}\). This includes all
  \(h\le2^{248993}\) simultaneously on the entire list.
* The changes of these group answers under filtering positions by
  their gcd with \(bhP\), including subtraction of old positions
  whose coordinates share a factor with the dilation.

This is a failure of identification from those equations. The
alternative tables are formal solutions. They need not equal the
divisor counts of integers or satisfy a full generating-series
identity such as \(K Y_{4,1}=T^{64}\). Additional arithmetic
information, including recurrences at larger primes, could
distinguish them. [Replay](grid_record_dilate.py)

## Setup

Write
\[
 p=110564921,\quad s=111062969,\quad P=2^p-1,\quad H=2^s,
 \qquad M_a=HP^2a^2.
\]
The kernel \(B(n)=[q^n]K\) is the parity of divisors equal to
nine modulo 16 for \(n=31\bmod32\), and zero otherwise.
At midpoint \(b\) and dilation \(h\) the positions are
\(B(M_{bh}-x^2)\), where signed \(x=1\bmod16\) and \(x^2<M_{bh}\).

Suppose a common \(z>1\) satisfies
\[
 z=1\bmod2^{29},\qquad 2z^2<HP^2,\qquad
 |\bar z|<2^{55033437},\qquad \bar z=z\bmod H/4
\]
with \(\bar z\) the centered residue. Require \(\gcd(z,aP)=1\)
and \(M_a-z^2\) to pass the same trial cutoff as \(M_a-1\) for
every midpoint in the list. The size bounds allow either
\(z<2^{42000000}\) or **\(z=1+Hv,\ 0<v<2^{42000000}\)**.
In the second case the centered residue is just one.

For each chosen midpoint \(a\), use the two positive integers
\[
                     m_y=M_a-y^2,\qquad y=1,z.
\]
Both are 31 modulo 32. They exceed \(M_a/2\), and all such
integers across the list are distinct. Indeed \(z^2<HP^2/2\)
and consecutive \(M_a\)'s are separated by at least \(HP^2\).

## Hecke recurrences and the projection

For odd \(n\), keep the vector
\(D(n)=\sum_{d\mid n}[d]\) in the binary group algebra of the
units modulo 32, with \([u][v]=[uv]\). For an odd prime \(\ell\),
\[
          D(\ell n)=(1+[\ell])D(n)+[\ell]D(n/\ell),            \tag{1}
\]
where nonintegral arguments give zero. This follows from the local
geometric sum. In particular a vector at an index coprime to all
screened primes determines the vectors at every product of that
index with those primes.

Let \(\mathcal S\) be the odd primes through the cutoff. For
each core \(m_y\) add the following change to the table.
\[
 \Delta_{m_y}(n)=
 \begin{cases}
       D(r)([7]+[9]),& n=r m_y,\quad
                     \text{every prime divisor of }r\text{ in }\mathcal S,\\
       0,&\text{otherwise}.
 \end{cases}                                                  \tag{2}
\]
The factor \(r=1\) is allowed. Removing all powers of primes in
\(\mathcal S\) uniquely identifies the remaining core. Thus
different cores have disjoint supports. Equation (1) holds for
the changes at all primes in \(\mathcal S\). The total coefficient
sum of (2) is zero. Complementation \(d\mapsto n/d\) exchanges
the two extra classes at the core since \(7\cdot9=31\bmod32\).
For general \(r\), the permutation \(u\mapsto n/u\bmod32\)
exchanges \(7d\) and \(9r/d\) for \(d\mid r\).

To change \(B(n)\) we need \(n=31\bmod32\), hence \(r=1\bmod32\).
Projection onto classes 9 and 25 in (2) counts exactly the divisors
\(d\mid r\) with \(d=1\) or \(-1\bmod16\). Indeed \(9d=9\bmod16\)
requires \(d=1\bmod16\) and \(7d=9\bmod16\) requires \(d=-1\bmod16\).
The involution \(d\mapsto r/d\) preserves this set, so only a
square \(r=k^2\) can contribute. Then \(k^2=1\bmod32\) implies
\(k=\pm1\bmod16\), and the fixed point does contribute.
Thus the projected change has value one precisely at
\[
 n=k^2m_y,\qquad k=\pm1\bmod16,\qquad
 \text{every prime divisor of }k\text{ in }\mathcal S .          \tag{3}
\]
In particular the selected central entry changes. No other
central entry changes because every central index is itself free
of primes from \(\mathcal S\).

## Which scaled observations can contain a change?

Fix an arbitrary target label \(a\) and an arbitrary queried
multiplier \(A=bh\le2^{249022}\). We show that
\[
      HP^2 A^2-x^2=k^2(HP^2a^2-y^2),\quad k,\ x\ \text{odd}
      \quad\Longrightarrow\quad A=ka,\quad x=\pm ky            \tag{4}
\]
for \(k>0\) and \(y=1,z\). There is no factorization assumption
on \(h\) in this argument.

Set \(E=A^2-k^2a^2\). Since \(m_y>M_a/2\), one has
\(ka<\sqrt2 A\) and \(|E|<A^2\).
Now \(x^2-k^2y^2=HP^2 E\), so \(x=\epsilon ky+Hu/2\) for some
sign \(\epsilon\) and integer \(u\). This uses that two odd
integers whose squares agree modulo \(2^s\) agree up to sign
modulo \(2^{s-1}\). The bounds on \(y\) and \(ka\) imply
\[
 |x|,ky<A\,2^{p+s/2},\qquad |u|<4 A\,2^{p-s/2}.
\]
Expand the equality after substitution and divide by \(H\).
As \(2p\ge s-2\), reduction modulo \(H/4\) gives
\[
              E(1-2^{p+1})=\epsilon k\bar y u\bmod H/4 .
\]
Here \(\bar y=1\) or \(\bar z\). The left side has magnitude below
\(2^{2\cdot249022+p+1}=2^{s-3}\). The right side has magnitude
below
\[
             8 A^2\, 2^{55033437+p-s/2}<2^p .
\]
Hence equality holds over the integers and \(E\ne0\) is impossible.
This proves (4) even for queries on different midpoints.

## Pairing the positions

For each selected \(a\) and each query, (4) leaves either no
possible multiplier or the single \(k=bh/a\). Condition (3) applies
identically to both \(m_1\) and \(m_z\). If it holds, choose
\(\epsilon k=1\bmod16\). Both positions
\[
                          \epsilon k,\qquad\epsilon kz
\]
are in range and have the same residue modulo \(2^{29}\).
Their gcds with \(bhP=kaP\) are both \(k\). They therefore have
the same gcd with every divisor of \(bhP\), including \(h\).
They cancel even within each gcd class.

Consequently the change to the entire level-29 strip and every
coarser strip is zero. At level \(j>29\) write \(L_j=2^{j-4}\)
and \(D=1+\text{shift}\). The operator \(D^{L_j-L_{29}}\)
sums all lifts of the same level-29 position, by the binary
binomial theorem. Every group in the layer calculation begins
with this summation, since its exponent is
\(L_j-27765742\ge L_j-L_{29}\). Thus all group changes vanish.
These are linear statements over the binary field and hold for
any sum of the independently chosen perturbations.

## A direct oldform cancellation

There is an exact identity for the genuine kernel too. For odd
primes \(\ell=1\bmod16\) or \(\ell=-1\bmod32\),
\[
                             B(\ell^2 n)=B(n).
\]
In both cases \(\ell^2=1\bmod32\), so only \(n=31\bmod32\)
matters. Write \(n=\ell^e w\) with \(\ell\nmid w\).
Each divisor of \(w\) acquires two extra multiples with exponents
\(e+1,e+2\). For the first class of primes the two residues are
equal modulo 16 and cancel. For the second, the difference counts
divisors \(d=\pm9\bmod16\) of \(w\). Complementation preserves
the set because \(w=\pm1\bmod32\). If \(w\) is a square, it must
be one modulo 32 and its square root is \(\pm1\bmod16\), outside
the set. This proves the identity.

For odd \(r\), the positions divisible by \(\ell\) in the strip
at \(\ell r\) reproduce the strip at \(r\) up to translation.
Write \(x=\pm\ell x'\) with the sign preserving the class
one modulo 16. The group value is the same because
\(\ell=\pm1\bmod8\). Subtracting these old positions from the
group at \(\ell r\) therefore gives zero at every translate.
The restriction on \(\ell\) matters. At \(\ell=47,\ n=47\cdot7^2\)
the two bits differ.

## Scaled witnesses

The [replay](grid_record_dilate.py) verifies all 8,155 instances
of (1) through odd multiplier 8,191, tests the complement symmetry
and projection, and checks 1,280 oldform equalities by enumeration.

| \(p,s\) | Labels | Companion \(z\) | Tested square multipliers | Paired events | Cross-label events |
|---|---|---|---:|---:|---:|
| 29, 57 | 153, 225 | 54,529 | 136,806 | 67 | 3 |
| 43, 65 | 453, 981 | \(1+122\cdot2^{65}\) | 167,954 | 70 | 2 |

In the first case the two companion values and the center at 225
are prime. The center at 153 has two prime factors above the full
screening cutoff and \(B=1\). The companion agrees with one modulo
256, the corresponding low-level resolution for this smaller shift.
In the second case all four values are prime. The replay exhausts
the possible odd square multipliers by a direct square test for
every ordered pair of labels and \(1\le h\le256\), plus \(h=1057,2289\)
in the second case. These examples test the paired positions
directly, independently of the large-exponent inequalities.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_dilate.py
~~~
