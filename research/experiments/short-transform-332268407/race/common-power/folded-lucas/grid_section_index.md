# Moving the first probe to a power index

The first [doubled-grid gate](grid_scalar_double.md) can be moved
exactly to a coefficient at \(3^k\). The smallest exponent in the
two-power family below is \(k=2^{332192824}-1\). The one-power
family needs \(k=2^{332192826}-1\). Allowing changes at every
discarded label gives exactly the same cutoffs. Even using arbitrary
products of primes through 97 requires an index with over
\(2^{84}\) binary digits.

The shift sequence for a single power has exact binary period
\(2^{332192825}\), including after trimming to the
[254,672 unresolved inputs](grid_joint_diagonals.md). The results
bound explicit indices and linear recurrences for these rewrites.
A method exploiting a succinct description of just the requested
index remains open. [Replay](grid_section_index.py)

## Testing all effective shifts on the actual labels

Write \(B=2^{332192806}, Q=2^{22}, v=1375,\ n=6989131\) and
\(L=(1+5QB)/3\). In the [level-nine formula](grid_joint_form.md)
the first bit is \([q^L]F\). Write \(W(q)=qS(q)=qR(q^3)\),
\(W=\sum_{a>0,3\nmid a}q^{a^2}\). Move to the index

\[
 J=L+B(s+3t),\qquad
          [q^J]F(q) W(q)^{Bs} W(q^3)^{Bt}.
\]

Frobenius makes the new weight at label \(u\) the coefficient at
\(d=n-u\) of

\[
          H_v(z) S(z)^s S(z^3)^t,\qquad H_v=R S^v.
\]

For the 254,672 unresolved inputs the original weight is one.
Requiring a one at those positions alone forces

\[
               s=0\bmod 2^{22},\qquad t=0\bmod 2^{20}.
\]

Conversely these conditions preserve every coefficient through \(n\).
The criterion applies also to integer shifts giving Laurent series.

Each bit of \(s\) first acts at distance \(3\cdot2^i\) and each bit
of \(t\) at \(9\cdot2^i\). Only 22 and 20 bits respectively can
matter. Sort those 42 distinct distances. At each distance \(b\),
try both values of its bit. Setting it multiplies the series by
\(S(z^{b/3})\). Screen on all surviving labels from \(b\) up to the
next distance, excluding that next distance. All later bits act
trivially in this interval. Counting each assignment separately,
the first 14 steps leave

~~~
2  4  8  16  16  32  64  60  120  240  240  53  13  1
~~~

choices. Thus through degree 575 only the zero assignment survives.
For each remaining step, a single unresolved label suffices.
Take \(d=b+j\) before the next distance with \([z^j]H_v=1\).
The change equals one since the next distance is at most \(2b\).
The replay finds these \(j\)'s in increasing order of the bit distances.

~~~
41  81  13  9  71  18  65  45  36  71  16  4  9  6
91  175  3  9  243  4  21  22  45  6  7  6  1  47
~~~

## Which special indices survive?

For two powers the condition implies \(J=L\bmod 2^{332192826}\).
Every sufficiently large index in this class works, since
\(s+3t=2^{20}(4a+3b)\) and every integer at least six is \(4a+3b\)
with \(a,b\ge0\). With \(t=0\) the corresponding modulus is
\(2^{332192828}\). For either modulus \(2^e\), \(3L=1\bmod2^e\).
Thus for \(J=3^k\) we need \(3^{k+1}=1\bmod2^e\). The order
of three is \(2^{e-2}\) by successive squaring, giving the exact
first exponents above. In the one-power case \(s=(3^k-L)/B\)
is an explicit solution.

There is a separate cutoff for any 97-smooth \(J\) with
\(3J=1\bmod 2^{2048}\). For the 24 odd primes \(p_i\le97\), take
the lattice of row vectors \(x\) with
\(\prod p_i^{x_i}=1\bmod2^{2048}\). Its index is \(2^{2047}\)
since 5 generates the residues 1 modulo four and 3 supplies
the other odd class. The replay builds a basis one bit at a time.
At each bit, add a row violating the new condition to every other
violating row, then double the chosen row.

After integer basis reduction the replay verifies every modular
condition and the exact determinant. For this basis \(A\) its
rational inverse \(C/d\) satisfies \(d>2^{84}\max|C_{ij}|\).
Every nonzero lattice vector has a nonzero integer coordinate
in \(xA^{-1}\), giving \(\sum|x_i|>2^{84}\). Apply this to the
exponents in \(3J\). Each prime is at least three, so \(J\)
itself needs more than \(2^{84}\) bits.

## Exact linear recurrence of the shifted answers

Take an odd base \(p=3\bmod8\) and
\(J_j=p^{2j+1}\). Consider the individual bits

\[
    a_j=[q^{J_j}] W^{J_j-L}F
        =[q^L] (W/q)^{J_j-L} F .
\]

The Laurent formula also defines early terms with \(J_j<L\).
For \(D=1+3v\), the first power in \(F\) congruent to \(L\bmod24\)
is \((DB+137)/3\). Indeed the input there must be 65 modulo 72,
and 65 gives zero whereas 137 gives one. Put

\[
          M=\frac{(3n+1)B-136}{72},\qquad
          A(z)=\sum_{i=0}^{M}[q^{L-24M+24i}]F\, z^i .
\]

Thus \(A(0)=1\). Since \(J_j-L=8e_j\), Frobenius gives
\(a_j=[z^M] A(z) R(z)^{e_j}\). This is a linear combination
of \(\binom{e_j}i\bmod2\) for \(0\le i\le M\), with highest
coefficient one because \(R=1+z+\cdots\).

Now \(e_{j+1}=p^2 e_j+c\) with \(c=L(p^2-1)/8\) odd.
For \(i>0\), one forward difference sends \(\binom{e_j}i\)
to \(\binom{e_j}{i-1}\) plus terms of smaller index.
Indeed the coefficient of \(\binom{e_j}r\) after advancing one step is

\[
 [x^i](1+x)^c((1+x)^{p^2}-1)^r .
\]

The inner factor is \(x+O(x^8)\). Thus the diagonal coefficient
is one and the next is \(c\bmod2=1\). Exactly \(M\) differences
give the constant one and one more gives zero. Therefore the
minimal recurrence polynomial is \((X+1)^{M+1}\). The period is
the least power of two exceeding \(M\), namely \(2^{332192825}\).

For a trimmed read replace the gate by the sum of monomials at
distances \(n-u\) for the retained labels. The last retained label
is 6,989,113. Its first allowed input again has residue 65 modulo 72
and first hit 137. Every earlier label starts later by the spacing
of at least \(B\) between shifted blocks. Thus the same argument
replaces \(n\) by 6,989,113 in \(M\), saving \(3B/4\) recurrence
positions while leaving the exact period unchanged.

## Finite checks

With \(Q=1024\) and \(B=16,64\), direct series evaluation followed
by Berlekamp–Massey gave the following results. The last column gives
the first \(j\) for which \(e_j\) is divisible by the period.

| \(B\) | Recurrence length | Period | First match for \(p=3,11,19\) |
|---:|---:|---:|:---|
| 16 | 221 | 256 | 255, 52, 149 |
| 64 | 884 | 1,024 | 1,023, 820, 149 |

The full replay includes the two-diagonal survivor checks and
took about 1.56 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_section_index.py
~~~
