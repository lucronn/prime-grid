# Counting the prime orientations of one Gaussian norm

All **16,777,216** choices in this family give distinct **100,000,825-digit**
integers. Trial division below \(2^{26}\) ruled out 7,980,069 and left
**8,797,147 unresolved**. One common elliptic recurrence works for any
subset. Given the terminal gcd, one 30-bit residue counts all prime hits
and one 70-bit residue also identifies a singleton.

The proof below prices the remaining calculation. In the independent
density scenario the 50% batch needs 4,972,381 labels. Writing even
one full common residue at each recurrence step costs over 1.76
device-years at 320 GB/s, allowing maximal common-factor storage.
Using the ordinary product instead costs about 6,775 device-years for
those writes. The full-size terminal gcd remains unevaluated.

[Replay](grid_affine_word_twist_witness.py) ·
[Base-three test for powered norms](grid_affine_word_twist_proof.md) ·
[Earlier elliptic recurrence and seed](grid_gaussian_shared.md)

## Construction

Use the 24 split rational primes in the replay, from 6,389 to 320,153.
For each \(p_j\) choose \(a_j=x_j+iy_j\) of norm \(p_j\) with positive odd
real and positive even imaginary coordinates. A set bit chooses \(a_j\)
and a clear bit its conjugate, with the least significant bit first.
Write \(z\) for their product and \(P=|z|^2=\prod p_j\). Set
\[
 m=2^{11},\quad k=80900,\quad h=km=165683200,\quad F=2^h,
 \quad C=P^m,\quad \alpha=1+iF z^m,\quad N=|\alpha|^2 .
\]
In particular \(F>16C\). Interval logarithms give
\(\log_{10}(F^2 C)=100000824.30667\ldots\) and
\(\log_2(F^2 C)=332195547.77623\ldots\).
The relative correction from \(1-2F\operatorname{Im}(z^m)\) is below
\(2^{-100}\). All labels have 332,195,548 bits.

The prime list was selected to make \(a_j^m\) real modulo
\(Q=31\cdot8191\cdot131071=33281679391\), followed by the period and
injectivity checks below. Each check uses direct Gaussian powering.
As \(3,5\nmid P\), \(w=2^k z\) is a unit modulo both 3 and 5.
The unit groups in \(\mathbb F_9\) and
\(\mathbb F_5\times\mathbb F_5\) have exponents 8 and 4, respectively.
Thus \(w^m=1\) in both rings and \(N=2\bmod15\). Also \(N=1\bmod8\).

## Common elliptic decision

Apply the [elliptic proof](grid_gaussian_shared.md#the-elliptic-test)
with its \(W=1\) and its odd Gaussian factor equal to \(i z^m\).
The sign choices can change both coordinates of this factor. Only
its norm C and the displayed congruences are needed. Here is the
argument including the exclusion for nonprimitive coordinates.

Put \(G=F/2\), \(a=-\operatorname{Im}(z^m)\), so that
\(N=1+4Ga+4G^2C\). We have \(|a|\le\sqrt C\) and equality cannot occur
because \(z^m\) cannot be purely imaginary. Indeed \(z/\bar z\)
would then be a root of unity, contrary to its Gaussian factorization.
If a proper divisor were 1 modulo G, write
\(N=(1+Gu)(1+Gv)\) with \(u,v>0\). For some integer t,
\[
 u+v=4a+Gt,\qquad uv=4C-t.
\]
Negative t makes the sum negative. Positive t gives \(u+v>uv+1\)
because \(G>8C\) and C is large. At zero t the sum is less than
\(2\sqrt{uv}\). Thus every prime divisor that is 1 modulo G equals N.

Use \(E:y^2=x^3-225x\), \(B=(60,450)\) and \(T=(0,0)\).
For every prime q dividing N,
\[
                    [FC/2]B=T\bmod q \quad\Longleftrightarrow\quad q=N .
\]
At a prime N choose i so that \(\alpha=0\) in the field. Frobenius
on E equals \([\alpha]\). As in the linked proof, the degree and
zero differential determine this up to a unit. The rational two-torsion
and a rational point of order four with abscissa \(15i\) fix that unit,
since 15 is a square and \(\alpha=1\bmod4\).
Thus \([FC]\) kills the whole rational group and its two-primary
part is \(E[F]\). The point B has two-part of order F because
\(x(B)-15=45\) is nonsquare, excluding a double. Also \(x(B)=60\)
is square, placing B in the rational image of \([1+i]\) by the
explicit preimage in the linked proof. The terminal multiple is
therefore the nonzero point of \([1+i]E[2]\), namely T.

Conversely, a pass at q gives \(R=[C]B\) of order F. As T is a
double, the duplication formula makes \(-1\) a square at q.
For any relation \([u+iv]R=O\), extract the common two-part
\(2^d\) of u and v. Composing with the conjugate of the remaining
multiplier shows \(d\ge h-1\), since the remaining norm has
2-adic valuation at most one. Thus \(2R,2iR\) generate the full
G-torsion over the field, and the Weil pairing gives \(q=1\bmod G\).
The divisor exclusion applies even if both coordinates of
\(\alpha\) vanish modulo q.

Compute \(X/Z=x([C]B)/15\) by the earlier projective ladder. Starting
with \(U=X^2-Z^2,\ V=X^2+Z^2\), iterate
\[
                (U,V)\ \longmapsto\ (V^2,\,2U^2-V^2)
\]
for \(2h-4=331366396\) steps. The resulting V vanishes at q exactly
when the terminal point is T. For any selected labels I,
\[
 D=\gcd\left(V,\prod_{t\in I}N_t\right)
       =\prod_{\substack{t\in I\\N_t\ {\rm prime}}} N_t .
\]
A prime hit cannot divide any other label by the same exclusion.
The lcm of the labels is equally sufficient. The odd scalar C has
829,148 bits, compared with 48,406,877 in the earlier family. The
earlier family used fewer subsequent steps, 235,383,018.

The same seed also works for the [two-arm grid](grid_affine_word_twist.md).
Use the lcm of its odd norms \(P_t^m\) in place of C in the scalar
multiplication. This adds an odd multiple at a prime, which preserves
T. The inequality for each divisor exclusion uses the individual
\(P_t^m\). Taking a fixed P here removes the large lcm from preparation.

## Reading a count and a position

Each label has the common residue \(1+F^2 C\) modulo Q.
The following periods were checked by enumerating the powers of
these small residues from one until the first return.

| Modulus | Common residue | Period |
|---:|---:|---:|
| 8,191 | 5,201 | 4,095 |
| 131,071 | 123,576 | 26,214 |

The least common multiple is 35,782,110, above the number of labels.
Thus \(D\bmod1073602561\) uniquely gives the count. Two short tables
and a search through the count range in steps of 4,095 suffice.

For the position write \(a_j^m=A_j+iQB_j\bmod Q^2\).
With \(\epsilon_j=1\) for a set bit and \(-1\) otherwise,
\[
 N=1+F^2 C-2Q\left(F\prod_j A_j\right)
                 \sum_j \epsilon_j B_j/A_j \pmod{Q^2}.
\]
Every \(A_j\) is a unit modulo Q. If the count is one then D is that
N, so subtract D from the common center, reduce modulo \(Q^2\),
divide by Q, and divide by \(2F\prod A_j\) modulo Q. The result is
the signed sum. Use two lists of 4,096 sums to locate the address.

To verify uniqueness exhaustively, a collision gives a nonzero
relation with coefficients in \(\{-1,0,1\}\) after dividing by two.
The two lists of \(3^{12}=531441\) ternary sums intersect only at
zero, which occurs once on each side. This also proves distinctness
of all raw labels. A direct Gaussian evaluation at address 0xABCDEF
gave 557465224882698025810 modulo \(Q^2\) and decoded correctly.
A larger count permits queries on subsets. Computing these few
bits of D directly, without full-width recurrence states, remains
the missing step.

## Screen and controls

There are 952 eligible split primes \(q=1\bmod4m\) and 1,919 eligible
inert primes \(q=-1\bmod2m\) below \(2^{26}\). Independent primality
tests on every progression entry reproduced both lists. At inert q
the necessary condition \(2^{2k}P=(-1)^{(q+1)/(2m)}\bmod q\) never
held. See the [local derivation](grid_affine_word_twist_density.md).

For split q use one embedding \(i=I\) and put \(r=I/F\).
Match the two 12-bit halves when the product of their m-th powers is
r or \(rF^2 C\) modulo q. The second value accounts for the opposite
embedding, since the m-th powers for conjugate orientations multiply
to C. A separate Gaussian calculation checked every one of the
10,671,463 matches including repeats. Eight fixed locations were
also checked directly against all split primes until a divisor or
the end of the list. The mask SHA-256 is
977f4ded182c079e55ad486ef941c23703f39209961b118d7911df013fe2d2a1.

For reduced tests use 13, 29, 37 as the three arm norms, \(m=8\),
and \(k=15,\ldots,55\). All 41 elliptic gcds agreed with independent
Euler and FLINT decisions on all 328 labels, including four with
nonprimitive coordinates. There were seven primes and two batches
with multiple hits. The count modulo 35 and singleton address modulo
441 worked in these controls. At \(k=27\) the hits were positions
0 and 6 and the count residue was four. One run of the complete
replay took 1.98 low-priority CPU seconds.

## Minimum conventional residue width

Assume any K labels from the full grid. Fix the upper \(24-f\) bits
to get a block of at least \(s=\lceil K/2^{24-f}\rceil\) labels.
Let \(P_f\) be the product of the first f arm norms and \(b=332195547\).
Their rational lcm has log base two greater than
\[
        sb/2-(m/2)\,3^{f-1}\operatorname{bitlength}(P_f).
\]

For each odd rational prime q choose a Gaussian prime above q that
maximizes the sum of its valuations in the selected \(\alpha_t\).
This captures at least half of the total q-adic valuation of the
rational norms. At a split prime the two sums add to that total, and
at an inert prime taking the norm doubles its valuation. Keep the
largest individual valuation as the contribution to the lcm and
choose its label as the anchor. Every other positive valuation e
forces a congruence modulo the e-th power of that Gaussian prime.

If the anchor and the other label differ on nonempty bit set S, write
their products as \(AB,\bar A B\) where A contains the anchor's signed
factors in S. Their Gaussian difference is
\(-2F B^m\operatorname{Im}(A^m)\). The factor \(2F B^m\) is a unit at
the chosen prime since the anchor has \(\alpha=0\) there. Thus
\(q^e\mid\operatorname{Im}(A^m)\) in the rational integers. This
imaginary part is nonzero by unique factorization of A and its
conjugate. For each q there is at most one other label per S.
Pooling over q therefore costs at most the sum of the log magnitudes
of these integers over S and the \(2^{|S|-1}\) sign choices up to
conjugation. Since \(|A|^2=\prod_{j\in S}p_j\), each \(\log_2 p_j\)
has total weight \((m/2)3^{f-1}\). This proves the bound.

Assume the generic per-label rate \(p=e^\gamma\,26/b\), independent
for the 50% scenario. This gives 70.66% for the entire survivor set.
The union bound uses only that marginal ceiling. Each time below
charges one packed lcm-width write per update at 320 GB/s, with
365.25 days per year. An ordinary state uses two such residues.

| Batch | Labels | f | Minimum GB | Minimum device-years |
|---|---:|---:|---:|---:|
| Raw | 16,777,216 | 17 | 1,167.53 | 38.31 |
| Screened | 8,797,147 | 16 | 228.59 | 7.50 |
| Independent 50% | 4,972,381 | 14 | 53.88 | 1.768 |
| Union bound for 50% | 3,586,815 | 14 | 25.79 | 0.846 |

Splitting into smaller batches cannot reduce the sum of lcm widths
below the bound for their union. These costs omit arithmetic, initial
scalar multiplication, reads, gcd and verification. They cover only
the materialized residue chain. The statistical assumptions and
the full-size timing remain unverified.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_twist_witness.py
~~~
