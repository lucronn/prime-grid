# A finite rank bound for the actual disk marks

A uniform exact binary recurrence must handle a matrix of rank
greater than \(2^{2{,}000{,}000}\) even when its inputs are restricted
to 100-million-digit integers congruent to 17 modulo 240 that pass
the [full trial screen](grid_parallel_pelldisk.md#what-the-parity-and-the-sieve-tell-us).
This holds for the prime indicator and for the actual representation
parity. It also holds for every prefix of at least 48 scales, including
the [shortened scale polynomial](grid_parallel_pelldiskprune.md).
The bound uses values of those functions on integers. It allows all
cancellations among scales.

The same bound applies to the XOR over a grid with the original step
and length when its starting value varies as specified below. The
[chosen CRT progression](grid_parallel_pelldisk.md) has only one start.
A calculation using that particular shift, a nonlinear algorithm or
a predictor that permits errors lies outside this result.

[Constant checks and explicit reduced minors](grid_parallel_pelldiskuniform.py) ·
[Related construction on a different affine family](grid_affine_rank.md) ·
[Formal reverse transform bound](grid_parallel_pelldiskreversebound.md)

## The functions and the split

Set
\[
 m=332192808,\quad B=2^m,\quad D=15B,\quad T=71582789,\qquad
 R=2^{220000000}.
\]
Read a start as \(N=Rx+z,\ 0\le z<R\). For the first result restrict
to \(B\le N<2B\), an interval entirely inside the 100-million-digit
range. For any scale set S containing \(0,\ldots,47\), let
\[
 p_S(N)=[q^N]\Delta(q)
       \left(\sum_{j\in S}\Delta(q)^{4^j}\right)^8,\qquad
 \Delta(q)=\sum_{a>0,\ a\ {\rm odd}}q^{a^2}.
\]
This is the parity of positive representations \(N=a^2+8y^2\)
with \(v_2(y)\in S\). Write f for either this function or the prime
indicator, optionally returning zero whenever a prime through T
divides the input. For the pooled result put
\[
                  F(N)=\bigoplus_{j=0}^{T-1}f(N+jD).
\]
It suffices for F to be defined on starts congruent to 17 modulo 240
in \([B,2B)\) and \([16B,17B)\), allowing the optional trial check
inside the sum.

Let \(A_f=(f(Rx+z))_{x,z}\) and likewise for F. Values outside the
specified domains may be arbitrary. The explicit minor construction
below gives
\[
     \operatorname{rank}(A_f)>2^{2000006},\qquad
     \operatorname{rank}(A_F)>2^{2000005}
\]
over every field, with bits embedded as 0 and 1. For the second
inequality at least one of the two intervals alone suffices.

An exact sum of d products of a function of x and a function of z
has rank at most d. The same applies to a one-pass linear digit
recurrence whose state at the split has dimension d, and to a
deterministic finite automaton with d states: the two blocks factor
through the state boundary in either reading direction. For a binary
diagonal of a rational series \(P/Q\) over \(\mathbf F_2\) with
\(Q(0)=1\), taking a digit section replaces the numerator by that
section of \(P Q\) since \(Q(X)^2=Q(X^2)\). If the numerator and
denominator degrees in variable i are at most \(d_i\), every
numerator stays in the same space of dimension
\(\prod_i(1+d_i)\). This dimension must meet the corresponding
rank bound for an exact uniform diagonal rule.

## Enough primes on the diagonal

Select primes in \([B,2B)\) in the class
\[
       N\equiv17\bmod240,\qquad N\equiv7-TD\equiv37\bmod49 .
\]
The modulus is 11,760, with totient 2,688. The explicit progression
bound at B and \(2B\), with constant \(1/160\), gives
\[
 \theta(2B;11760,a)-\theta(B;11760,a)>
 B\left(\frac1{2688}-\frac3{160\log B}\right)>B/2^{13}.
\]
Here \(\log B>2^{27}\), \(\log(2B)<2^{28}\), and both endpoints
exceed \(8\cdot10^9\). Thus there are more than \(B/2^{41}\) primes.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

Each prime has a unique positive representation \(a^2+8y^2\):
in the norm-Euclidean ring \(\mathbf Z[\sqrt{-2}]\) it splits,
and the second coordinate of its norm representation is even since
the prime is one modulo eight. The [representation argument](grid_parallel_pelldisklog.md#compressing-the-marks)
also gives the parity interpretation. Discard primes with \(2^{48}\mid y\).
All such pairs number at most
\(\sqrt{2B}\sqrt{2B/8}/2^{48}<B/2^{48}\).
More than \(B/2^{42}\) good primes remain. They give ones for
every allowed S and for primality.

## A matching with all crossings screened

Let P be the product of the odd primes through T times an extra
factor seven. Then \(15\cdot49\mid P\). The prime counts through
\(T,2^{26},2^{25}\) are 4,205,683, 3,957,809 and 2,063,689.
Bounding each prime by \(2^{27}\), saving one bit at each smaller
cutoff and allowing three bits for the extra seven gives
\(P<2^{107531946}\).
Take the first \(k=2{,}000{,}050\) primes r above T congruent to
5 or 7 modulo 8. The last is 145,516,669. With \(Q=\prod_r r^2\),
\[
 Q<2^{112002800}<B/R,\qquad PQ<R .
\]

Choose a uniform residue C modulo P. Independently for each r choose
a uniform ordered pair \((U_0,U_1)\bmod r^2\) distinct modulo r.
Retain a good prime \(Rx+z\) when \(z=C\bmod P\) and at every r
there is a bit \(v_r\) with
\[
       z=U_{v_r},\qquad Rx=r-U_{1-v_r}\pmod {r^2}.
\]
For each prime exactly two pairs work at each r. The two required
entries are distinct modulo r since \(r\nmid N\). Thus the expected
number retained exceeds
\[
 \frac{B}{2^{42}P}
       \prod_r\frac{2}{r^2(r^2-r)}
    >\frac{B\,2^{k-42}}{P Q^2}.
\]
For a fixed signature \(v=(v_r)\) the suffix occupies one residue
modulo PQ and the prefix one modulo Q. By the interval lengths there
are at most \(2R/(PQ)\) possible suffixes and \(2B/(RQ)\) prefixes.
Consequently some choice retains more than \(2^{k-44}\) distinct
signatures. Pick one prime \(Rx_i+z_i\) per signature.

Every crossing \(N_{ij}=Rx_i+z_j\) agrees with the diagonal prime
\(N_{ii}\) modulo P and modulo 16. Thus all entries pass the entire
trial screen, retain the required class modulo 240, and satisfy
\(N_{ij}+TD=7\bmod49\). For \(i\ne j\), any tag r at which the two
signatures differ gives \(N_{ij}=r\bmod r^2\). Since \(-2\) is a
quadratic nonresidue there, an \(a^2+8y^2\) divisible by r must
be divisible by \(r^2\). The crossing is composite and has no
representation on any scale. This proves the simultaneous identity
minor for f.

Finally, both 7 and the tags are inert in the same norm ring, so
\(f(N_{ij}+TD)=0\). The two adjacent XORs satisfy
\[
 F(N_{ij})\oplus F(N_{ij}+D)=f(N_{ij}).
\]
Over an arbitrary field the ordinary difference of the two matrices
is diagonal with entries \(1\) or \(-1\). Because \(R\mid D\), the
second matrix simply shifts the row indices. At least one of the
two matrices has rank at least half the size of the minor.

## Reduced checks

The replay exhausts the pair choices at tags 5 and 7. For a two-row
minor at \(B=2^{28}\) it enumerates positive representations directly
at all 24 labels in the two shifted windows, counting shared labels
once per crossing. Both prime XOR matrices have rank one. For a
16-row minor at \(B=2^{120}\), explicit CRT pairs at four tags and
a search along their progressions gave 16 prime diagonal entries.
All 1,536 primality flags were checked by FLINT and the two prime
XOR matrices had ranks 16 and 13. Both examples use length five.
The constants and controls took about half a CPU second on one
low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskuniform.py
~~~
