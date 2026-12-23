# Which aggregate bits can identify a signed progression?

The [binary tree](grid_sphere_tree.md) produces one signed coordinate
\(z=1\bmod4\) per leaf. Put \(C=(z-1)/4\) and let \(f_C\) be the
parity of the number of leaves ending there. The first two
[power-of-two queries](grid_translate_family.md) ask for the XOR
of \(f_C\) on the classes
\[
              C=c\,2^{r-2}\bmod2^r,\qquad c=1,3,
              \qquad r=166096393 .
\]
We tested whether the [fast moments](grid_sphere_sections.md) can
determine either answer. Even if the entire small-factor screen is
known, there are two obstructions in the model where each remaining
parity bit can vary freely.

* All moments with index below \(2^r-2^{r-18}\) together still
  leave each answer undetermined. This permits arbitrary shifts
  of the coordinate and 2-adic isometries.
* If querying individual binomial moments of the original \(C\)
  at arbitrary indices, any exact decoder needs at least
  \(2^{3537}\) of them. Even if only positions with a Lucas proof
  available are allowed to vary, the lower bound is \(2^{1179}\).

These statements concern recovery from moment data and sieve
constraints. Further identities obeyed by the actual leaf counts
can add information. In particular the second bound does not apply
to a direct evaluation of a shifted high-index moment or to arbitrary
weights. [Replay](grid_sphere_moments.py)

## An independent calculation of the sharp moment guarantee

The first 1,024 normalized moments force at least **1,168,384**
occupied residues on the whole sphere. This is the largest minimum
weight implied by just this prefix, treating residue parities as
independent unknowns subject to the given moments. To check the
calculation, a [forward implementation](grid_sphere_tree.cpp) keeps
\((U,Y)\), recovers \(Z\) from the norm and writes both children
directly. All 2,048 resulting bins at reduced depth 547 agreed with
the reverse permutation on \((U,Z)\). Direct binary subset counts
gave the moment prefix for the following independent calculation.

Take \(2^k\) binary residue parities and a prefix of their binomial
moments. Put a cost of zero on choosing a zero and one on choosing
a one. Split the unknowns into halves \(L,H\) of length \(t=2^{k-1}\).
The first half of the moment vector is the subset transform of
\(L+H\), and the second half is the transform of \(H\). If at most
\(t\) moments are specified, minimize the cost of either parity for
each pair locally, then recurse on \(L+H\). If more are specified,
recover \(L+H\) by the self-inverse transform. For each choice of
\(H\) the left bit is forced, so combine the costs and recurse on
\(H\). This exact minimization ends with independent scalar choices.

For \(m=8192h+3619\), the first \(m\) moments vanish and 1,024 more
are given. Above bit 12, every set bit of \(h\) forces equal halves,
doubling the cost of each one. A clear bit above bit 12 permits
putting the whole weight in one half. This leaves a problem of size
8,192 with 4,643 specified moments. Its minimum is 2,282, multiplied
by \(2^9\) from the nine set bits. This agrees with the constructive
lower bound from two masks in the [period proof](grid_sphere_sections.md).

## An explicit change invisible to the low moments

For a nonnegative index \(d\), the moment is
\[
                 M_d=\sum_C f_C\binom{C}{d}\pmod2 .
\]
The coefficient of \(X^d\) in \((1+X)^C\) is defined also for negative
\(C\). If \(d<2^r\) this coefficient depends only on \(C\bmod2^r\).
It is one precisely when every set bit of \(d\) occurs in \(C\).

Take \(e=332192841\), \(b=27\) and the coordinates
\[
 C=i\,2^{r-18},\qquad z=1+i\,2^{r-16},\qquad n=2^e-z^2 .
\]
For every residue of \(i\bmod2^{18}\) we found a positive \(i\)
giving \(3\nmid z\) and no divisor of \(n\) among primes through
65,535. All these numbers exceed \(2^{e-1}\) since \(i<2^{25}\).
Taking \(r'=r-16+v_2(i)\), \(b'=b+16-v_2(i)\) and
\(j'=i/2^{v_2(i)}\) gives \(r'\ge2b'+2,\ b'\ge1\). The
[Lucas certificate](grid_sphere_lucas.md) is available throughout.

The first sieve used the two roots at primes \(p=\pm1\bmod8\),
\[
                   i=\pm 2^{b+16}\sqrt{2}-2^{16-r}\pmod p,
\]
and the one forbidden class modulo three. The independent check
took square roots of \(2^e\bmod p\) and used positive exponents
to invert the stride. Every selected label avoided every such
progression. The largest index was 21,458,370 and the largest
quotient by \(2^{18}\) was 81. The SHA-256 digest in residue order
as little-endian unsigned 32-bit integers is
~~~text
6e2c6a83cca3814ef2eaef6a81cea2bd767d4bb39ed24bd3b3ee494568a28efb
~~~

Toggle the formal parity bit at all 262,144 positions. The target
classes contain exactly one toggle each, at \(j=9\) and \(j=75\).
The low \(r-18\) bits of \(C\) coincide on this set, while the
next 18 bits run over every assignment once. Any moment missing
one of those 18 bits sees an even number of toggles. The smallest
index containing them all is \(2^r-2^{r-18}\).
A 2-adic isometry preserves these two properties because it
preserves pairwise congruences at both precisions. This includes
translation, multiplication by an odd unit and the coordinate
\(\log_5(1+4C)\), since \(v_2(5^a-1)=2+v_2(a)\) for nonzero
integers \(a\). The same toggles work for all such coordinate
changes simultaneously.

For independent toggles of the two answers, restrict the construction
to representatives with bit \(r-1\) of \(C\) fixed at either zero or
one. Each half has all \(2^{17}\) assignments to the preceding 17
bits, and contains exactly one target. Thus even with every index
below \(2^{r-1}-2^{r-18}\), all four answer pairs remain possible
in the formal model. The shorter cutoff never reads bit \(r-1\), so
the argument still holds after any of the indicated isometries.

## An arbitrary sparse collection of moments

Use \(j=729\) for the first query and \(j=731\) for the other.
Both pass direct reduction by every prime through 65,535. Let
\[
 D=3\!\!\!\prod_{\substack{p\le65535,\ p\ {\rm prime}\\p=\pm1\bmod8}}\!\!\!p,
 \qquad w=46957,\qquad s=\lfloor(r-2)/w\rfloor=3537 .
\]
The product has 3,263 prime factors besides three and bit length
\(w\). Choose independent bits \(x_0,\ldots,x_{s-1}\), and use
\[
                C=j\,2^{r-2}+D\sum_{a=0}^{s-1}x_a\,2^{wa}.
\]
The blocks are disjoint and entirely below bit \(r-2\).
All these \(z=1+4C\) are below \(2^{r+10}\). The change in \(z\)
is a multiple of \(D\), so the tests at three and at every possible
small divisor are unchanged. At any other odd prime through 65,535,
two is a nonsquare and \(e\) is odd, excluding divisibility.
Only the all-zero assignment belongs to the target class.

Each individual binomial mask on this cube is zero or a single
Boolean monomial \(\prod_{a\in A}x_a\). This follows immediately
from the disjoint bits. The indicator of the all-zero assignment
is \(\prod_a(1+x_a)\), which contains every one of the \(2^s\)
monomials in its unique multilinear expansion. For an explicit
indistinguishability argument, if the monomial on \(A\) was omitted,
toggle the parities at every assignment supported in \(A\). The
sum of the monomial on \(B\) over that subcube is odd exactly if
\(B=A\). The target flips while the answers received stay fixed.
This also applies to adaptive queries on any transcript.

To retain a Lucas proof everywhere put
\(g=\lfloor(r-2b-2)/3\rfloor=55365445\). Start the blocks at bit
\(r-2-g\) and use \(\lfloor g/w\rfloor=1179\) of them. Then
\(r'=v_2(z-1)\ge r-g\) and \(b'=b+r-r'\le b+g\).
As \(r-g\ge2(b+g)+2\), the same certificate applies to every
position. All labels still have the required digit length.

The small replay checked the first changed index 4,032 on a
64-element set with five coordinate shifts. It also enumerated all
256 pairings of monomials and toggled subcubes in four variables.
The witness construction and checks took about 0.13 CPU seconds
on one low-priority thread, before the independent histogram replay.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_moments.py
~~~
