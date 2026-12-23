# Grouping signed diffusion by its final change of branch

For \(n=1+29\cdot 2^{332192807}\), a table of residues certifies
that all groups with their last use of the third branch in positions
1 through 83,048,201 have zero total coefficient. A separate bound
eliminates every path whose first 124,572,303 steps avoid that branch.
The remaining groups can still carry the answer. The prime controls
at \(r=12,45\) each require more than one use of the third branch.

[Last-branch replay](proth_diffusion_runs.py) ·
[Two-run replay](proth_diffusion_two_runs.py) ·
[Original transfer](proth_diffusion_ordered.md)

## Folding the final run

Write \(n=1+4d4^r\), \(d\) positive, even and nonsquare. Start
at \((1,0,4)\) at level 1. For \(P=p-2q+s\) call the three children
\[
 D_0=(p,2q,4s),\qquad D_1=(P,2|q-s|,4s),\qquad
 D_2=(P,2|q-p|,4p).
\]
The first two have sign \(+1\). Call \(D_2\), with sign \(-1\),
a reset. At level \(k\), \(ps-q^2=4^k\), \(p\) is odd, \(q\)
even, \(4\mid s\), and \(0<p,s\le4^k\). The bounds follow by
induction from \(P\le p+s\) and positive definiteness.

Suppose the last reset occurs at position \(k\), from level \(k\)
to \(k+1\). Put \(R=2^k,\ M=2^{r-k-1}\), \(a_0=|q-p|\).
The \(M\) continuations through the remaining two branches have
final states
\[
   \left((R^2+t^2)/p,\ 2Mt,\ 4M^2p\right).
\]
In particular the exact valuation of the final third entry is
\(2(r-k)\). This gives an independent way to check each group
against explicit expansion. The no-reset group has valuation \(2r\).

At \(M=1\), \(t=a_0\). Doubling the suffix scale sends \(t\)
to \(t\) and \(|2Mp-t|\). The resulting multiset has a closed form.

* For \(a_0>Mp\) it is \(|a_0-2pj|,\ 0\le j<M\).
* For \(a_0<Mp,\ M\ge2\) it consists of the two classes
  \(t\equiv\pm a_0\bmod 2p,\ 0<t<Mp\), retaining duplicates.
* At \(M=1,\ a_0=p\), count the endpoint once.

For the first formula, all subtractions before the final fold
can be kept on the same side of zero, generating the binary digits
of \(j\). For the second, if \(a_0<Mp/2\), reflect the previous
two classes about \(Mp/2\). Otherwise use the previous absolute
list \(|a_0-2pj|\), \(0\le j<M/2\). These signed arguments
are all in \((-Mp,Mp)\). For each such argument the reflection
adds the absolute value of its translate by \(+Mp\) or \(-Mp\)
into the opposite half of that interval. Together they exhaust
the \(M\) consecutive representatives of \(a_0\bmod 2p\) there.
At \(M=2\) the initial pair is \(a_0,2p-a_0\). The parity of
\(a_0\) rules out equality with \(Mp\) for even \(M\).

### Cancellation before a square test

Define the reference start \(a_* = |(q\bmod 2p)-p|\).
For every state with \(q\le(M+1)p\), the reference suffix and
actual suffix agree as multisets. All prefixes with the same \(p\)
and \(q\) up to sign modulo \(2p\) have the same reference.

At each level, the two siblings \(D_1,D_2\) have equal first
coordinate and their middles agree up to sign modulo \(2P\) since
\(2(s-q)+2(p-q)=2P\). They have opposite weights. The direct
child \(D_0\) preserves this equivalence. Induction leaves only
the class \((1,0)\) with weight one. Consequently each last-reset
group equals minus the reference for \(p=1\), plus the weighted
reference-minus-actual differences at \(q>(M+1)p\). This is an
identity of signed sums, so working modulo four is valid.

For seed \(AC+B^2=d,\ AC>0\) the hit condition becomes
\[
 (At+2MpB)^2=4dM^2p^2+Ap-R^2A^2 .
\]
The right side is shared over all prefixes with the same \(k,p\)
and all seed middles for that \(A\). Only odd \(A\) can occur.
Check the two square roots for integral positive \(t\), then use
the suffix multiplicities and the sign of \(A\).

### The actual exponent

Since \(s\le R^2\),
\[
 q/p\le R\sqrt{p-1}/p\le R/2.
\]
For \(k\le r/2\) we have \(R/2\le M\), so no boundary difference
survives. At \(d=58,\ r=166096402\) even the \(p=1\) reference
vanishes for **every** \(k\). Its radicand is
\[
 58\cdot4^{r-k}+A-4^kA^2.
\]
An odd square requires \(A=1\bmod8\) at \(k\ge2\), or
\(A=5\bmod8\) at \(k=1\). For each prime below, \(4^{120}=1\)
modulo that prime. Starting with the 24 signed odd leads of
the 144 seed triples, the mod-eight restriction leaves 726
pairs of a lead and a position class, including the exception.

| Prime | 3 | 5 | 7 | 11 | 13 | 17 | 31 | 41 | 61 | 97 | 151 | 241 | 257 | 331 | 673 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Pairs left | 604 | 302 | 161 | 124 | 80 | 56 | 38 | 26 | 18 | 11 | 5 | 1 | 1 | 1 | 0 |

The first pass enumerated all quadratic residues, including zero.
A second implementation enumerated signed divisors independently
and used Euler's criterion for \(k=1,\ldots,121\) so the regular
class \(k=1\bmod120\) also occurs. Both checks exclude every pair.
Thus only boundary differences with \(k>83,048,201\) remain among
the groups with at least one reset.

## A second bound from the other end

After avoiding \(D_2\) to level \(i\), the state is the Gram
matrix of \(u=(1,z),v=(0,2^i)\) with even \(0\le z\le2^{i-1}\).
Any following \(\ell=r-i\) steps transform the rows by an integer
matrix \(G\) with determinant of magnitude \(2^\ell\). Each step
uses either \(u\) or \(u-v\) for the new first vector and doubles
one of the old vectors for the second, with a sign chosen for
nonnegative middle. Its maximum absolute row sum is two.

Write
\[
 G^\mathsf T\begin{pmatrix}A&B\\B&-C\end{pmatrix}G
 =\begin{pmatrix}E&F\\F&-H\end{pmatrix}.
\]
Then \(EH+F^2=d4^\ell\). The two entries \(x,y\) in the first
column of \(G\) have absolute value at most \(2^\ell\).
For positive \(A,C\), completing the square gives
\(-dy^2/A\le E=Ax^2+2Bxy-Cy^2\le dx^2/C\).
Negate the form for negative \(A,C\). Hence \(|E|\le d4^\ell\)
for an arbitrary suffix. The gap equation now forces
\[
             (Ez+2^iF)^2=d4^r-E(E-1).
\]
At the actual exponent the [previously computed integer square-root
remainder](proth_diffusion_cycles.md) has 166,096,405 bits.
For \(\ell\le41,524,098\) the subtracted number is nonnegative
and at most \(3422\cdot 2^{4\ell}<2^{166096404}\), smaller than
the remainder. This excludes every such path individually,
including the no-reset path family. The replay uses the recorded
remainder bit length. It does not repeat the large square root.

## Exactly one reset, summed in either direction

At the reset from \(k\), set \(p=1+z^2,\ q=Rz\).
Use signed final middle \(2M(q-wp)\), allowing both signs of
\(B\). The \(M\) addresses are consecutive odd \(w\). At \(M=1\)
use just \(w=1\). Outside the reference range take \(1,3,\ldots,
2M-1\). Inside it take \(|q-wp|<Mp\). This is the preceding
multiset with its signs restored. In all cases \(|w|<2M\).

Set \(K=Aw-2MB,\ D=4dM^2,\ E=(K^2-D)/A\). The equation is
\[
 (K^2-D)(1+z^2)-2ARzK+A^2R^2=A .
\]
For fixed \(z\) this gives the original square test and recovers
\(K\). For fixed \(K\) it gives
\((Ez-RK)^2=d4^r-E(E-1)\). The address is determined by
\(w=K/A\bmod 2M\) in its interval, since \(A\) is odd.
Recover \(B=(Aw-K)/(2M)\), check the seed and check the original
equation. The replay counts distinct addresses for each folded
initial \(z\). A nonzero signed sum would also require the two
initial paths at interior \(z\), versus one at the endpoints.

If \(M<\lfloor\sqrt R\rfloor\), scan \(|K|\le2M(|A|+\lfloor
\sqrt d\rfloor)\). Otherwise scan \(z\) through \(\lfloor\sqrt
R\rfloor\). For larger \(z\), the triangle inequality applied to
\[
       K^2+(Kz-AR)^2=D(1+z^2)+A
\]
puts \(|K|\) within \(|A|R/\lfloor\sqrt R\rfloor+\sqrt d\)
of \(\sqrt D\). Indeed translating by \((0,AR)\) changes length
by at most \(|A|R\), and \(|\sqrt{D+A/(1+z^2)}-\sqrt D|\le
\sqrt d\). The resulting bound is \(O_d(\min(M,\sqrt R))\)
tests per split. The maximum grows as \(2^{(r-1)/3}\).

### Controls and actual cost

The suffix formulas matched 7,494 multisets with 78,687 literal
paths, including 1,329 multisets outside the reference range.
The signed sum matched 206 separate last-reset groups and 47
direct circle counts. At \(r=5,d=58\) the two points cancel. At
\(385025=5^2\cdot15401\) three raw points include only two
primitive ones. The raw parity cannot certify primality on its own.

| \(r\) for \(d=58\) | States mod four | Distinct final \(s\) | Raw points | Coefficient mod four |
|---:|---:|---:|---:|---:|
| 5 | 25 | 9 | 2 | 0 |
| 7 | 135 | 39 | 2 | 0 |
| 10 | 1,553 | 429 | 0 | 0 |
| 11 | 3,431 | 959 | 2 | 0 |
| 12 | 7,491 | 2,110 | 1 | 2 |
| 14 | 35,007 | 10,093 | 0 | 0 |

The two-run addresses matched 34,425 literal paths and 252
complete small splits including 59 hits. At \(r=45\), one reset
has \(44\cdot2^{43}=387,028,092,977,152\) literal words.
Nine split positions were eliminated by the remainder bound.
The search used 237,462 low-coordinate and 3,729,148 other
discriminant checks, finding zero hits in 0.784 CPU seconds.
Those counts refer to a partial transfer. The full prime test
is very cheap at this size.

An independent check uses the unique circle point of a known
prime, verified by Proth's theorem and FLINT. Because \(E\) is
odd, the signed odd coordinate \(X=2E-1\) is fixed by \(X=1\bmod4\).
For each \(k\) and \(T=\pm Y/2\), solve \(z=T/E\bmod R\) in the
allowed interval. Then \(K=(Ez-T)/R\) and \(A=(K^2-D)/E\).
This bypasses the address intervals and both search windows.

| \(r\) | Signed point \((X,Y)\) | Possible addresses | Smallest \(\lvert A\rvert\) |
|---:|---:|---:|---:|
| 12 | \((23513,57788)\) | 13 | 61 |
| 45 | \((525975762176665,102720916647412)\) | 46 | 569,845,517,549 |

Both exceed 58. The primes require multiple resets, and the
inverse lifts of their known points give paths with 4 and 15
resets respectively. Such lifts are witnesses before collecting
signed terms. For instance at \(r=12\) both inverse lifts end
with a reset at position 9 while the collected nonzero group is
at 10. Other signed paths cancel across the representations.

At prize size the explicit two-run code already requires
\(2^{55365465}+1\) iterations for the single choice \(k=110730934\)
and \(A=1\). Here \(M=\sqrt R=2^{55365467}\), the remainder
bound cannot discard the split, and \(z\) runs from zero to
\(\sqrt R\) in steps of four. This lower bound applies to this
implementation. Even a free answer for every one-reset group
would leave the multiple-reset contribution unresolved.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_runs.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_two_runs.py
~~~

On one low-priority M4 thread the runs took 0.711 and 1.093
CPU seconds inside the scripts, 0.96 and 1.20 seconds elapsed,
and 52,723,712 and 34,996,224 bytes peak RSS. No GPU or Colab
time. The work removes internal terms and excludes zero additional
candidates. The Mersenne 50% baseline remains 110,663 T4 GPU-years.
