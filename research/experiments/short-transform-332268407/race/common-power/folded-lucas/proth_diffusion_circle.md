# One multiplicative 54-bit sum for a Proth interval

A sum in a binary field can locate up to two primes among 134,217,729
consecutive positions, with a possible ambiguity resolved by proof tests.
The [replay](proth_diffusion_circle.py) and [archive scan](proth_diffusion_circle.cpp)
compute the full answer on small examples and only the initial term on
the actual interval. Computing the missing term by factor enumeration
took about **122 times as long** as direct Proth tests on the small examples.

## Derivation

Let \(M=332192807,\ Q=2^M,\ D=3Q,\ n_i=1+2Q+Di\).
Use \(L=2^{27}+1=3^4\cdot19\cdot87211\) and the prime \(p=2L+1=268435459\).
Here \(Q\bmod p=43917068\) and \((2+Q^{-1})/3\bmod p=89213809\).
Set \(E=179221650\). For \(45003921=E-L\le i<E\),
\(r=E-i\) takes every value in \([1,L]\) and \(n_i=-Dr\bmod p\).

Work in \(\mathbb F_{2^{54}}\) modulo the irreducible binary polynomial
whose coefficients are the bits of 0x651a0b5d682c53, constant term first.
Its residue \(\gamma=X\) has order L. Two generates the nonzero
residues mod p up to sign. The script checks these orders by prime
divisors of L. Thus
\[
 \chi(\pm2^j\bmod p)=\gamma^j,\qquad\chi(0)=0
\]
is multiplicative. The tags \(\chi(n_i)/\chi(D)=\chi(r)\) run once
over the norm-one circle with conjugation \(z\mapsto\bar z=z^{2^{27}}\).
Their sum is zero by the geometric series. Discrete logs in either
direction use 11,586 baby steps and at most as many giant steps.

Take every product \(xy\) between the smallest and largest \(n_i\)
that is \(1+2Q\bmod D\). Either of the following domains gives the same sum
\[
 S=\sum_{x,y}\chi(x)\chi(y)/\chi(D)
   =\sum_{i:\ n_i\ {\rm prime}}\chi(E-i).
\]

* Use \(1<x<y\) and \(\gcd(x,y)=1\).
  Including \(x=1\), each n has \(2^{\omega(n)-1}\) unordered
  coprime splits by assigning whole prime powers to one side or the other.
* Use squarefree \(x>1,\ x=1\bmod6,\ y=5\bmod6\), in either size order.
  There is a prime factor \(5\bmod6\) since \(n=5\bmod6\).
  Toggling this prime pairs off the squarefree divisors in opposite
  classes, giving the same count including \(x=1\). This version
  puts the squarefree condition on just one operand.

Removing \(x=1\) costs zero over the full interval. The count including
that term is odd precisely for one distinct prime factor. Squares are
impossible modulo three. If \(n=c^a\) with odd \(a>1\), then \(c=1\bmod Q\)
by invertibility of odd powering, so \(n>Q^2\), impossible here.
For the final proof, all numbers are \(17\bmod24\) and the odd part of
\(2+3i\) is smaller than Q. The Proth congruence \(3^{(n-1)/2}=-1\bmod n\)
is sufficient by Proth's theorem and necessary by quadratic reciprocity.

## Choosing a proof test

For a nonzero sum S of two distinct tags u and v, conjugation gives
\(\bar S=1/u+1/v=S/(uv)\). Compute the roots of
\(X^2+SX+S/\bar S\) and require both to have norm one.
A singleton is possible exactly when S has norm one. If both explanations
exist, the pair consists of \(S\omega,S\omega^2\) for a nontrivial cube
root of unity \(\omega\). A zero word implies no hits under the two-hit
promise. Larger sets can alias these cases.

Reject each explanation containing a previously eliminated index.
Test the singleton first, if viable, then one member of the pair if
necessary. One real ambiguous triple of trial survivors has indices
45,003,961, 111,780,989 and 112,444,541. The replay checks all eight
patterns of exclusions at those indices and 27 planted cases at the
prize field size. This tradeoff uses one separable weight for up to
two raw positions. The [63-bit method](proth_diffusion_unitary.md)
can handle three occupied groups.

## What is known on the prize interval

The [28-bit trial archive](proth_cm58wraplogroot.md) leaves 11,648,887
positions with index sum 1,306,014,956,268,448. The initial term over
these survivors is **0x0d84de181a526c**, or 0x1d0595d6734eef before
dividing by \(\chi(D)\). A reverse Horner traversal independently
reproduced the normalized value. The numbers of triples with 0, 1, 2,
3 survivors are 34,072,097, 9,714,629, 923,293 and 29,224 respectively.

To get S from that initial term, add the proper splits with both
operands free of primes through \(Z=2^{28}\). This keeps exactly
the surviving products. Since \(n_i<DZ\), both operands must lie
strictly between Z and D. The smaller-side scan still has a bound
near \(2^{166096418}\). The initial term alone cannot give a proof queue.

Under the [28-bit incidence model](proth_cm58wraplogtags.md), 436
exceptions for perfect powers of \(n_i-1\) leave 11,648,451 clean
positions. Use lower marginal 149 parts per billion on those and
upper marginal 151 on all survivors. Use the same joint lower
factors \(1-\binom j2/(Z-j-1)\) through order 13. Count exactly one
or two clean hits by Bonferroni through 11 exclusions. For one test
remove at most \(3\cdot29224\) pairs from the clean pair count, since
a viable singleton takes priority. The conditional model estimates
are 55.82981352% with one test and 55.82981356% with two. They require
the exact S, concern this snapshot before further exclusions, and
assign no credit for larger sets of primes.

## Reduced validation

The replay covered 2,783 labels, 442 primes, 231 labels with a repeated
factor, and 6,749 proper coprime splits. Direct Proth and FLINT agreed,
both divisor sums matched the prime sum, and all 17 intervals with
at most two hits decoded correctly. In a single-thread run the coprime
scan used 220.352 CPU ms versus 1.812 for direct Proth. Total elapsed
time including the archive, compiling the scanner and controls was 5.30 s.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_circle.py
~~~
