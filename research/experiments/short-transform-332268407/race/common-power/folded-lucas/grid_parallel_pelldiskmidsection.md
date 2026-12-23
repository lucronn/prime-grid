# Common binary sections of the quadratic masks

The [quadratic progression](grid_parallel_pelldiskmidnine.md#computing-requested-bits)
has a fixed extraction formula for every subset of the 134,217,728
labels. After one common projection, each label specifies a **58-bit
address** and a **31-bit shift**. Two runs of the same even-coefficient
operator do the remaining extraction. The [replay](grid_parallel_pelldiskmidsection.py)
verified the formula on 260 reduced masks.

On a dyadic arithmetic progression, summing unshifted projections
really does reduce to one coarser projection. The required shifts
matter. Two masks that become identical under that reduction gave
opposite answers at \(q=14\). Even after truncating to the requested
degree, at least \(2^{166096401}\) independent binary rows survive
in the full family of aligned projections at every cut from Q onward.
The work of evaluating a single row implicitly remains open.

## The two repeated operations

Write \(\Lambda_{D,r}\sum a_nz^n=\sum a_{Dn+r}z^n\) and let
\(U=\Lambda_{2,0}\) keep even coefficients and halve indices.
Use \(q=166096406,\ t=2^{q/2},\ Q=t^2,\ \ell_j=1+10j\), and
\(N_j=1+Q k_j\) from the quadratic family. Let \(G=\Delta^9\).
The first projection is
\[
 T=\Lambda_{8,7}\Lambda_{Q,1}G
   =\Lambda_{R,7R/8-2} F_{11},\qquad R=Q/8 .
\]
Indeed the position for \(k=8i+7\) in the
[positive-shift product](grid_parallel_pelldiskmidnine.md#a-positive-shift-and-the-limits-of-cancellation)
is \(Ri+7R/8-2\).

Define
\[
 \delta_j=\frac{5j(1+5j)}2,\quad v=\frac{2^{58}-4}{5},\qquad
 T_j=\Lambda_{2^{58},\,v+\delta_j}T .
\]
The addresses increase from 57,646,075,230,342,348 to
282,826,053,578,968,278, both below \(2^{58}\). Their difference
exceeds \(2^{57}\). For any subset S the answer is
\[
 \boxed{\quad
 \bigoplus_{j\in S}[z^{N_j}]G=
 [z]\,U^{83048201}
 \left(\sum_{j\in S}z^{\ell_j}\,U^{83048144}
                    \big(zT_j(z^5)\big)\right).
 \quad}                                                        \tag{1}
\]
No mask inside the inner run depends on an earlier answer.

To see the common digits, put
\(h=(t-8)/40=(16^n-1)/5,\ n=20762050,\ m=20762036\).
Expanding the quadratic gives
\[
 \frac{k_j-7}{8}
   =(h-j)t+4h+\delta_j
   =2^{58}\left(2(h-j)16^m+\frac{16^m-1}{5}\right)+v+\delta_j.
\]
The middle block is m copies of the hexadecimal digit three.
Thus \(C=\Lambda_{16,3}\) gives each bit as
\([z^{2(h-j)}]C^m T_j\).
For any ordinary series D,
\[
 z(CD)(z^5)=U^4\big(zD(z^5)\big).
\]
This follows because \(5i+1\) is divisible by 16 precisely at
\(i=3\bmod16\). The inner run in (1) therefore leaves the requested
bit at index \(10(h-j)+1\). Adding \(\ell_j\) gives
\(10h+2=2\cdot16^n\), so the outer run puts it at index one.

The address decomposition uses only integer identities. At full size
the series T and the two runs still require an efficient evaluator.
Equation (1) isolates a specific smaller task for any proposed method
of skipping repeated sections. It must supply the coefficient at
\(2^{83048201}-\ell_j\) of the inner result, or sum such requests
directly. A method returning a common initial segment has to reach
that index.

## What folding an arithmetic progression removes

For a block \(j=b+2^a i,\ 0\le i<2^L,\ a\ge1\) contained in the
label range, put \(D=2^{q+a+2}\) and \(M=2^L D\). Then
\[
 (N_b-N_j)/D=i(2t-5-50b-25\cdot2^a i).
\]
The right side permutes the residues modulo \(2^L\), since the
difference at i and k is \(i-k\) times an odd number. With
\(\Pi_{c,M}\) retaining powers congruent to c modulo M at their
original indices, this gives
\[
 \sum_i \Pi_{N_j,M}G=\Pi_{N_b,D}G,\qquad
 \sum_i z^{N_b-N_j}=(1+z)^{M-D}\pmod{1+z^M}.
\]
The second equality is the finite geometric sum on the step D.
The quotient above the retained residue still determines which
coefficient of G must be read.

For the entire unscreened family, let H be \(2^{27}\). For
\(w=27,28,29\) the two shifts for distinct indices i and j coincide
modulo \(2^{q+2+w}\) precisely when
\[
                       i+j=-1/5\bmod 2^w .
\]
Indeed \(N_i-N_j=-4Q(i-j)(2t-5-25(i+j))\). The two factors after
\(-4Q\) have opposite parity, and the first has magnitude below
\(2^w\). Only the second can vanish modulo \(2^w\). Each index has
at most one partner in the interval since \(2^w\ge H\).
Counting unordered pairs leaves the following mask lengths after XOR.

| Fold exponent | First possible sum \(i+j\) | Pairs cancelled | Terms left |
|---:|---:|---:|---:|
| 166,096,435 | 53,687,091 | 67,108,864 | 0 |
| 166,096,436 | 53,687,091 | 26,843,546 | 80,530,636 |
| 166,096,437 | 322,122,547 | 0 | 134,217,728 |

These counts describe the complete progression. Restricting to sieve
survivors can remove a partner.

## A finite rank bound with the shifts included

Fix any nonempty subset S. For dyadic \(M\ge8\) and
\(\tau=1\bmod8\) modulo M, take the aligned rows
\[
 H_{\tau,M}=\sum_{j\in S}z^{N_0-N_j}\Pi_{\tau N_j,M}G
                            \pmod{z^{N_0+1}}.
\]
The requested bit is \([z^{N_0}] H_{1,M}\). Multiplication by
\(\tau\) runs through the odd-square symmetries of the
[theta tower](proth_eta_field.md#the-cyclic-tower). The following
argument uses only the finite arrays over the binary field.

* At \(M\le8Q\), all \(N_j\) agree modulo M. Each row is a common
  shifted mask times one projection. Distinct rows have disjoint
  support. A projected mark at or below \(\min_{j\in S}N_j\) suffices
  for a nonzero row, since the lowest term of the product survives.
* For every larger cut the rank is nondecreasing. In fact
  \(H_{\tau,M}=H_{\tau,2M}+H_{\tau+M,2M}\) because all \(N_j\)
  are odd. The identity holds before and after truncation.
* For \(M\le64Q\), disjoint support still holds even when the mask
  does not factor out. Every retained exponent in the row is
  \(N_0+(\tau-1)N_j\bmod M\), independent of j since
  \(8\mid\tau-1\) and \(8Q\mid N_i-N_j\). Different multipliers
  give different residues since \(N_j\) is odd.

For explicit marks take any odd u with \(17\nmid u\). Then
\[
                            [z^{17u^2}]G=1 .
\]
In the norm-Euclidean ring \(\mathbb Z[\sqrt{-2}]\), write
\(w=\sqrt{-2}\). Fix the choice of conjugate at 17 to be \(3+2w\).
Modulo overall sign, every representation is then
\((3+2w)(x+yw)\) with \(x>0,\ x^2+2y^2=u^2\) and y even.
The new second coefficient \(3y+2x\) must be two modulo four.
Changing y to its negative preserves this condition and pairs every
choice except \(y=0,\ x=u\), which contributes. Fixing the
conjugate at 17 accounts for the convention of positive coordinates.

At \(M=Q\), choose \(0<u<Q/10\). All these marks are below
\(17Q^2/100<\min N_j\) at the target. Their residues are distinct
since equality of odd squares modulo Q forces \(u=\pm v\bmod Q/2\).
At least \(Q/20-Q/340-2>Q/32\) odd u avoid multiples of 17. Thus
the rank exceeds \(2^{166096401}\) at Q and at every deeper cut.

For \(8\le M\le Q/8\), every row is nonzero. For each prescribed
residue \(r=1\bmod8\), solve \(17u^2=r\bmod M\).
Take \(0<u\le M/4\) or the complementary root \(M/2-u\), choosing
one coprime to 17. At least one works since their sum is a power of
two. The resulting mark is at most \(17Q^2/256\). In particular
at \(M=Q/8\) even the first Q translates of each row by multiples
of M remain independent. Their lowest powers are all distinct and
\((17/256+1/8)Q^2<\min N_j\). This gives \(Q^2/64\) independent
translated rows. The bounds constrain methods representing all these
rows by a common binary linear span. They allow a direct computation
of one selected coefficient.

## Checks

The replay checked 18,558 progression blocks covering 108,936
positions. At \(q=14,\ j=0,1,2,3\) it computed the ordinary bits
\(0,0,0,1\) by two methods. At modulus \(16Q\), both the even and
odd masks reduce to the same shifts \(\{0,131072\}\). The full mask
folds to zero although its exact answer is one. Measuring rank by
the occupied residues gives the following finite counts.

| Mask | \(Q/8\) | Q | \(8Q\) | \(16Q\) | \(32Q\) | \(64Q\) |
|---|---:|---:|---:|---:|---:|---:|
| Even | 256 | 2,048 | 16,384 | 32,768 | 65,536 | 131,072 |
| Odd | 256 | 2,048 | 16,384 | 32,768 | 65,536 | 131,071 |
| Full | 256 | 2,048 | 16,384 | 32,768 | 65,536 | 131,072 |

At \(q=22\), the replay formed all 104,653 needed initial T terms
by the existing [odd-pair sweep](grid_parallel_pelldiskmidnine.py).
With a six-bit address it checked four masks on the first two labels
with \(m=1,n=2\). With a ten-bit address it checked all 256 masks
on the first eight labels with \(m=0,n=2\). All agreed with the
direct compressed product. The latter eight labels have set bits at
positions 0, 3 and 6.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidsection.py
~~~
