# Finite recurrences for the masked inverse sum

## Protocol · 2026-12-16

Retain the exact [ordinary sieve mask](dyadic.md) on
\(1\le t\le B\). Repeat it every \(B\) positions of the
inverse polynomial, using the original weights \(z^{t-1}\).
Let \(A_\ell\) be the weighted sum of coefficients
\(h=B\ell+t\) in the finite table, for \(0\le\ell<H/B\).
The target is \(A_0\) plus its known correction. Try
computing it through a short recurrence on this scalar
sequence. Test the ordinary and unitary tables separately.

* Set \(T=2^{166096404}\), \(T^2=2H\), and take ratios
  \(c=A/C\) with \(A\mid T+1,\ C\mid T-1\). An independent
  search using the trial primes through 65,536 supplied
  the twelve pairs listed below. Check them against the
  complete TF27 mask, in order. Use the first valid pair.
  Require \(|c-1/c|>1/32,\ c+1/c<2.43\), the unitary
  condition and a nonsquare witness against a second pair
  at the same carry. The choice only concerns a known
  inverse pair near the end of the table. It gives no
  primality label at the corresponding low index.

      (241,247) (241,399) (433,247) (433,399)
      (433,669) (433,687) (1217,703) (1217,1083)
      (1217,1387) (1217,1729) (1217,1937) (1217,2223)

* Prove an upper bound of four unordered pairs in the
  selected block, preventing cancellation of an isolated
  term. Use the terminal stretch of zero blocks to test
  whether the finite scalar sequence requires recurrence
  order at least \(T/B\). Check the last nonzero term,
  the zero tail and the rank by direct arithmetic on small
  tables \(n=9,11,13,15,17\), \(B=4,8\) for all nonempty
  masks with the order-17 tags. Include masks with zero
  aggregate and report exceptions explicitly. Require the
  rank bound whenever a late term exists.
* Compare with a divisor sum extended by translation,
  truncating the eligible divisors separately. Seek lower
  bounds using rational generating functions and primitive
  frequencies. Check all nonempty masks for \(B=4\),
  \(H=2^{12}\), \(d<8,16,32\) with \(d=1\bmod4\) and
  odd trial primes through four removed. Use a recurrence
  algorithm independent of the frequency calculation.
  Reject a bound on either full scalar if it relies on
  omitting contributions that could cancel. Distinguish
  obstacles to a recurrence from the cost of a single sum.

## A late coefficient in the actual finite sequence

The first ratio works. Let \(c=241/247\) and put
\[
 u=c(T-1),\qquad v=c^{-1}(T+1),\qquad
 d=H-u,\quad e=H-v .
\]
The two divisibilities in the protocol make these positive
odd integers, \(uv=2H-1\), and
\(h=(de+1)/H=H-u-v+2\). Swap the factors if needed for
the orientation. Modulo \(B\), \(h\) is
\(2+c-c^{-1}=92658418\). This multiplier and six of
the other eleven survived the exact TF27 mask and power
exclusions. This factorization is at the high carry \(h\),
far from the number \(2^n\cdot92658418-1\).

The pair is unitary. A prime \(p\mid d,e\) is odd and
cannot divide 241 or 247 since one of \(u,v\) would
vanish modulo \(p\). Then
\((c^2-1)T=c^2+1\) and \(T^2=2c(T-1)\bmod p\).
Substitution gives \((c^2-2c-1)^2=0\) and hence
\(T=c-1,\ H=1\bmod p\). This is impossible since
\[
 \gcd(|247^2+2\cdot241\cdot247-241^2|,2^n-1)=1
\]
by modular powering.

For any other pair in the finite table write
\(u'=H-d',\ v'=H-e',\ u'v'=aH-1\).
Here \(1\le a<H\). Its deficit \(r=H-h'\) satisfies
\[
 r=u'+v'-a\ \ge\ 2\sqrt{aH-1}-a .
\]
The right side is increasing on this range. In particular
\(r>T\) throughout the table. In the block containing
the specified pair we have \(r<2.001T\), so \(a\ge3\)
is impossible. For \(a=1,2\), the sum \(s=r+a\)
lies between \(2.0006T\) and \(2.001T\), since
\(c+c^{-1}=2+36/59527\) and the deviation from
\((c+c^{-1})T\) is below \(B+4\).

Put \(M=aH-1\). The smaller divisor
\(x=(s-\sqrt{s^2-4M})/2\) has derivative in absolute
value \((s/\sqrt{s^2-4M}-1)/2\). At \(a=1\) this is
below \(1/4\) with \(x>T/5\). At \(a=2\) it is below
20 with \(x>T/2\). These inequalities follow by
substitution of the two endpoints above. Thus all
possible smaller divisors at each \(a\) lie within
width \(B/4\) or \(20B\), respectively.

If three different such divisors \(x<y<z\) occurred,
the matrix with rows \((1,x,M/x)\) and the corresponding
rows for \(y,z\) would have absolute determinant
\[
 \frac{M(y-x)(z-x)(z-y)}{xyz}.
\]
It is a positive integer, yet for interval width \(W\)
the numerator is at most \(MW^3/4\). The two upper bounds
are \(125B^3/(512T)\) and \(16000B^3/T\), both below one.
Hence at most four unordered pairs occur in this block.
The specified \(a=2\) pair is unique at its carry for
that product and sum. At \(a=1\) the discriminant
\((u+v-1)^2-4(H-1)\) is six modulo seven, a nonsquare.
The anchor term occurs exactly once in either table.

After the mask and cancellation, one through four
distinct tags remain. A vanishing sum would equate two
different subsets of size at most two, violating norm-one
decoding. This proves a nonzero late block in both scalar
sequences. All subsequent blocks with index at least
\(H/B-T/B\) are zero by the universal deficit bound.

Let \(m\) be the last nonzero index and \(R=T/B\).
Then \(m\ge R-1,\ m+R-1<H/B\). The Hankel matrix
\[
 \left(A_{m-R+1+i+j}\right)_{0\le i,j<R}
\]
has \(A_m\ne0\) on its anti-diagonal and zeros beyond.
Its determinant is nonzero. Any homogeneous constant
coefficient linear recurrence valid from its order
through the end of the sequence must have order at least
**\(2^{166096377}\)**. The same minor survives changing
the first block by the sieve correction. This finite
argument uses the actual masked inverse table, taking
both sums before testing rank. A recurrence used solely
near zero, a nonlinear algorithm, or a formula for just
the desired value could bypass it.

## Truncated divisor sums under translation

For an auxiliary problem set \(N_{\ell,t}=H(B\ell+t)-1\)
and sum over \(d<R,\ d=1\bmod4\), prime to the TF27
product. A term is \([d\mid N_{\ell,t}]\), with the
unitary variant adding \([\gcd(d,N_{\ell,t}/d)=1]\)
as a multiplicative condition when divisible. Use any
nonempty mask and nonzero weights \(w_t\). At \(R=H\)
and \(\ell=0\) this includes exactly the known extra
pair with divisor one on the ordinary mask. Translation
keeps the cutoff on \(d\) alone. The finite clipped
inverse table instead bounds both factors.

In characteristic two a unitary term equals
\(\sum_{u\mid\mathrm{rad}(d)}[du\mid N_{\ell,t}]\)
by inclusion-exclusion. Each ordinary indicator modulo
odd \(q\) selects one class
\(\ell=B^{-1}(H^{-1}-t)\bmod q\). Its Fourier expansion
over a splitting field contains every \(q\)-th root.
For any root \(\lambda\) of order \(j\mid q\) the
coefficient after summing over \(t\) is a nonzero
phase times \(W(\lambda^{B^{-1}})\) with
\(W(X)=\sum w_tX^t\). Reversing the Fourier convention
inverts the argument. The factor \(1/q\) equals one.
The phase and coefficient depend only on \(j,\lambda\).
Thus even multiplicities of the same order cancel and
at most \(B\) distinct remaining modes vanish through
\(W\), since the substitutions permute disjoint sets
of primitive roots of odd orders.

For squarefree \(d\in(R/2,R)\) in the sum, primitive
order \(d\) occurs only at that divisor in the ordinary
case. In the unitary case primitive order \(d^2\)
requires \(d^2\mid d'\mathrm{rad}(d')\), hence
\(d\mid d'\) and then \(d'=d,\ u=d\). These modes
have multiplicity one even after all smaller divisors
are included.

Take \(R=2^{\lfloor(n-27)/j\rfloor}\), \(j=2\) for
ordinary and 3 for unitary. For either choice there are
over \(R/200\) eligible squarefree \(d\) in the top half.
Indeed the odd TF26 primorial \(P\) has fewer than
97 million bits and its survival fraction \(V>0.062\)
by the [quotient sieve](cf_sieve.md). Count complete
periods modulo \(4P\) to obtain \(VR/8\) with error
at most \(P\). For each prime \(B/2<p\le B\) the
multiples of \(p\) cost at most \(VR/(8p)+P\) by the
same count on \(d/p\) in one class modulo four.
Their reciprocal sum is below 0.347 by integrating
over all odd entries. Remove at most \(R/B+\sqrt R\)
further entries for squares of primes above \(B\).
The remaining proportion exceeds
\(0.062\cdot0.653/8-(B+1)P/R-1/B-1/\sqrt R>1/200\).
Every eligible \(d\) has
\(\varphi(d)/d\ge1-n/(27B)>0.90\).

Consequently the actual number \(L\) of nonzero modes
exceeds \(R^2/500\) or \(R^3/1000\), respectively,
after the loss of at most \(B\). It is at most \(R^j/4\)
by counting periods. The first \(2L-1\) terms fit in
the range of \(H/B\) blocks. Their \(L\)-square Hankel
matrix is a Vandermonde matrix times an invertible
diagonal times its transpose. This proves the finite
recurrence lower bound on the truncated divisor sums.
The primitive-order count also works for \(R=H\) on
an unlimited translation interval. The short-prefix
conclusion there does not follow from this count.

## Independent controls and cost

Use the [sieve](dyadic_sieve.c) compiled as in
[the preceding experiment](dyadic.md) and the
[arithmetic controls](dyadic_tail.py).

~~~sh
nice -n 15 python3 -B dyadic_tail.py
nice -n 15 /tmp/prime-dyadic-band-332192807 --inspect 92658418 10578690 51093874 77062530 112825978 17618754 102691074 86022970 4719706 131529730 116968290 99421218
~~~

The first command recomputes the inspection list and
checks the height, residue, gcd and determinant bounds.
The second verifies actual mask membership. The small
finite checks found a late term for all 2,700 nonempty
mask and table combinations and verified 70,680 pivots.
For divisor limits 8, 16, 32, direct Berlekamp–Massey
on the translated sums agreed with the primitive mode
count across all 90 cases. Ordinary orders ranged over
3–4, 16–17 and 76. Unitary orders were 21, 177 and 1,361.

The Python check used 1.97 s wall, 1.94 CPU and 23,101,440
bytes peak RSS. The C inspection used 2.87 s wall, 2.66
CPU and 26,689,536 bytes on Apple M4. No target proofs
or GPU runs. An independent review supplied the late
pair construction and divisor-frequency argument. These
obstructions remove two possible evaluators, leaving
the [supply and cost projection](dyadic.md) unchanged.
