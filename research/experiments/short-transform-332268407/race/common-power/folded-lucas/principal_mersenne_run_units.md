# Deterministic Mersenne test from quarter-length square prefixes

For prime \(p\ge13\), put \(M=2^p-1,\ s=\lceil p/4\rceil,\ X=2^s\).
The leading s bits of every modular square and its negative suffice
to distinguish a prime M from every composite M, including repeated
factors. **The test uses the fixed multiplier \(-1\)** and at most
\(2^{s-3}\) parity thresholds. The [replay](principal_mersenne_run_units.py)
checked the reduction on small numbers. At \(p=332268407\) this many
thresholds means \(2^{83067099}\) bits, and enumerating the squares
also takes exponential work. The result supplies no practical speedup.

## Test and local contribution

Write \([z]_m\) for the least nonnegative residue. For \(1\le h<X\) define
\[
 A(h)=\bigoplus_{x=1}^{(M-1)/2}
 \left([0<[x^2]_M<hM/X]\oplus[0<[-x^2]_M<hM/X]\right).
\]
For nonzero \(y<M\) its bin \(\lfloor Xy/M\rfloor\) equals its leading
s bits as a p-bit word. Indeed \(Xy/M=y/2^{p-s}+y/(M2^{p-s})\)
and the final term is less than \(1/2^{p-s}\). Exclude zero from both
counts. The criterion is
\[
 \boxed{M\text{ prime}\quad\Longleftrightarrow\quad
 A([9^i]_X)=1\quad(0\le i<X/8).}
\]
For prime M, \(-1\) is a nonsquare, so the two lists together contain
every positive residue once. There are \(2^{p-s}h-1\) below the threshold.
The prime histogram therefore has odd counts in the first and last bins
and even counts between them.

For a proof of the converse, define the multiset
\[
 \mathcal D=\{q^a:q^e\parallel M,\ q\equiv7\bmod8,\ 1\le a\le e\}.
\]
Prime divisors q are 1 or 7 modulo 8 since two has odd order. The
[square-count argument](principal_mersenne_runs.md#crt-calculation)
gives
\[
 A(h)=\bigoplus_{z\in\mathcal D} \operatorname{bit}_s(hz),
 \qquad \operatorname{bit}_s(v)=\lfloor v/X\rfloor\bmod2.
\]
Indeed for a positive residue y, count roots at y and \(-y\) modulo
M, halving each count for opposite pairs. Two nonzero prime-power
components make both half-counts even. With only one, at \(q^e\),
the valuation i there must be even and less than e. The half-counts
differ precisely for \(q=7\bmod8\). Write \(d=q^{e-i}\). The eligible
residues are \(y=(M/d)b\) with \(q\nmid b\), giving
\(\lfloor hd/X\rfloor-\lfloor h(d/q)/X\rfloor\) below the threshold.
The allowed i cover every positive exponent once in these pairs.
The exponent zero term has floor zero. This handles repeated divisors
without assuming any squarefreeness.

## Distinguishing the missing class

Include one extra term \(z=-1\) in the multiset. Its bit is one at each
threshold, so the new sum is the error \(E(h)=A(h)\oplus1\). The size
of the augmented multiset is even by \(M=7\bmod8\). Consequently the
sum of bits for odd h is invariant under \(h\mapsto h+X\) and
\(h\mapsto-h\), as each individual bit toggles.

Use either \(g=9,\ n=X/8\), or \(g=5,\ n=X/4\). In both cases
\(g^n=1+X\bmod 2X\), by successive squaring starting at 9 or 5.
The powers modulo X therefore enumerate exactly the residues 1 modulo
8 or 1 modulo 4, respectively. Every term z is congruent to a unique
\(\pm g^k\bmod X\), \(0\le k<n\). Let \(c_k\) be the number of terms
in that class modulo two.

Set \(b_i=\operatorname{bit}_s(g^i)\) and \(D_i=b_{i+1}\oplus b_i\).
Then \(b_{i+n}=1\oplus b_i\), so D is n-periodic and has odd weight.
For an odd h, replacing \(g^k\) by any signed lift z changes
\(\operatorname{bit}_s(hg^k)\) by a constant independent of h.
Taking adjacent differences along \(h=g^i\) cancels these constants.
With \(E_i=E([g^i]_X)\) the result is
\[
 E_{i+1}\oplus E_i=\bigoplus_{k=0}^{n-1}c_k D_{i+k}.
\]
In \(\mathbf F_2[t]/(t^n-1)\) this is the product of
\(\sum_k c_k t^{-k}\) with \(\sum_i D_i t^i\).
The second polynomial is a unit since its value at one is one and
\(t^n-1=(t+1)^n\). Thus vanishing differences force every class even.

If M is composite each \(q^a\) in the multiset is a proper divisor.
An even exponent would give a square, impossible modulo eight.
For an odd exponent \(e>1\),
\(q^e+1\) has an odd divisor \((q^e+1)/(q+1)>1\). The
[quarter-length divisor theorem](../../cofactor/reuse/transfer/quarter.md#divisor-classification)
excludes every \(1<d<M\) dividing M and congruent to \(1\) or \(-1\bmod X\)
for prime \(p\ge13\). Hence \(-1\) is alone in class zero, \(c_0=1\)
and the differences cannot vanish. At the excluded exponent 11,
\(23\mid2047\) and \(23=-1\bmod8\), so class zero does cancel.

## Sparsity and what a sampled threshold can detect

For a composite write \(r=\operatorname{wt}(c)\). Then r is even and
\[
 2\le r\le1+|\mathcal D|<1+p/\log_2(2p+1)
\]
since every prime divisor is at least \(2p+1\). Let v be the multiplicity
of \(t+1\) in the class polynomial. The difference word has the same v.
Both words have weight at least \(2^{\operatorname{popcount}(v)}\).
Indeed split a word into halves. Equal halves contribute \(n/2\) to v
and double the weight of one half. For unequal halves their XOR preserves
v and has at most the original weight. Induct down to length one.
Also the span of all cyclic shifts has dimension \(n-v\), the dimension
of the ideal generated by \((t+1)^v\). Any basis chosen from the shifts
of c must cover all n coordinates, so \(r(n-v)\ge n\).
These inequalities allow very small fractions of nonzero differences.

There is a stronger bound on the original E when the classes split in
a particular way. Sample h uniformly among odd residues modulo \(2X\).
This gives the same error fraction as base 5, by the two symmetries of E.
Choose representatives \(z_1,\ldots,z_r\) all 1 modulo eight. Each
cancelled pair and each choice of sign or lift contributes at most a
constant to E. Rescale h by the odd unit \(z_1^{-1}\), writing the new
multipliers \(v_i=z_i/z_1\bmod 2X\).

Let \(w=\min_{i>1}\nu_2(v_i-1)\), so \(3\le w<s\).
If an odd number of the \(v_i\) are \(1+2^w\bmod2^{w+1}\), then
\[
 \min(\Pr[E(h)=1],\Pr[E(h)=0])\ \ge\ (1-r/2^w)/2.
\]
Translate h by the even integer \(L=X/2^w\). Each product changes by
L or \(L+X\bmod2X\). The X parts toggle the XOR once. The remaining
shift L toggles each bit on exactly \(L/X\) of odd residues, so by
the union bound E changes on at least \(1-r/2^w\) of the inputs.
Translation preserves the sampling distribution, proving the claim.
In particular **two surviving classes guarantee rejection on at least
3/8 of odd thresholds**. This includes a product of two distinct primes
since exactly one must be 7 modulo eight. A constant rejection fraction
for general class patterns remains open.

## Offline checks

Literal half-range counting matched all 525 internal thresholds on 11
moduli, including \(2^{21}-1\) with a repeated factor and five small
products with prescribed multiplicities. On the 26 prime exponents
from 13 through 127, the class-zero test matched eight Lucas–Lehmer
positives and 18 negatives. Both full cyclic transforms were also
compared to the factor formula through exponent 61.

For base 5 the active shifts are even. The table gives the minimum
weight of the difference word over all abstract supports of each
listed size containing zero and using only even shifts. The replay
examined 557,689 supports and checked the shift bound against 9,976
direct error words at lengths through 32. The support enumeration
includes patterns that may never arise from a Mersenne number.

| n | r=2 | r=4 | r=6 | r=8 |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 2 | 4 | | |
| 16 | 6 | 4 | 8 | 8 |
| 32 | 14 | 10 | 8 | 6 |
| 64 | 26 | 20 | 18 | |
| 128 | 50 | 40 | | |
| 256 | 102 | 80 | | |

The low-priority replay used 0.193 internal CPU seconds, 0.52 seconds
elapsed and 60,243,968 bytes of peak resident memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_run_units.py
~~~
