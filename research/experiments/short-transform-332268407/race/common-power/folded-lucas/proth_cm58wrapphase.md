# Truncating the real phase of a shared modular power

Consider either frozen [product and exponent](proth_cm58wraplcm.md)
\(A,D\). A square twist \(x=3u^2\) by any unit modulo \(A\)
preserves the entire answer
\[
  \gcd(A,1+x^{D2^{M-1}})=\gcd(A,1+3^{D2^{M-1}}).
\]
Every prime label sees the same Legendre symbol. No proper prime
divisor of a label can supply an element with order divisible by
\(2^M\). Here \(M=332192807\).

The [replay](proth_cm58wrapphase.py) found **128 previously live
composites** contributing distinct safe primes to both products.
Hide the twist only at those prime coordinates and reveal it
everywhere else. For any two successive states of the shared
squaring chain the best probability of predicting the next 512
upper bits from the previous 512 upper bits is at most
\[
                         2^{-512}+2^{-1062}.
\]
Upper bits refer to the binary fraction given by dividing the
least residue by \(A\). Even across **eight consecutive states**
the joint distribution of 512 bits in the windows below has
total variation distance less than \(2^{-223}\) from fair bits.

The prediction problem here is propagation of a truncated state.
The GCD is constant across the entire experiment. This result
leaves open a direct GCD calculation, use of the fixed base 3,
keeping the hidden twist, and changing the product to remove
the witnessed factors.

## The CRT block

Use \(s_i=3073+6i,\ n_i=1+29s_i^2 2^M,\ 0\le i<N=2^{26}\).
Start from the [frozen mask](proth_cm58wrapguide.md) with
12,819,098 live labels. Scan \(10N<p<11N\) in increasing
order for primes \(p=2q+1\) with \(q\) prime and \((-58/p)=1\).
Use the earlier modular-root calculation to find a live index
with \(p\mid n_i\). Require \(p^2\nmid n_i\) and all prime
factors of \(s_i\) at most 71,341. Keep the first 128 distinct
such indices. Every \(p\) exceeds the largest \(s_i\). A common
factor of different labels would divide \(i-j\) or
\((s_i+s_j)/2\), so these primes occur exactly once in \(A\).

| Index | Prime factor |
|---:|---:|
| 45,137,217 | 671,120,999 |
| 36,814,271 | 671,197,643 |
| 46,137,627 | 671,199,323 |
| 39,359,932 | 681,527,879 |

The table gives the first three and last. The function
**witnesses(live)** returns all 128 pairs in increasing prime order.
Independent roots, a second check modulo \(p^2\), primality tests
on \(p,q\), and divisibility of both actual odd exponents by
\(29s_i^2\) checked the selection. The SHA-256 of the pairs
as unsigned 32-bit little-endian index followed by prime is

~~~text
6221c2776b1cfaa9357be146013ffde57c0757315b730dd75c07fcbac8cda8d5
~~~

Write \(C\) for the product of these 128 primes, of bit length
3,755, and \(B=A/C\). Then \(\gcd(B,C)=1\). The mask passed to
the replay still represents the frozen product.

## The observations

Fix and reveal any unit \(u\bmod B\). Choose \(u\bmod C\)
uniformly among units, independently by the Chinese remainder
theorem. Let \(d=D\) or \(1\), take any \(t\ge0\), and consider
\(m=2\) or \(8\) states. For fixed units \(v_j\bmod A\), put
\[
 y_j=[v_j x^{d2^{t+j}}]_A,\qquad 0\le j<m,
\]
using least residues. For each \(j\), reveal
\[
 \left\lfloor 2^{h_j}y_j/A\right\rfloor,\qquad
                      y_j\bmod 2^{l_j}.
\]
The nonnegative lengths and multipliers are fixed before drawing
the hidden part of \(u\). Taking \(v_j=2^a,\ l_j=0\) allows a
window starting \(a\) places into the original binary fraction.
Taking \(v_j=1\) allows both edges at once. This extends the
[early prefix calculation](proth_cm58prefix.md) to a conditioned
CRT block and to the actual large odd exponent throughout the chain.

## Local character bound

Set \(e_L(b)=\exp(2\pi i b/L)\). Write \(y_j=b_j+Bz_j\)
with \(0\le b_j<B,\ 0\le z_j<C\). All \(b_j\) are fixed.
For a frequency vector \(w\bmod C\), its additive order is
\(\delta=C/\gcd(C,w_0,\ldots,w_{m-1})\). We claim
\[
 \left|\mathbb E\,e_C\left(\sum w_jz_j\right)\right|
 \le \delta^{-\beta},\qquad \beta=\frac{29-2m}{58}.               \tag{1}
\]
The expectation factors across the primes of \(C\).
In a contributing component \(p\mid\delta\), substitution of
\(z_j=B^{-1}(y_j-b_j)\bmod p\) changes a constant phase and
scales the coefficients by units. Some coefficient stays nonzero.

Every such \(p\) has \(p-1=2q\) with \(q>169657\), so
\(\gcd(2^{t+1}d,p-1)=2\) for either cutoff. The first power
\(x^{d2^t}\) has the distribution \(aZ^2\), with
\(a=3^{d2^t}\) and \(Z\) uniform nonzero modulo \(p\).
The phase polynomial has distinct monomials \(Z^{2^{j+1}}\).
Its degree is positive and at most \(2^m<p\). The classical
additive Weil bound over the full field and removal of zero
give a normalized bound
\[
 \frac{(2^m-1)\sqrt p+1}{p-1}\le \frac{2^m}{\sqrt p}
                 \le p^{-\beta}
\]
since \(p>2^{29}\). Multiplication proves (1).
[Weil bound, Lidl and Niederreiter, Finite Fields](https://doi.org/10.1017/CBO9780511525926)

## From characters to windows

Fix one output word of length \(W=\sum_j(h_j+l_j)\).
Each \(z_j\) belongs to an interval of real length \(C/2^{h_j}\)
in one residue class modulo \(2^{l_j}\), since \(B\) is odd.
This is an arithmetic progression \(P_j\) with step coprime to
\(C\), possibly empty. The interval endpoints can shift by
\(-b_j/B\in(-1,0]\), which never drops an allowed integer at
either outside edge. Thus
\[
 \left||P_j|/C-2^{-h_j-l_j}\right|\le 1/C.
\]

Use the normalized Fourier coefficients of the progression
indicator on \(\mathbb Z/C\). For any divisor \(\delta\mid C\),
the sum of their absolute values at nonzero frequencies
\(w=(C/\delta)r\) is at most
\[
       \frac{\delta}{C}\sum_{r=1}^{(\delta-1)/2}\frac1r
       \le\frac{\delta}{C}(1+\log C).
\]
Indeed the step permutes the frequencies modulo \(\delta\).
The geometric sum for a least absolute frequency \(r\ne0\)
has magnitude at most \(\delta/(2|r|)\) before normalization.
The zero coefficient is at most one. For vectors of order
exactly \(\delta>1\), at least one frequency is nonzero, so the
sum of absolute coefficient products is at most
\((\delta/C)(2+\log C)^m\) by expanding the product.
Applying (1), the error in the probability of this word
relative to \(2^{-W}\) is at most
\[
 \frac mC+(2+\log C)^m C^{-\beta}
       \sum_{a\mid C}a^{-(1-\beta)}.                               \tag{2}
\]
The divisor sum is \(\prod_{p\mid C}(1+p^{-(1-\beta)})<2\)
since \(128\cdot 2^{-29(1-\beta)}<1/2\).
Also \(C>2^{3712}\) and \(2+\log C<2^{12}\).
Equation (2) is below \(2^{-1574}\) for two states and
\(2^{-734}\) for eight. A predictor for two 512-bit windows
selects one output per input, hence at most \(2^{512}\) words.
Summing the two-state bound proves the prediction claim.
For 512 bits total in eight windows, half the sum of the errors
is less than \(2^{511-734}\).

## Before the odd exponent

There is a separate bound for \(d=1,\ 0\le t\le7,\ m=2\)
with **any** hidden block \(C\mid A\) coprime to \(A/C\).
Here (1) holds with \(\beta=2/13\), including prime powers.
Every prime \(p\mid A\) exceeds \(2^{26}\). After removing a
common power of \(p\) from both frequencies, let \(p^b\)
be their local additive order. Put \(g=\gcd(2^{t+1},p-1)\le256\).
The first power ranges uniformly over one coset of the
\(g\)-th powers of units. At \(b=1\) the same Weil argument,
now with degree at most \(2g\), gives at most
\(2^9/\sqrt p\le p^{-2/13}\).

At \(b\ge2\), the coset consists of all lifts of its residue
classes modulo \(p\), by cyclicity of the unit group and
\(p\nmid 2^{t+1}\). In its first-state variable the phase is
\(hy+ky^2\), with at least one coefficient a unit.
Summing over shifts by \(p^{b-1}\) cancels every class except
a possible root of \(h+2ky=0\bmod p\). If a root exists,
\(k\) is a unit and the sum on that class equals the complete
quadratic Gauss sum, of magnitude \(p^{b/2}\). The normalized
bound \(g p^{b/2}/\varphi(p^b)\) is at most \(p^{-2b/13}\).
This proves the extended (1).

In (2) bound the number of divisors by \(2^{\Omega(C)}\le
C^{1/26}\), counting prime factors with multiplicity. For
\(C=A\), both frozen products have
\[
  4\,968\,938(M+28)<\log_2 A<5\,923\,746(M+63).
\]
The word error is below \(2^{-190\,000\,000\,000\,000}\)
even in this version. This argument applies to doing the powers
of two first, before applying \(D\).

## Reduced checks

The replay evaluated **1,188,720** nonconstant local Fourier
coefficients by numerical FFTs of exact counts, including prime
squares and cubes, and 765 complete sums with eight positions.
These check small cases of the bounds. The proof gives the
inequalities at full size.

For \(B=929=1+29\cdot2^5,\ C=47\cdot59\cdot83,\ u=1\bmod B\)
and \(d=29\cdot5^2\cdot7^2\), exact enumeration covered 218,776
twists. All produced the final GCD 929. At successive steps
\(t=0,1,2,3\), the best number of correct predictions of three
upper bits given the preceding three was respectively 36,888,
35,032, 35,728 and 35,960. All 64 pairs occurred at every step.
This small product gives measurable departures from the fair
reference of 27,347 correct.

The final replay used 1.460 internal CPU seconds, 1.86 elapsed,
230,408,192 peak resident bytes and one low-priority CPU thread.
A pilot run was additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapphase.py
~~~
