# Early low words from 304 shared bytes

The first three nontrivial reductions on the [denominator grid](grid_parallel_pellfirst.md) produced **201,326,592 exact 64-bit words**. The input needed to reconstruct the third table was **208 bytes** plus the grid definition. The code generated the unreduced powers to build these inputs. They took much more space than the reconstruction data.

At the third checkpoint, leaving a 4,097-bit gap inside each of five long digits allows **any nine chosen positions to have arbitrary next words simultaneously** for general integers consistent with the current data. This rules out updating the saved words alone for arbitrary inputs. The fixed sequence of powers of three has extra structure. Its final test still requires 332,192,875 squarings by the binary method.

[Python replay](grid_parallel_pellpacket.py) · [C++ decoder](grid_parallel_pellpacket.cpp) · [Alternative 25-bit count](grid_parallel_pellmoment.md) · [Shorter exponent experiments](grid_parallel_pelltaps.md)

## Full-size measurements

Let \(s=125436326,\ b=206756550,\ E=s+b,\ A=2^E+2^s\). Use every denominator a from the two boards, including positions removed by screening. At step j the table contains the low 64 bits of \(T\bmod N_a\) where \(T=3^{2^j},\ N_a=1+A/a\). The modulus is the candidate itself. The first 27 squares give the same ordinary integer across the board.

| j | Bits in T | Base-A degree | Reconstruction bytes | Cumulative preparation, CPU s | Decode and hash, CPU s | Minimum guard |
|---:|---:|---:|---:|---:|---:|---:|
| 28 | 425,460,132 | 1 | 32 | 1.400 | 0.246 | 17,378,904,031 |
| 29 | 850,920,264 | 2 | 64 | 2.649 | 0.309 | 49,014,519,453 |
| 30 | 1,701,840,527 | 5 | 208 | 5.769 | 0.761 | 181,578,753,072 |

One low-priority CPU thread produced the three tables in about 7.1 CPU seconds excluding compilation, separate checks and axis setup. Each table streams in blocks of 262,144 positions. A separate C++ implementation confirmed the SHA-256 digests in the replay. It used independently expanded binary windows at steps 28 and 29 and the same 26-word input at 30. The direct GMP check regenerated T and divided by one selected candidate at each step.

| j | Denominator a | Direct low word |
|---:|---:|---:|
| 28 | 65 | 16,503,789,157,457,907,607 |
| 29 | 113 | 13,068,270,363,289,665,521 |
| 30 | 9,621,400,971,122,658,401 | 16,518,992,259,810,051,433 |

For \(b=810,\ s=488\) at steps 10–12, individual integer remainders agreed on all 1,110 words for 370 labels. These timings and verifications concern early words. A zero low word at the final Euler exponent is necessary for a prime. The full congruence provides the proof.

## Why small windows suffice here

Write \(W=2^{64}\) and \(T=\sum_{i=0}^d t_i A^i\) in base A. Since \(N_a=1\bmod W\), the requested word is \(T-\lfloor aT/(A+a)\rfloor\bmod W\). Expand
\[
 \frac{aT}{A+a}
 =\sum_{i=1}^d(-1)^{i-1}a^i\frac{T}{A^i}
  +(-1)^d\frac{a^{d+1}T}{A^d(A+a)} .
\]
The replay verifies that the leading digit has fewer than \(E-128-64(d+1)\) bits. The magnitude of the last term is below \(2^{-128}\). The integer part of \(T/A^i\) is \(t_i\bmod W\) after reduction modulo W. Its fractional part differs from \(t_{i-1}/2^E\) by at most \(2^{-b}+1/A\), using \(0\le t_{i-1}<2^E\) as checked.

Save \(T\bmod W\). For each i save \(t_i\bmod W\) and the leading \(64(i+1)\) bits of \(t_{i-1}\) on the E-bit scale. Truncating the latter fraction before multiplication by \(a^i\) introduces less than \(1/W\) error per term. The C++ Horner recurrence multiplies by a and drops a further low word per iteration. Each rounding costs less than \(1/W\) at the output, including the amplification by the remaining powers of a. The total error modulo W is below \((2d+1)/W\). The guard is the smaller of the first fractional word and its bitwise complement. All guards exceed the error threshold, certifying the floors. The decoder checks every position.

The format occupies \(8(1+d(d+5)/2)\) bytes. At step 41 the degree would be 10,492 and the layout 440,538,104 bytes. At 42 the degree would be 20,984 and the layout 1,761,732,712 bytes, exceeding the 536,870,912-byte output table. These are size calculations. Only steps 28–30 were evaluated at full size.

## What one omitted interval can change

For any one of the three actual checkpoints, fix \(r\le 2d-1\) distinct cells. Keep every bit of every digit except positions 166,094,422 through 166,098,518 inclusive, counted from zero, in \(t_0,\dots,t_{d-1}\). Keep the leading digit in full. There are inputs agreeing on all these retained bits that give **every prescribed tuple of r low 64-bit words after squaring**. The same current table is therefore compatible with all those outcomes. This statement varies the integer input and makes no assumption that the variants are also powers of three.

In the small replay, adding \(2^{569}\) preserved all 370 current words and changed all 370 next words at each of the three steps. On the first nine labels at step 12, adding multiples from 0 through 2,895 of the same increment preserved the entire saved input while producing all 512 possible patterns of next low bits.

### Perturbations and phases

Put \(M=2^{4096}\) and \(\Delta=2^{(E+64-4096)/2}\). Vary the input as
\[
 T'=T+\Delta\sum_{i=0}^{d-1}\epsilon_i v_i A^i,\qquad 0\le v_i<M .
\]
Choose the fixed sign \(\epsilon_i\) positive when the 4,097-bit interval in the digit starts in the lower half of its range and negative otherwise. Thus no carry or borrow leaves that interval. Both the word windows and the bounds certifying their accuracy hold throughout.

For cell a put \(z_a(v)=\sum_i\epsilon_i(-a)^iv_i\). In the phase \(T'^2/(WN_a)\bmod1\) we may replace the sum by \(z_a\) since \(A+a=aN_a\) and \(W\mid\Delta\). Retain the constant and linear phases exactly. The quadratic part is
\[
 \frac{a}{M}\frac{2^E}{A+a}z_a(v)^2 .
\]
Replacing \(2^E/(A+a)\) by one incurs absolute error below \(2^{-128}\), by \(|z_a|\le dM2^{64(d-1)}\) and the relative correction below \(2^{1-b}\). Call the resulting phases \(f_a(v)\). For a desired remainder word u the target phase is centered at
\[
 \big(((T^2-u)\bmod W)+1/2\big)/W .
\]
Indeed \(T'^2\equiv T^2\bmod W\) and \(N_a\equiv1\bmod W\). Getting each approximate phase within \(2^{-66}\) of its center leaves room for the error and fixes every quotient word.

### A uniform bound on joint phase averages

Take \(H=2^{144}\) and any nonzero frequency vector h with \(|h_j|\le H\). The combined quadratic matrix C, before division by M, has entries
\[
 C_{ik}=\epsilon_i\epsilon_k(-1)^{i+k}\sum_{j=1}^r h_j a_j^{i+k+1}.
\]
At least one entry is nonzero, since the powers one through r appear and the Vandermonde matrix is invertible over the rationals. Fix such an entry. Then \(g=\gcd(2C_{ik},M)\le|2C_{ik}|<2^{726}\).

Write \(e(x)=\exp(2\pi i x)\). For the normalized average U of \(e(\sum_j h_j f_{a_j}(v))\) over the box,
\[
 |U|^2\le 2^d(g+1+\log M)/M < 2^{-3200}.
\]
To verify this, group pairs of points by their difference w in the squared sum. On each intersection of boxes the phase difference is linear with coefficient \(2(Cw)_i/M\) in coordinate i. Sum geometrically in i, bounding the other coordinates by \(M^{d-1}\). As \(w_k\) runs over one period of M values, the frequencies form a translated grid of \(M/g\) points each repeated g times. Ordered by distance to an integer, the l-th distinct point has distance at least \((l-1)g/(2M)\). The sum of the geometric bounds over one period is at most \(M(g+1+\log M)\). Each difference coordinate spans fewer than \(2M\) values, which gives the displayed bound after normalization.

For distances x from the target centers on the torus, use the finite polynomial
\[
 \left(1-2^{132}\sum_{j=1}^r(1-\cos(2\pi x_j))\right)
 \prod_{j=1}^r\left|H^{-1}\sum_{k=0}^{H-1} e(kx_j)\right|^2.
\]
It can be positive only when every distance is below \(2^{-66}\). Its constant coefficient is \(H^{-r}(1-r2^{132}/H)>H^{-r}/2\). The absolute coefficient sum is at most \(1+2^{133}r<2^{137}\), and every frequency is bounded by H. Thus the nonconstant part contributes at most \(2^{137-1600}\) to the average. The average is positive even at \(r=9\). A suitable v exists for every target.

## Trying a common rational at each square

Consider a fixed group of m labels represented after each pure squaring by one ordinary fraction \(X_j\) valid modulo every label, with invertible denominator. Only the larger of numerator and denominator is charged at its explicit bit length. Write L for the label LCM and \(h_j\) for the base-two logarithm of the larger absolute component in lowest terms.

A common divisor of two labels divides \(a_i-a_j\) since it divides \(A+a_i,A+a_j\). All labels are coprime to twelve, all denominators are five modulo twelve and their largest is below \(12\cdot2^{60}\). Hence each pairwise gcd is below \(2^{60}\). For a prime power occurring in e labels, \(e\le(k+1)/2+\binom e2/k\) at every positive integral k since \((e-k)(e-k-1)\ge0\). Sum over prime powers with weight equal to the log of the underlying prime. For \(m=10,750,340\), maximizing over k from one to eight gives
\[
 \log_2 L>\max_k\frac{2km(E-64)-60m(m-1)}{k(k+1)}
 \ \ge 1,225,092,456,051,453.
\]

If the group contains a prime, its order of three has two-part \(2^s\). Thus \(X_j\ne0,\pm1\) for \(0\le j<s-1\), and \(h_j\ge1\). On an edge with \(X_{j+1}=X_j^2\) over the rationals the height doubles. Otherwise a nonzero cross-multiplied difference divisible by L gives \(2h_j+h_{j+1}\ge\log_2 L-1\). Every 54 consecutive states therefore contain a height at least \((\log_2 L-1)/3\), since 53 exact doublings already exceed that threshold. A univariate rational expression in a collapses to such a fraction by substituting \(-A\). With integer coefficients of magnitude below \(2^E\), a degree q supplies height below \(E+q(E+1)+\log_2(q+1)\), requiring degree at least 1,229,298 somewhere in each block.

The peak is at least 51.04 TB for the explicit fraction, and writing one such component per disjoint block at 320 GB/s costs over 11.74 years on a successful group. Using the lifted moduli \(aN_a=A+a\) extends the same argument through j equal to b even without a prime. Among the 219 denominator primes only 5 and 41 have three of pure two-power order. Only denominators 5 and 41 can be supported on these alone. Any larger group has a modulus on which no pure squaring reaches either sign of one. The corresponding time exceeds 19.36 years. These bounds apply to the fixed common-fraction representation and its specified writes. Streaming other information, splitting the group and directly computing the final count are separate possibilities.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellpacket.py
~~~
