# Computing the two ends of a shared binomial product

For the 7,825,962 [screened nonsquare positions](proth_rough.md) I
computed two blocks of 1,032 bits each at the actual prize scale.
One is the leading binary mantissa of a positive rational number. The
other is a residue of the same rational modulo a power of two, after
dividing out a known power of two. **Neither block supplies the real
fractional windows** that identify prime positions. Even together
they allow every possible fractional numerator at any given odd
denominator if we discard the product structure. [Replay](proth_dyadic.py)

## A common product with just one term per binary scale

Put \(m=332192752,\ a=5^{24},\ B=a2^m,\ K=m+56\), and use
\(n_v=1+Bv\) as in the [window decoder](proth_windows.md). Define
\[
 C_i=\binom{2^i}{2^{i-1}},\qquad F_K=\prod_{i=1}^K C_i,\qquad
 Y=\frac{F_K^2}{\ell}\sum_v\frac{v}{n_v}.
\]
The prime \(\ell\) is chosen from the same range as in the decoder.

Every integer from 1 through \(2^K\) divides \(F_K\). Indeed for
each prime power \(t=q^j\le2^K\), at its first crossing
\(2^{i-1}<t\le2^i\), the term
\[
        \lfloor 2^i/t\rfloor-2\lfloor 2^{i-1}/t\rfloor
\]
in the valuation of \(C_i\) equals one. At every other scale the
term is nonnegative. Sum over \(j\) to include multiplicities.

Every prime power dividing a composite input is below \(B\) by the
sieve and the [proper-power exclusion](proth_unit.md). Every prime
input exceeds \(2^K\) because \(v\ge7\) here and \(a>2^{55}\).
All prime factors of the binomial product are at most \(2^K\).
Thus \(F_K^2/\ell=F_K(F_K/\ell)\) is an integer divisible by all
composite inputs and coprime to every prime input.

Let \(P=\prod n_v\) and \(R=\sum vP/n_v\). Each \(n_v\) is coprime to
\(R\), by pairwise coprimality and \(\gcd(v,n_v)=1\).
Consequently \(Y=F_K^2 R/(\ell P)\) has denominator exactly the
product of the prime inputs after reduction. The [random-divisor
argument](proth_windows.md) applies with the fixed numerator \(F_K^2R\).
The product has just \(K\) binomial terms, but its last term alone
has more than \(2^K-K-1\) bits by the central binomial bound.

## Low residues in a few hundred steps

Write \(U_i=C_i/2\) and define a polynomial over the 2-adic integers
\[
 T_i(X)=\prod_{\substack{0<j<2^i\\ j\ \text{odd}}}(1+2^i X/j).
\]
Separating even and odd indices in the binomial product and splitting
the odd indices into two halves give
\[
 U_1=1,\quad U_{i+1}=U_i T_i(1),\qquad
 T_1=1+2X,\quad T_{i+1}(X)=\frac{T_i(2X)T_i(2X+1)}{T_i(1)}.
\]
All denominators are odd. The coefficient of \(X^r\) in \(T_i\)
is divisible by \(2^{ir}\), so at precision \(w\) its degree is
strictly below \(w/i\).

For \(i\ge2\), pair \(j\) and \(2^i-j\) to obtain
\[
 T_i(1)=\prod_{\substack{0<j<2^{i-1}\\j\ \text{odd}}}
 \left(1+\frac{2^{2i+1}}{j(2^i-j)}\right).
\]
The sum of the reciprocal denominators is congruent to
\(-\sum j^{-2}\equiv-\sum j^2\equiv-2^{i-2}\bmod 2^{i-1}\).
Inversion permutes the odd classes, and the sum of the first \(h\)
odd squares is \(h(4h^2-1)/3\). Higher product terms are multiples
of \(2^{4i+2}\). Thus \(v_2(T_i(1)-1)=3i-1\) exactly.

For \(w=1032\), the \(U_i\) stabilize modulo \(2^w\) from index
345 onward. Replacing the tail by one modular power gives
\[
  2^{-2K}Y\equiv
       \left(\prod_{i=1}^K U_i\right)^2 \ell^{-1}
                     \sum_v v \pmod{2^w},
\]
since \(n_v\equiv1\bmod2^m\). Reconstructing the archived sieve
gave \(\sum v=3019920507494544\), of 2-adic valuation four.
In particular, the low block at this precision depends on the list
only through that sum.

## Leading bits without a full factorial

For \(n=2^j\), subtract the main term \(2n-\log_2(\pi n)/2\)
from \(\log_2\binom{2n}n\), and call the correction \(d_j\).
Then
\[
 \log_2 F_K=2^{K+1}-2-K(K-1)/4-(K/2)\log_2\pi
                         +\sum_{j=0}^{K-1}d_j .
\]
The replay computes the first 32 corrections with interval log-gamma.
For later indices use Stirling's expansion in natural logarithms.
Writing \(r=2s-1\), the term from Bernoulli number \(\mathcal B_{2s}\)
summed from \(j=L\) to \(K-1\) is
\[
 \frac{\mathcal B_{2s}}{2s\,r\ln2}
 (2^{-r}-2)\frac{2^{-rL}-2^{-rK}}{1-2^{-r}} .
\]
For a positive real argument the log-gamma remainder is bounded in
magnitude by the first omitted term. Use absolute values and replace
the minus by a plus between \(2^{-r}\) and 2 for the combined error.
[Stirling remainder bound](https://dlmf.nist.gov/5.11#ii)

The exact identity
\[
       \sum_v v/n_v=(N-\sum_v1/n_v)/B,\quad N=7825962
\]
bounds its logarithm by \(\log_2(N/B)\) with error below \(4/2^m\).
Keep \(2^{K+2}\) separate in \(\log_2 Y\). The remaining interval
determines a unique integer part and a unique leading 1,032-bit
mantissa. A second calculation starts the Stirling tail at 48.
Both splits and two modular precisions gave the same output blocks.

## Checks and the missing information

For reproducible endpoint checks the following fixed primes replace
the random draw. The exponent column is \(\lfloor\log_2Y\rfloor-2^{K+2}\).
The low column gives the last 64 bits of \(2^{-2K}Y\) in the 2-adic
calculation. The [program](proth_dyadic.py) checks the SHA-256 of
both complete blocks in big-endian order.

| \(\ell\) | Exponent offset | First 64 real bits | Low 64 bits |
|---|---:|---|---|
| \(2^{219}+185\) | −55,176,031,558,174,174 | e1534855eec7bf1b | 3ff43c41e8704490 |
| \(2^{447}+99\) | −55,176,031,558,174,402 | e1534855eec7bf1b | 81da801e120818b0 |

The endpoint arithmetic, including repeat checks, took 0.34 seconds
in one local single-thread replay after restoring and summing the mask.
At small sizes exact factorial telescoping checked the binomial
product at every \(K=6,\ldots,17\). Six even scales gave 18 inputs,
11 prime, 15 prime-power crossings and eight numerical decoder checks
against independent FLINT primality and base-three Proth results.

Suppose the leading real bits constrain a rational to an interval of
length greater than \(2^t\), and its low residue is \(r\bmod2^t\).
This applies here even for \(t=2K+1032\). For any odd \(D\) and any
\(0\le g<D\) coprime to \(D\), choose
\[
 Y'=L+g/D,\qquad L\equiv r-gD^{-1}\pmod{2^t}.
\]
The allowed real interval always contains such a value. Thus even
fixing the denominator still allows every reduced fractional numerator
given these two blocks alone. A small integer check also varies the
common numerator while preserving its leading and low blocks, its gcd
with \(P\) and the weighted sum, obtaining distinct fractional windows.
Extracting those windows requires additional structure from the product.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_dyadic.py
