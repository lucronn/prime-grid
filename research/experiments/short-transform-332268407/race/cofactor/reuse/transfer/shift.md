# Can an archived base-3 power be shifted to a nearby modulus?

Across **311,824,937,213 endpoint and shift pairs**, no archived low word
allows direct transfer to a prime neighbor in the ranges below. These pairs
cover **311,177,494,860 distinct odd integers**, including composites.
The check tests a formula for reusing earlier work. A word mismatch alone
leaves the neighbor's primality undecided. [Results](shift.json)

## Model and archive

Let \(M=2^p-1\) and \(e_B(X)=(X-1)/(1+B)+B\). For a standard report
\(B=0\), the archived residue is \(r=3^{M-1}\bmod M\). This covers type 1
and the whole-parent power stored by type 5 cofactor reports. For a type 4
report \(B=1\), the residue is \(r=3^{(M+1)/2}\bmod M\). In both cases
\(0\le r<M\). All word comparisons assume the published bits accurately
describe that canonical integer. [Prime95 definitions](https://github.com/gwoltman/Prime95/blob/17537963b3cbdc5722ee6ae775c929a6238474df/primenet.h#L257)
· [gpuowl type 4](https://github.com/preda/gpuowl/blob/df2bdf2/Gpu.cpp#L658)

The December 16 snapshot contains 2,800 PRP rows and six PRP-CF rows. The
replay verifies their decompressed SHA-256 hashes against the snapshot,
checks base 3 and omits two type 0 rows with unspecified exponent semantics.
Of the retained 2,804 rows, 84 carry error codes. Each conclusion about a
report depends on its accuracy. Removing 138 duplicate rows with identical
\((B,p,\text{word})\) leaves 2,666 endpoints at 2,661 exponents. One of the
six type 5 words also occurs as type 1. [Snapshot manifest](../../wide/b73/snapshot/delta.json)

| Exponent definition | Complete words | Words with final byte hidden |
| --- | ---: | ---: |
| Standard | 2,159 | 478 |
| Half | 11 | 18 |

Write \(N=M+(1+B)h\), choosing even \(h\) for \(B=0\) and any integer \(h\)
for \(B=1\). This gives \(e_B(N)=e_B(M)+h\). Direct transfer means using
\(r3^h\bmod N\) as the new endpoint, with modular inverses for negative
shifts. If \(3^{e_B(M)}=r+MQ\) and \(3\nmid N\), this is correct exactly
when \(N\mid MQ\), or \(N\mid Q\) for coprime moduli. Small \(|N-M|\)
alone supplies no value for the missing term \(MQ\bmod N\).

If \(N\) is prime, Fermat's theorem or Euler's criterion requires
\[
 r\equiv \epsilon\,3^{B-h}\pmod N,\qquad
 \epsilon=\begin{cases}1&B=0,\\ (3/N)&B=1.\end{cases}
\]
These are necessary conditions for a **prime and correct transfer together**.
A method calculating the missing term, using other representatives of \(r\),
combining multiple reports or choosing another exponent falls outside this
check.

## Smaller neighbors

Put \(h=-t\) with
\[
 1\le t\le D(p)=\left\lfloor\frac{190537(p-2)}{301994}\right\rfloor-1.
\]
The replay checks \(3^{190537}<2^{301994}\) by integer arithmetic. Hence
\(3^{t+B}<2^{p-2}\). The positive sign requires \(r=3^{t+B}\). For the
negative sign, possible only in half mode, \(r=N-3^{t+1}\). Each value
lies in \([0,N)\) and exceeds \(M-N\), so adding \(N\) would leave
\([0,M)\). Here \(3^{t+B}>(1+B)t\) and \(4t+3^{t+1}<M\) throughout the
range. The scan grants both signs in half mode, even before considering
the class of \(N\bmod12\).

Write \(t=2j+b\) with \(b=0\) in standard mode and \(b=0,1\) in half
mode. Since \(M\equiv-1\bmod2^{64}\), the two integer expressions for
the required word are
\[
 x_+(j)=3^{b+B}9^j,\qquad
 x_-(j)=-1-4j-2b-3^{b+1}9^j.
\]
For \(i\ne j\), \(v_2(9^j-9^i)=3+v_2(j-i)\) by lifting the exponent.
The linear term in \(x_-\) has difference of valuation \(2+v_2(j-i)\),
so it determines the valuation of the sum. Thus
\[
 v_2(x_\pm(j)-x_\pm(i))=s+v_2(j-i),
 \qquad s=3\text{ for }+,\quad s=2\text{ for }-.
\]
First require the word to agree with \(x_\pm(0)\) modulo \(2^s\).
Once the lowest \(k\) index bits agree, setting bit \(k\) flips the
predicted bit \(k+s\) and preserves all lower bits. This uniquely recovers
29 index bits, enough because the largest \(D(p)\) is 630,929,755.
Check the full word and range afterward. Trying all 256 values for each
hidden byte yields **143,003 inversion attempts** covering 311,824,764,733
pairs. None matches.

## Larger neighbors

For \(1\le h\le128\), put \(d=(1+B)h\), \(u=3^{h-B}\). Since every
archived \(p\) is odd and exceeds 2, \(N\equiv7+d\bmod12\). Omit
multiples of 3, including the case \(B=h=1\). In half mode use
\(\epsilon=1\) for \(N\equiv1,11\bmod12\) and \(-1\) otherwise.
The congruence \(ur\equiv\epsilon\bmod N\) has a unique solution in
\([0,N)\) given by
\[
 j=(-\epsilon N^{-1})\bmod u,\qquad
 r=(\epsilon+jN)/u.
\]
Here \(u>1\) and \(1\le j<u\). A true source residue must also be below
\(M\). The low-word condition alone suffices to reject every case.
Evaluate \(N\bmod u\) using modular exponentiation and the word via
\((\epsilon+j(d-1))u^{-1}\bmod2^{64}\). Compare only the visible bits.
Of 172,480 pairs, 113,219 survive the factor 3 check. None matches.

## Counting and replay

Five exponents supply both modes. At any such exponent the half-mode
range includes every standard-mode neighbor. Ranges at different
exponents are disjoint because \(p\ge332{,}192{,}831\) and every
distance is below \(2^{31}\). Counting each integer once gives
311,177,322,700 smaller and 172,160 larger neighbors.

Run `rtk proxy nice -n 19 python3 -B shift.py` here. The replay compares
the full calculation with the saved JSON. It checks 2,881 small direct
residues using modular powers at eight exponents from 67 to 1,231,
1,030 inverse-lift cases including high-bit corruptions, and four
synthetic positive matches with hidden bytes. [Replay code](shift.py)
· [Expected results](shift.json)
