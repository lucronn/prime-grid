# Small signed divisor tests for the 27-bit quartic family

Modulo 16 the proposed equality holds for **every label**. Modulo 9
it reduces to counting ordered pairs of triangular numbers modulo 9.
An exact finite digit reader for this test on the entire aligned
progression is impossible. The finite subset of grid indices could
still admit a specialized calculation.

One additional trial prime, 2,277,377, proves the signed test modulo
8,192 fails at **61 labels** among the 36,059,424 survivors through
2,097,152. Testing the divisor directly gives the same eliminations.
The replay prints the masks, with coordinate zero the least significant
bit. This count is relative to the indicated cutoff.

[Replay](grid_inspector_signedsmall.py) · [Grid](grid_inspector_union.md) ·
[Screen cutoff](grid_inspector_prune.md) · [Earlier shifted eta test](grid_record_eta.md)

## Which bits are automatic?

Write \(N=1+(8Q)^4\), \(Q=B V_A\) from the grid. Then Q is odd and
prime to three, \(N=17\bmod48\) and \(1-N=4096\bmod8192\).
Every prime dividing N is 1 modulo eight, by the order of \(8Q\).
Use \(\chi_3(d)=1,-1,0\) at \(1,2,0\bmod3\) and
\(S(N)=\sum_{d\mid N}\chi_3(d)d\). Complementary divisors have
opposite signs. Choose d of sign +1 in each pair. With \(d=1+8u\),
\[
 d-N/d=16u\bmod32.
\]
Thus \(S=1-N\bmod16\) always. The first possible difference is
\[
 \frac{S(N)}{16}\bmod2
 =\#\{d\mid N:d=25\bmod48\}\bmod2
 =[q^N]\sum_{a,b\ge0}q^{(48a+25)(48b+41)}\bmod2.
\]
This is a necessary parity test. It vanishes whenever at least three
prime factors occur with odd exponent. Indeed each such prime allows
its exponent in a divisor to be paired as \(2j,2j+1\). The resulting
cube maps affinely into two bits, the character and the parity of
\((d-1)/8\). Every nonempty fiber then has even cardinality.

## An exact triangular reduction

For any \(n=2\bmod3\) put \(a_d=\chi_3(d)d\). Then \(a_d=1\bmod3\),
\(a_da_{n/d}=-n\) and \((a_d-1)(a_{n/d}-1)=0\bmod9\). Consequently
\[
 2S(n)=(1-n)\tau(n)\bmod9,\qquad
 S(n)=1-n\bmod 3^h \iff \tau(n)=2\bmod 3^h
 \quad (h=1,2).
\]
Here \(\tau\) counts positive divisors. For squarefree inputs these
conditions require respectively an odd number of prime factors or a
count equal to 1 modulo 6. Seven distinct prime factors would pass
both tests.

At grid labels every prime factor is 1 modulo four. For
\(M=(N-1)/4=1024Q^4\) the two-square theorem gives
\[
 \tau(N)=\frac{r_2(N)}4=[q^M]\psi(q)^2,\qquad
 \psi(q)=\sum_{j\ge0}q^{j(j+1)/2}
         =\prod_{j\ge1}\frac{(1-q^{2j})^2}{1-q^j}.
\]
Indeed ordered triangular indices j,k map to the representation
\((j+k+1,j-k)\), selecting exactly one rotation in each orbit of four.
Modulo three \(\psi(q)^2=\psi(q^3)/\psi(q)\). This simplifies the
series but does not supply a fast coefficient extractor.

## Independent residue columns

Every label is on \(n_t=4097+Lt\) with \(L=3\cdot2^{2234}\).
All factors of Q are \(\pm1\bmod2^{2220}\), so taking fourth powers
and multiplying by 4096 gives this alignment. Consider four sequences
on the **entire** progression.

* The indicators of \(S(n_t)=1-n_t\) modulo 3, 9 and 8,192.
* The indicator of \([q^{(n_t-1)/4}]\psi^2=2\bmod9\).

For any \(m=2^e\) or \(3^e\) the m columns at \(t=ma+j\),
\(0\le j<m\), contain an identity matrix of order m, simultaneously
for all four sequences. This also holds for their conjunction.

Fix the desired diagonal column i. For each other j choose distinct
primes \(p_j,r_j>m\) with \(p_j=1\bmod8,\ r_j=1\bmod8192,\ r_j=2\bmod3\).
Dirichlet's theorem supplies them. Prescribe \(p_j^8\parallel n_{ma+j}\)
and \(r_j\parallel n_{ma+j}\) by setting the value equal to the
corresponding prime power modulo the next power. Chinese remaindering
chooses a progression of a, since \(Lm\) is invertible there. At
column i neither prescribed prime divides the value, by subtraction.
The column-i constant is also coprime to six. Thus the progression for
column i is primitive and Dirichlet supplies a positive a making it prime.

In every other column \(9\mid\tau\), and the two-square coefficient
\(\sum_{d\mid n}\chi_{-4}(d)\) is also divisible by nine from the
\(p_j^8\) component. The independent factor \(1-r_j\) in S forces
zero modulo 8,192, while \(1-n_t=4096\bmod8192\). All four tests
therefore fail there, and all pass in column i.

A reader consuming the low digits first needs at least m states after
e digits. A linear representation over any field also needs dimension
at least m by rank. This obstruction applies even to the equality bit
alone. The prime progressions do not bound the size of the witness
indices or force those indices into the finite quartic subset.

## Measurements

The replay enumerated all 333 odd Q below 1,000 prime to three.
FLINT found 58 prime labels. The moduli 16, 32, 8,192, 3 and 9
eliminated respectively 0, 46, 263, 170 and 275 labels. No composite
in this finite panel passed the mod-nine condition. Direct triangular
counts also agreed through
\(Q=17\).

For actual labels the replay joins 13 low coordinates to 14 high
coordinates against all four fourth roots of minus one modulo each
trial prime power. It recomputes N modulo the next power and checks
the earlier trial primes by direct substitution. At 4,129 squared,
39 masks matched. Exactly 16 survived trial division through 4,096
with exponent two, forcing \(3\mid\tau\). The larger screen already
removes these. At 2,277,377 there were 242 matches, of which 61
survived through 2,097,152 with exponent one. These leave 36,059,363
after that single additional trial. The general coefficient calculation
for the remaining labels is open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_signedsmall.py
~~~
