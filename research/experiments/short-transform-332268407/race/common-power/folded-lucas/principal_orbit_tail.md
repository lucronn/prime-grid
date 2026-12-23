# An exact part of the two-square search at 100 million digits

Across the full 67,108,864-label progression, every solution with \(2^{83048201}\mid y\) belongs to one of **6,689 square-multiplier labels**. None of those labels occurs in the current selection of 4,798,529. The [packed sieve](principal_orbit_tail.cpp) excluded 798,037,878,208 combinations of a label and a possible coordinate in 2.90 user CPU seconds. The remaining points in this part of the search have explicit formulas.

The result clears a group of coordinates across the whole pool. It eliminates zero additional candidates. The [full stream](principal_orbit_sampler.md) visits positive multiples of four coprime to three. Fewer than one in \(2^{83048198}\) of those positions fall in the group just resolved. At the opposite end of the range, even testing local solvability at every prime through 100 million leaves over \(2^{160334865}\) possible offsets **per eligible label** in a single layer. The final decision still requires the missing layers or a way to obtain their combined parity.

[Bounds and independent reduced-size checks](principal_orbit_tail.py) · [Current selection](principal_onenorm.md) · [Limits on approximating Fourier summands](principal_orbit_fourier.md)

## Reduction to small offsets

Let \(j=83048201,\ m=4j+3,\ k=2+3t,\ 0\le t<2^{26},\ K=3\cdot2^{26}-1\). Consider
\[
             x^2+y^2=1+k2^m,\qquad x=1\bmod4,\quad y>0,\quad b=\nu_2(y)\ge j .
\]
The choice of sign of x is unique for each positive odd first coordinate. Primality of these numbers equals the parity of all primitive points with this sign convention, by Gaussian factorization and the absence of higher powers. Here we can classify even the imprimitive possibilities in the stated range.

If \(x=1\), then \(k=2r^2,\ y=2^{2j+2}r\), for \(1\le r\le10033,\ 3\nmid r\). These are the 6,689 labels in the result.

Otherwise \(|x-1|<2^{2j+16}\) follows from \(k<2^{28}\). Since \(x+1\) is exactly twice an odd number, \(\nu_2(x-1)\ge\min(m,2b)-1\), giving \(b\le j+8\). It follows that \(2b<m\) and the valuation is exactly \(2b-1\). Write
\[
 x=1+2^{2b-1}u,\quad y=2^b d,\qquad
 d^2=2^{m-2b} k-2^{2b-2}u^2-u.
\]
Here d and u are odd, \(u=7\bmod8\) by the equation, and \(u\ne1\bmod3\) since neither coordinate can be divisible by three. Let \(A=2^{4b-2-m}\), which can equal \(1/32\) or \(1/2\). The bound on x gives \(|u|<2^{17}\). A strictly negative \(k-Au^2\) is at most \(-1/32\), making the right side negative. Thus \(|u|\le\lfloor\sqrt{K/A}\rfloor\).

In the equality case \(k=Au^2\), u must equal \(-d^2\). Because u is odd, \(b\ge j+2\), and with \(s=2^{b-j-2}d\) the solutions are precisely
\[
 k=8s^4,\quad x=1-2^{2j+3}s^2,\quad y=2^{j+2}s,
 \qquad 1\le s\le70,\quad 3\nmid s .
\]
These 47 points are primitive and occur on the earlier 6,689 labels with \(r=2s^2\). Each corresponding integer factors by the [previous quartic identity](proth_eta_quartic.md), \(1+4v^4=(2v^2-2v+1)(2v^2+2v+1)\) with \(v=2^{j+1}s\). The entire high-valuation parity is therefore one on 6,642 raw labels and zero elsewhere. Rebuilding the archived mask and intersecting it with the square-multiplier positions gave an empty intersection.

## Exhausting all strictly positive corrections

For each b and allowed u the label interval begins at \(\lfloor(\lfloor Au^2\rfloor+1)/3\rfloor\) and ends just before \(2^{26}\). For every prime \(5\le p\le397\) require
\[
 3\cdot 2^{m-2b}t+2\cdot 2^{m-2b}-2^{2b-2}u^2-u
 \quad\text{to be a square or zero modulo }p.
\]
The first four primes give a wheel of size 5,005. For each surviving position modulo the wheel, process the corresponding progression in words of 64 positions. For each subsequent prime the word sequence repeats after p words, and changing the starting offset rotates the sequence since the coefficient of the word index is a unit. The next 14 primes use intersections of these words. Direct modular lookups test the remaining set bits. All arithmetic in this test uses at most 64 bits, with the powers of two reduced separately modulo each prime.

| b | Signed offsets | Strictly positive cases | After word intersections | Final |
|---:|---:|---:|---:|---:|
| 83,048,209 | 1 | 22,369,621 | 216 | 0 |
| 83,048,208 | 1 | 64,312,661 | 590 | 0 |
| 83,048,207 | 3 | 147,674,453 | 1,337 | 0 |
| 83,048,206 | 13 | 585,487,699 | 5,210 | 0 |
| 83,048,205 | 53 | 2,337,425,399 | 21,169 | 0 |
| 83,048,204 | 209 | 9,351,598,685 | 85,302 | 0 |
| 83,048,203 | 836 | 37,406,106,474 | 339,152 | 0 |
| 83,048,202 | 3,345 | 149,624,577,848 | 1,360,809 | 0 |
| 83,048,201 | 13,377 | 598,498,325,368 | 5,441,797 | 0 |
| **Total** | **17,838** | **798,037,878,208** | **7,255,582** | **0** |

The C++20 replay compiled at optimization level 3 checked 28,667,592 reduced positions by direct modular arithmetic, including 3,609 positive controls. The full run used one low-priority CPU thread and 2.35 MB peak resident memory. The Python replay independently enumerated the offset ranges and compared the formula with direct y enumeration on three smaller problems, matching all 122 points. Those included the strict positive case \(m=35,\ k=1847,\ b=10,\ u=15,\ d=1241\).

A second [full verification](principal_orbit_tail_verify.cpp) reverses the list with \(k=K-3r\). For \(b=j+h\), divide the square by \(4^{j-1-h}\) modulo each odd prime to obtain the equivalent test
\[
              32K-16^h u^2-96r-4^{1+h-j}u.
\]
This version uses a wheel of \(5\cdot7\cdot11\cdot17\), scans u by its two classes modulo 24, and packs 16 large primes in descending order. It found 1,263,759 intermediate hits and zero survivors on the same 798,037,878,208 pairs. A direct integer-square control at \(m=35\) agreed on all 253 hits in 7,161,970 pairs. A second run used 1.48 user CPU seconds and 2.38 MB of peak resident memory.

## What happens in the largest layer

Take \(b=2,\ x=1+8u,\ y=4d\). At every eligible k the search includes \(1\le u\le2^e,\ e=\lfloor m/2\rfloor-3=166096400\), since
\[
             d^2=F(u)=k2^{m-4}-4u^2-u>0
\]
throughout that interval. Restrict to \(u=3\bmod24\). Then \(F(u)=1\bmod24\), so there are odd square roots locally at two and unit roots at three to every precision. Fix \(X=100000000\). For every prime \(5\le p\le X\), the discriminant of F is precisely the candidate \(n=1+k2^m\), a unit modulo p by the archived sieve. With \(\chi\) the Legendre symbol at p, the number of u classes where F is a **nonzero** square is
\[
                \frac{p-1-\chi(-1)-\chi(n)}2\ \ge\ \frac{p-3}2 .
\]
Indeed the quadratic character sum is \(-\chi(-1)\) by completing the square and the zero count is \(1+\chi(n)\). Each unit square root lifts to every prime power. Each pair is locally primitive at the primes tested.

Let P be the product of those \(l=5761453\) primes. The replay counts them by sieving the distinct quotients \(\lfloor X/i\rfloor\) and checks the formula on 16,712 local examples. Since \(24P<2^{5+27l}<2^e\), whole periods cover at least half the interval. The Chinese remainder theorem gives at least
\[
 \frac{2^{e-1-l}}{24}\prod_{5\le p\le X}(1-3/p)
 \ \ge\ \frac{2^{e-1-l}}{X(X-1)(X-2)}
 \ >\ 2^{160334865}
\]
surviving integer offsets. The middle inequality extends the product to all integers from 5 to X and telescopes. This lower bound applies even when all powers of those primes are available for local square tests. It concerns candidates for u considered individually. A method aggregating many u without listing them, or enforcing the actual integer size of the square root jointly with its residues, could bypass it.
