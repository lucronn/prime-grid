# Computing the divisor inputs and testing binary recurrences

I generated both [decoder inputs](grid_parallel_auxread.md) at reduced size using a logarithmic derivative and a unitary divisor convolution. All 15,329 indices coprime to six through 45,985 agreed with an independent calculation from factorizations. The recurrence took 0.129 CPU seconds. Five direct Euler powers took 1.91 microseconds in the same Python process. This dense calculation was about 67,000 times slower on that small example. It generated many extra coefficients.

A finite width bound below also applies after extracting the common stride \(2^m L\). On that progression a binary linear recurrence needs width at least \(2^{466095}\) for one specified valuation equality test. Even the individual binary digits of the valuation of F require width at least \(2^{16072}\) for some digit. This result concerns the full progression. Restricting to the actual smooth multipliers or computing just the final ratio could avoid it.

[Replay](grid_parallel_auxprod.py) · [Earlier eta calculation](grid_record_eta.md) · [Family constants](grid_parallel_transfer.md)

## Generating the two inputs

Write \(F(n)=\sum_{d\mid n}\chi(d)d\), \(\chi=(3/\cdot)\),
\(U(n)=\sum_{c\mid n}\Delta^{\omega(c)}F(n/c)\) and
\(\Delta=-2^{m-1}L^2K\), with K odd. The eta calculation gives
\[
 S(z)=\sum_{n\ge1} F(n)z^n
 =z(T_5'/T_5-T_1'/T_1),\qquad
 T_b=\sum_{k\in\mathbb Z}(-1)^k z^{6k(k-1)+bk}.
\]
Both denominators have constant term one, so truncated Newton inversion works modulo powers of two.

For c coprime to six, assign each full prime power in c independently to a color. Group assignments by their r nonempty colors. For every nonnegative integer \(\Delta\), this gives
\[
 \Delta^{\omega(c)}=
 \sum_{\substack{5\le a_1<\dots<a_r,\ \prod a_i=c\\
                  \gcd(a_i,a_j)=1\ (i\ne j)}}
 \Delta(\Delta-1)\cdots(\Delta-r+1),
\]
including the empty assignment at \(c=1\). Both sides are polynomials in \(\Delta\), so it also works at negative integers. Generate the blocks in increasing order by appending any larger integer coprime to six and the current product. For each c add its weight times \(S(z^c)\), retaining indices coprime to six. This produces the coefficients of U with no input factorizations.

The replay used \(m=4,\ L=1,\ K=1+2^{16}\) and modulus \(2^{62}\). It read counts on nine subsets of \(1+16j^2\), \(j=1,5,7,11,13\), and the composite \(1+16(1+144\cdot16)=36881\). The five individual powers below concern the toy family only. At \(B=17\cdot401\), the valuations were 8 and 6. Using 52 bits after normalization recovered both positions 1 and 5. For this pair \(J=25\), and \(P(X)=(X+3)(X+51)\) has coefficients below \(2^{16}\). The two rounding bounds from the decoder hold at these parameters. FLINT factorizations served only for the independent checks.

The measured times were 0.0784 seconds for S and 0.0504 seconds for the tilted series. At prize scale, even writing the explicit Jacobi denominator through one label needs more than \(2^{166096402}\) nonzero terms, since \(1\le k\le 2^{166096403}\) gives exponents below \(2^{332192810}\) and distinct coefficients. The finite bounds below test whether a small binary state could bypass these dense series.

## A rank test at a single binary split

For the rest of this note \(m=160044210,\ R=2^m\). A width-w linear digit recurrence reading high bits then low bits (or the reverse) gives a matrix of answers at a fixed split that factors through w coordinates. Transitions may depend on the bit position. Use fixed-length strings padded by zeros. A submatrix \(2^v I_r\bmod2^{v+1}\) requires \(w\ge r\) even over a residue ring. In a proposed narrower factorization lift the right factor to integers. Its columns are linearly dependent over the rationals. Clear denominators and remove the common gcd to obtain an integer kernel vector with an odd entry. Reduction would put this vector in the kernel of \(2^v I_r\), which is impossible. The indicator of valuation exactly v likewise gives \(I_r\) over the field of two elements.

For any squarefree d coprime to six put \(v=v_2(F(d))\). For positive b coprime to \(6d\),
\[
 F(db)\equiv2^v[b\text{ square}]\pmod{2^{v+1}},
\]
because \(F(b)\bmod2\) counts its divisors modulo two. This holds for U as well if \(v+1\le m-1\), since \(U(n)\equiv F(n)\pmod{2^{m-1}}\). Construct diagonal entries \(n_i=d x_i^2\), and use each high block with each low block. The goal is to keep every cross entry divisible by d with quotient coprime to \(6d\), but too close to \(n_i\) for the quotient to be any different square.

### Direct input n

Let \(P=\prod_{5\le p\le2000000}p\) over primes. Use \(d=2000153\), a verified prime equal to 41 modulo 48, so \(v=3\). Take \(t=166096395,\ k=t+1-m=6052186\). Since \(d=1\bmod8\), an odd root \(x_0\) of \(d x^2=1\bmod R\) exists. Choose \(0<x_0<R/2\) and
\[
 x_i=2^t+x_0+iR/2,\qquad 0\le i<2^k .
\]
All \(n_i=d x_i^2\) are 1 modulo R and in \((2^{332192810},2^{332192813})\). Their low \(t+1\) bits are distinct since \(v_2(n_i-n_j)=m+v_2(i-j)\). The gaps to every different d times a square exceed \(2^{t+1}\).

Keep x coprime to \(3Pd\). At least half the original indices are in complete periods modulo \(3Pd\), since \(P\mid L<2^{3026094}\). The unit density is at least \(\prod_{j=2}^d(1-1/j)=1/d>2^{-21}\). From the survivors take the most frequent residue of the high block modulo \(3Pd^2\). This leaves at least \(2^{6052186-22-3026094-44}=2^{3026026}\) indices. Every cross entry is congruent to its column's diagonal modulo \(3Pd^2\), so has exactly one factor d, equals 17 modulo 24, and avoids every prime through two million. The gap condition gives the claimed identity matrix at \(v=3\).

### Compressed input \(z=(n-1)/(RL)\)

This time even the residue one modulo the exact L is fixed. Require \(z=L\bmod8\), as for \(z=WLj^2\) on the smooth grid. The proof needs a positive squarefree d with
\[
 d<2^{1600000},\qquad d=17\bmod24,\qquad
 (d/p)=1\quad\text{for every }p\mid P .
\]
Here is a short existence proof. Put \(X=2^{1600000}\), \(r=\omega(P)=148931\) and \(P<2^{2883351}\). Sum over \(a<X,\ a=17\bmod24,\ (a,P)=1\) the weight
\(\prod_{p\mid P}(1+(a/p))\). Its principal term is at least
\(X\varphi(P)/(24P)-2^r>X/2^{26}-2^r\), by inclusion and exclusion and the same telescoping density bound.

For each \(s\mid P,\ s>1\), the nonprincipal term uses the primitive quadratic character modulo s. Exclude primes dividing \(P/s\) by inclusion and exclusion. Each of the \(2^{r-\omega(s)}\) sums left is a character sum over a consecutive interval up to a constant sign, since the progression step is invertible modulo s. Its magnitude is at most \(\sqrt{s}(1+\log s)\). Indeed Fourier inversion gives Gauss sums of magnitude \(\sqrt s\) at unit frequencies and zero elsewhere. Bound the geometric sum at frequency h by \(s/(2\min(h,s-h))\) and sum the harmonic series. Since \(2^{r-\omega(s)}\le\sqrt{P/s}\), the total nonprincipal error is at most \(2^r\sqrt P(1+\log P)<2^{1590630}\). Thus a suitable a exists. Its squarefree part d preserves all the residues, as squares of units modulo 24 are one.

An inverse square root of d now exists modulo \(RL\) by lifting at each prime power. Set
\[
 a=\lfloor\log_2 d\rfloor,\quad
 t=166096405-\lfloor a/2\rfloor,\quad
 k=t-m-3026094\ge2226102 .
\]
Choose the first inverse square root \(x_0>2^t\) in one fixed class modulo \(RL/2\). Put \(x_i=x_0+iRL/2,\ 0\le i<2^k\), and \(z_i=(d x_i^2-1)/(RL)\). Then
\(v_2(z_i-z_j)=v_2(i-j)\), so all low k-bit blocks are distinct. Every recombination changes n by less than \(RL2^k<2^t\), less than the gap to any other d times a square. All recombinations are in \((2^{332192810},2^{332192815})\) since \(2^t<x_i<2^{t+1}\) and the lower endpoint has at least one integer step in x as margin.

Keep \(z_i=L\bmod8\), one index class in eight. In that class at least half the indices are in complete periods modulo \(3d\), with \(x_i\) a unit on over half of each period. Indeed every prime of d exceeds two million and \(\omega(d)\le80000\), so a union bound suffices. At least \(2^{k-5}\) indices remain. Writing \(z_i=2^k H_i+B_i\), keep one common high residue \(H_i=H_*\bmod3d\), losing a factor at most \(2^{1600002}\).

For each \(p\mid d\), put
\[
 A_j=(1+RL(2^kH_*+B_j))/d,\qquad
 C_i=-RL2^k(H_i-H_*)/d .
\]
Both are integers and the cross quotient is \(A_j-C_i\). On the diagonal \(A_i-C_i=x_i^2\ne0\bmod p\). Color the residues modulo p independently red or blue with equal probability. Keep i if \(A_i\) is red and \(C_i\) blue. Some coloring keeps at least one quarter of the indices and ensures that all remaining cross quotients are units at p. Repeat at each prime of d. The high congruence also preserves the diagonal value modulo three. All cross entries are 17 modulo 24.

The resulting matrix has order at least
\[
 2^{2226102-5-1600002-160000}=2^{466095}.
\]
Its valuation parameter satisfies \(v\le\log_2 d+\omega(d)<1680000\). Both F and U therefore have the asserted submatrix. The replay independently factors two reduced eight-by-eight matrices, including a compressed case with \(d=17\cdot73\).

### Reading the valuation itself in binary

Since every local geometric sum is nonzero and \(|F(n)|\le n(1+\log n)\), the valuation of F fits in 29 bits throughout these intervals. Suppose all its bits can be read by binary linear recurrences of width at most w over the field of two elements. The matrix matching any one bit to its prescribed value has rank at most \(w+1\), allowing a complement. Their entrywise product is the valuation equality matrix, of rank at most \((w+1)^{29}\) by multiplying out rank-one decompositions. Thus at least one bit needs width at least \(2^{16072}\) on the compressed progression, or \(2^{104345}\) on the direct one.

For comparison, separate Euler powers for all the smooth labels need fewer than \(2^{59}\) modular squarings. The width bounds exclude small linear digit representations yielding these coefficients or their specified valuation indicators over the stated progressions. The constructed indices are composites. The proof gives no such lower bound on the sparse set \(z=WLj^2\), on nonlinear algorithms or on a direct readout of \(U/F\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_auxprod.py
~~~
