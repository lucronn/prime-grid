# Two missing bits for the reciprocal square

## Protocol · December 20, 2026

Take the [same compact TF14 panel](prime_norm_window_wheel_narrowfold.md)
at \(r=166096404,\ n=2^{22},\ u=3+6i,\ i<2^{27}\)
with two split fields of product \(Q>.99169\cdot2^{128}\).
Parity suffices at 8.25M. The 8M cap reaches \(3.603\cdot
2^{128}\). Try reconstructing the folded outputs modulo
eight from the bottom two input bits, paired with residues
modulo \(Q\). The possible saving on a common 8.25M
workload is at most \(1/33\) before overhead.

1. Extend the prime-researcher agent's phase permutation
   to a square over a binary-power coefficient ring.
   Use \(g=\gcd(n,r),\ m=n/g,\ \lambda(-r/g)=1\bmod m\).
   With \(Y^g=L,\ L^2+uL+1=0\), test the carry rule
   \(T^m=2Y^\lambda\) for the phase variable. Pack the
   two-dimensional square into one ordinary polynomial
   multiplication. Verify the correct inverse map,
   repeated phases, negative powers, the division by
   \(L\), both signs of \(u\), and the integer coefficient
   bound. Against a direct weighted convolution run
   every \(2\le n\le23,\ 3n\le r<5n\), with multipliers
   \(3,-9,15,-21\), signed deterministic digits from
   seed 20261220345, and bit depths two and three.
   Test dropping the phase twist, using only one bit at
   depth three, and omitting the weight-two terms.
   Include modular lift controls just inside and at the
   ambiguity threshold.
2. Test the agent's additive-information obstruction
   on every nonfixed inner pair by enumerating the
   translation kernel of the bilinear forms modulo
   four and eight. Check all three nonzero parity
   combinations, both block placements, both weights
   and all odd coefficient classes. Confirm the exact
   phase counts independently across the grid. This
   is a bound on separate site summaries. Compare it
   to the cost of a shared convolution.
3. Charge the extra bits and the packed multiplication
   at the actual size. For the specified materialized
   packing, compare writing and reading just those
   integers at 320 GB/s with the old saving per square.
   Keep the same proof, replay, supply and conditional
   prime rate. Do not credit a speedup without paying
   the auxiliary cost. One low-priority M4 thread,
   under three CPU seconds intended. No new candidate
   labels, GPU or cloud.
4. If the price fails, test a separate idea. Small random
   carries can center each fixed input digit while
   preserving the represented residue exactly. Seek
   a tail bound on the entire workload, including reuse
   of one threshold table across all steps, and a clear
   distinction between arithmetic error and deterministic
   primality proof.

## Result

The two low input bits suffice for the two extra output
bits. The packed implementation costs more in transfers
alone than the modeled saving. A separate per-site
linear summary also has to retain most of the low bits.

### A phase variable and a block variable

Let \(e_j=\lceil rj/n\rceil,\ F_j=ne_j-rj\).
For \(0\le j<n\) write \(t_j=F_j/g\) and
\(j=\lambda t_j+m q_j\). This gives a bijection onto
\((t_j,q_j\bmod g)\) by recovering \(j\bmod n\).
In the coefficient ring modulo four or eight use
\[
      L^2+uL+1=0,\qquad Y^g=L,\qquad T^m=2Y^\lambda .
\]
Here \(L\) records one block. It is a unit and
\(L^3=(u^2-1)L+u=u\), so \(L^6=1\) in either ring
for odd \(u\). Use the polynomial
\[
      \sum_{j<n}(x_j+Lx_{j+n})Y^{q_j}T^{t_j}.
\]
For \(j+k=\ell+hn\), write \(t_j+t_k=t_\ell+vm\).
The ordinary weight is \(2^{e_j+e_k-e_{j+k}}=2^v\).
Also \(q_j+q_k+\lambda v=q_\ell+gh\).
Thus squaring, reducing the phase, and reading the
output in the basis \(Y^{q_\ell}T^{t_\ell}\) inserts
exactly that weight and the block shift \(L^h\).
Divide by \(L\) for the centered fold. This extends
the prime-researcher agent's parity construction
to the two required binary-power rings, including
the weight-two diagonal terms. Replacing any input
by a congruent value modulo \(2^{k-1}\) preserves
its square modulo \(2^k\), for \(k\ge2\), by expansion.

Reduce the input to \(Y\)-degree below \(2g\).
Use integer slot \(t(4g-1)+b\) for \(T^tY^b\).
No two output monomials overlap. Each raw slot in the
square has at most \(2n\) ordered terms, each at most
nine for two-bit coefficients. Packing with
\(\operatorname{bitlength}(18n)\) bits per slot
therefore requires no inter-slot carries. With output
residues modulo eight and odd \(Q\), the value in
\([-4Q,4Q)\) is unique by CRT. The endpoints
\(-4Q,4Q\) alias, and the actual cap is below
\(3.633Q\) even at the conservative field product.
The existing carry bounds use the true integer cap.

### Why a separate short summary is difficult

At site \(\ell\), the partner of \(j\) is
\(\ell-j\bmod n\). Weight one occurs for
\(F_j\le F_\ell\), giving \(F_\ell+g\) ordered
partners. Set the at most two self-paired positions
to zero. Let \(f_1,f_2\) be their counts at the two
weights. The other pairs are disjoint. After dividing
out the common factor two, the bilinear matrices
for the two rows are
\[
 \begin{array}{c|cc}
 h & A & B\\ \hline
 0 & \left(\begin{smallmatrix}-u&1\\1&0\end{smallmatrix}\right)
   & \left(\begin{smallmatrix}-1&0\\0&1\end{smallmatrix}\right)\\
 1 & \left(\begin{smallmatrix}1&0\\0&-1\end{smallmatrix}\right)
   & \left(\begin{smallmatrix}0&1\\1&-u\end{smallmatrix}\right).
 \end{array}
\]
Each matrix and their sum is invertible modulo two,
hence also modulo \(2^{k-1}\). For weight \(w\) a
translation preserving the bilinear value for every
input has each component zero modulo \(2^{k-1}/w\).
This follows by varying one input at a time in the
translated difference. Those component conditions
also suffice. Since a homomorphic summary can identify
only inputs differing by periods, even with arbitrary
decoding its bit count for one such row is at least
\[
 2(k-1)(F_\ell+g-f_1)+
 2(k-2)(n-F_\ell-g-f_2).
\]
For \(k=3\) this reaches at least \(4n-8\) at the
largest phase. This bound is for an input summary used
alone. It does not charge the same data twice across
sites or apply to a decoder also given the large CRT
residues.

### Replay and cost

The [replay](prime_norm_window_wheel_lowfold.py)
verified 4,400 squares, 138,336 coefficients, 8,646
phase counts and 13,056 translations in 96 forms.
At depths two and three, omitting weight two failed
1,997 and 2,006 times, and omitting the twist failed
1,639 and 1,910 times. Using one bit at depth three
failed on 2,193 of 2,200 squares. The CRT endpoint
controls behaved as predicted.

At the actual 8M length \(g=4\). The packed input
has 15,728,633 slots of 27 bits, consuming 53,084,137
bytes and producing 106,168,273 bytes. Writing and
reading both once moves 318,504,820 bytes. With
materialized global-memory stages and 320 GB/s, this
costs at least .99533 ms, before multiplication or
unpacking. The 8.25M to 8M difference at the existing
spectral price is only .25855 ms. Fusing or replacing
the packing would require its own cost calculation.

Keep the prior TF14 supply and 9,287,794 primaries,
independent rate \(14e^\gamma/332192809\), .002002
debit, screening, handoffs, 75 days and independent
replay. On the same two wide fields, .50 at 8.25M
costs 834,168.55 modeled years. An auxiliary operation
priced at zero gives 808,890.73 years, a 3.03% saving.
Charging only the stated traffic gives 906,202.40
years, 8.64% more work or .921 times the baseline
speed. The [direct calendar](prime_norm_window_queueprice.md)
continues to lead near 138,000 years.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_lowfold.py
~~~

One M4 thread used .88 CPU and .90 wall seconds, peak
20,807,680 bytes. No GPU, cloud, production labels or
target powers.
