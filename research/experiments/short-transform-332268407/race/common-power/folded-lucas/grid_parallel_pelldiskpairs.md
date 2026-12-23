# Reading a reflected pair from the primary rows

On the [shifted disk](grid_parallel_pelldiskstride.md) the positive
rows alone give the XOR of two marks by taking a first difference.
At the first trial survivor \(\ell=61\), the reflected number is
divisible exactly once by 7, so its mark vanishes. This leaves just
**591 specified coefficient bits in 32 rows** for the original mark.
The cost of obtaining those bits at depth 332,192,805 is still open.

The [replay](grid_parallel_pelldiskpairs.py) also covers the midpoint
\(J=L/2\) and checks the individual distant bands against independent
representation counts. A mark is the parity of positive representations
\(x^2+8y^2=n\). A primality proof is required for any selected number.

## Two consecutive readings

Let \(L=2^h,\ J=2^s Z,\ Z\equiv1\bmod4,\ 0<J<L,\ Q=J^2/(2L)\)
with Q integral. Use a power-of-two length H, at least eight. Assume
\[
 2^s>2H,\quad H\mid4(J-J^2/L),\qquad
 J+2L(H-1)<2^{s-1}\min(J,L-J).
\]
Write \(p(n)\) for a mark, setting it to zero for \(n\le0\).
Take enough scales in the [binary table](grid_parallel_pelldiskmix.md)
to cover all norms through \(1+4J+8L(H-1)\). Work modulo \(z^H\).
Define the two series
\[
 M_\pm=\sum_{0\le\ell<H}p(1\pm4J+8L\ell)z^\ell.
\]
Here \(M_-\) has zero constant term. Write X for the primary
contribution at \(I=J+r\) in the direct jump and Y for all negative
contributions at \(I=J-1-r\), including the distant bands. Then
\[
 M_+=X+Y,\qquad M_-=zX+Y,\qquad
 \boxed{(1+z)X=M_++M_-,\qquad (1+z)Y=zM_++M_-.}            \tag{1}
\]
In particular \(X_\ell+X_{\ell-1}\) reads the two marks at the same
label, taking \(X_{-1}=0\). This cancels the denominator \(1+z\) in
the primary series of the [direct jump](grid_parallel_pelldiskstride.md#three-series-suffice).

To prove (1), evaluate \(z^Q R_h\) at conjugates \(J,J-1\).
The leading squares of their theta denominators are
\((2J\pm1)^2=4J^2+1\pm4J\), respectively. The next terms in the
normalized denominators occur at \(2L-2J\mp1\), outside the prefix
in these grids. Thus the two evaluations give \(M_+,M_-\).

For clarity, at place \(j=J\) or \(J-1\) the largest order numerator
available to a term in row \(g(I)\) is
\[
 j(j+1)-J^2+2L(H-1)-E_I(j),
\]
where \(E_I(j)\) is the [order excess](grid_parallel_pelldiskreversebound.md#exact-row-test).
This follows by substituting the largest degree \(H-1-Q-\lambda_I(j)\)
in the row bound. The excess is at least
\((j-I)(j+I+1)\) on the left and \((I-j)(2L-1-I-j)\) on the right.
For \(I=J+r\) or \(J-1-r\), a positive numerator therefore requires
\(r<2^{s-1}\) at either place. No extra rows enter the second reading.

Let \(g(i)=i\mathbin{\rm XOR}(i\gg1)\) and
\(\nu(i)=\operatorname{popcount}(g(i))\). The two row masks equal
\(g(J)+g(r)\) and \(g(J-1)+g(r)\) on disjoint bits.
The masks \(g(J),g(J-1)\) differ only in bit s, present in \(g(J)\).
At the two places the multipliers below bit s agree because the root
classes coincide up to sign. For \(i\ge s\) the normalized multipliers
are all \(\psi^4\) to this precision by the [theta formula](grid_parallel_pelldiskdual.md#a-formula-valid-at-all-powers).
The order of \(B_s\) is zero at J and one at \(J-1\). The diagonal
formula gives
\[
 \lambda_{J-1}(J-1)=(\nu(J)-J)/2=\lambda_J(J)=\lambda_{J-1}(J).
\]
Thus each primary term acquires a factor z at the second place and
every negative term retains its series. The two evaluations give (1).

## Midpoint and the first signed screen

At \(J=L/2\) the primary rows are exactly the part containing the
highest basis bit. The [section rule](grid_parallel_pelldisklowlog.md#two-scalar-updates)
identifies that part with \(B_{h-1}\Lambda_1 R_{h-1}\).
Let \(c=(J-\nu(J)-J^2/L)/2,\ d=g(r)\), and
\(P(r)=d+(r-\nu(r))/2\). The window reads degree \(c-d+w\).
The strict row bound is
\[
 2L(w-P(r))+(2r+1)J+r(r+1)>0.
\]
If \(L\ge32H^2\) then \(r<4H\) implies \(r(r+1)<L/2\). The first
eligible w is \(P(r)-\lfloor r/2\rfloor=d-\lfloor\nu(r)/2\rfloor\).
The first degree is consequently \(c-\lfloor\nu(r)/2\rfloor\).

On the original shifted grid, \(J/(2L)=Z/2^{m-q}\) is tiny and the
first w is \(P(r)\). At \(\ell=61\), \(1-4J+8L\ell\) has exactly
one factor 7, which excludes an odd mark. For this single output the
prefix needs only precision 64. The 32 eligible primary rows contain
1,280 window positions through w equal to 61. Applying the exact
multiplier to each individual bit gave 591 contributions to (1).

Separately, (1) expresses \(Y_{61}\) via the 61 positive labels
0 through 60 and the 61 reflected labels 1 through 61. The replay
certifies 115 of these 122 marks as zero using the odd primes through
65,536 and two additional primes 115,399 and 120,907. All these norms
exceed one, are one modulo \(2^q\), and are too small for a square
root congruent to \(\pm1\bmod2^{q-1}\) other than one. When a prime p
divides exactly once, [odd parity](grid_parallel_pelldisklog.md#compressing-the-marks)
requires \(p\equiv1\bmod8\) and p times the norm to be a square.
For the latter test a quadratic nonresidue at an odd prime through
317 certifies failure. The remaining signed labels are
\(+10,+22,+36,+60,-5,-13,-15\), where the sign denotes the sign
of J. Reading X by summing parity inputs directly would still include
the original unknown mark.

## The exact contribution from one distant band

For \(V=2^v\ge H,\ v<s\), let \(F_v\) be the whole contribution at
\(I=J-V+u,\ 0\le u<V/2\). It equals
\[
 [z^\ell]F_v=
 \bigoplus_{\substack{d>0\ {\rm odd}\\dV<J}}
 \ \bigoplus_{\epsilon=\pm1}
 p\left((2J-2dV+\epsilon)^2-4J^2+8L\ell\right).              \tag{2}
\]
The threshold in (2) is strict at zero. The factor d ranges over all
positive odd integers allowed by the displayed limit.

Put \(i=J-V,\ G=g(i)\). The low \(v-1\) bits of G vanish and
\(g(I)=G+g(u)\). By the distant-band multiplier in the direct jump,
\[
 F_v=t^{-c+V/2}\sum_{j<V/2} C_{G+j}(t)\mathcal B_j(t),\quad
 t=\Delta(z).
\]
The sum over j is the relative trace of
\[
  t^{L/2-V/4-\nu(i)}\frac{B_{v-2}}{B_{h-1}}\mathcal B_G R_h
\]
from \(E_h\) to \(E_{v-1}\), by telescoping the
[relative dual basis](grid_parallel_pelldiskdual.md#telescoping-the-relative-duals)
only on the higher bits. Thus the allowed conjugates have
\(0\le k<L,\ k\equiv0,-1\bmod V\), since \(2k+1\equiv\pm1\bmod2V\).
At such k the order of \(B_{v-2}\) is \(V/4\). The resulting shift
of the k-th projected parity series is
\[
 e_k=Q-u_k+\lambda_i(k)-\lambda_i(i)+k-i,\qquad
 u_k=\lfloor k(k+1)/(2L)\rfloor .
\]
Here \(\nu(i)=\nu(J)\). If \(k>i\), the congruence forces
\(k\ge J-1\), and \(u_k\le Q+k-J\). Thus \(e_k\ge V\).
For \(k\le i\) one has \(e_k\ge Q-u_k\ge1\). To affect the prefix
one needs \(J^2-k(k+1)\le2L(H-1)\), giving \(J-k<2^{s-1}\).

In this remaining range write \(k=J-dV\) or \(J-dV-1\).
At every zero bit of \(J-1\), its Gray word agrees with those of i
and k. The [equality criterion](grid_parallel_pelldisklead.md#an-explicit-inverse-for-the-whole-block)
gives \(\lambda_{J-1}(k)-\lambda_{J-1}(i)=i-k\).
The mask G adds only bit \(v-1\) to \(g(J-1)\). The order at that bit
is \(1-V/2\) for odd d and \(V/2\) for even d. Thus even d costs
\(V-1\) more, outside the prefix, and odd d gives \(e_k=Q-u_k\).

For odd d the normalized theta ratios at bits \(v-2,v-1\) are
\(1+z\) and \(1/(1+z)\) modulo \(z^{H-1}\). This precision suffices
because \(e_k\ge1\). The higher ratios equal one, as does the top
sibling denominator. The total exponent of \(\psi\) is
\(4L+2V-4(J-J^2/L)\), a multiple of H. Hence each contributing
projected series enters with only its shift, proving (2).

## What the separate bands cost

Across all distant bands, \(r=dV\) in (2) runs through the positive
multiples of H within range, once each. For the midpoint and
\(L\ge32H^2\), only \(r=H\) can contribute. The plus sign enters
at \(\ell=H/2\) and the minus sign at \(H/2+1\). The two norms are
\(1\pm4(J-H)+4H^2+8L(\ell-H/2)\).

On the original grid the number of positive arguments of (2) over
all bands for \(0<\ell<H\) is
\[
 \left\lfloor\frac{D+1}{2H}\right\rfloor+
 \left\lfloor\frac{D-1}{2H}\right\rfloor,\qquad
 D=\left\lfloor\ell\,2^{m-q}/Z\right\rfloor .
\]
Indeed \(J-k<2^{617767}\) and the small corrections \(r(r\mp1)\)
in the positivity test are less than \(2^{q-2}\). Dividing by
\(2^{q-2}\) leaves the comparison of \((2r\mp1)Z\) with
\(2^{m-q}\ell\), which cannot tie by parity. The count therefore
follows from the two bounds \(2r\mp1\le D\). These slots have
distinct residues modulo \(8L\) at different k. At \(\ell=61\) the
count has **617,712 bits**, so an explicit sum over separate distant
projections is infeasible. The first difference in (1) bypasses
this cost when the reflected mark can be supplied independently.

## Checks

Across 66 reduced grids the replay verified 2,824 reflected pairs,
including 1,976 midpoint pairs. The 11,720 individual band readings
included 718 ones and matched direct enumeration using (2). A
separate check of 68,912 relative conjugates confirmed all shifts
and the cancellation of the theta units in the 344 contributing
cases. The midpoint threshold check covered 40 outputs satisfying
the stated scale separation. All experiments used one CPU thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskpairs.py
~~~
