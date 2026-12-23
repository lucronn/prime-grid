# A sharper critical collapse and independent counts

## Claim and scope

In the [critical-row protocol](quadratic_line_radius_strip_singular_grid_critical.md)
let \(W\ge16\) be a power of two. At \(k=W-c\) within each
physical sign, every signed uncolored word in the dyadic square
coordinate consists of two copies of the word at width \(W/2\)
and height parameter \(j=W/2-c\) whenever
\[
                         1\le c\le\lfloor W/3\rfloor.
\]
The first disagreements at the five checked widths were at
\(\lceil W/3\rceil\). The improvement from the proposed
\(c<W/4\) to the displayed bound followed those measurements.
The proof below establishes the sufficient interval at every
width. The first disagreement outside it is a finite observation.

## Two powers saved on the signed error

Use \(Y=1+z\) and the [one-step projective proof](quadratic_line_radius_strip_singular_grid_transient.md)
with
\[
 X=(a/2)/c_{\rm tree},\quad S=b/c_{\rm tree},\quad
 D=1-2\sigma X,\quad (X',S')=(S/D,4/D-1).
\]
Here \(\sigma=\pm1\). At level zero \(X=1\bmod4,\ S=3\bmod8\).
At level \(i\ge1\) read these coordinates modulo \(2^{i+2}\)
and \(2^{i+4}\), respectively. The level weight is \(z^{3i-1}\).
Keep the full state domain, including the starting point \((1,3)\).

**Terminal extension.** Every internal image has \(S'=11\bmod16\)
because \(D=3\bmod4\). Evaluate the terminal at \((X,\widetilde S)\)
where \(\widetilde S=S+8\) for \(S=3\bmod16\) and
\(\widetilde S=S\) otherwise. This gives the same answer at all
lengths \(j\ge2\). It preserves every higher-level agreement, and
now all pairs of terminal inputs agree modulo 16 in the second
coordinate.

Use the [scale coefficients](quadratic_line_radius_strip_singular_grid_nineform.md)
\(\alpha,\beta\) of valuation one. For each terminal sign the
quotient before squaring and taking \(\log_9\) is
\[
          \frac{\widetilde S+2\sigma X}
               {1+\alpha X+\beta\widetilde S}.
\]
At fixed \(\widetilde S\), a difference of \(X\)'s acquires a
factor \(2\sigma(1+\beta\widetilde S)-\alpha\widetilde S\)
divisible by four. Hence the quotient is fixed modulo 16 over
the entire domain. Taking the square and logarithm gives an
exponent fixed modulo four. Each branch's first-level variation
therefore starts at \(z^4\), leaving \(z^2\) after weighting.
For \(i\ge2\) a difference at level \(i\) has quotient fixed
modulo \(2^{i+3}\) from the level \(i-1\) agreement. Its raw
series difference starts at \(z^{2^{i+1}}\), again paying the
weight plus at least two powers.

**Sign coefficient.** Keep the deformation \(1+z^2\delta\)
on a negative odd sign, with \(\delta^2=0\). Use the subring
\[
 \mathcal A=\mathbb F_2[[z]]\oplus z\delta\,\mathbb F_2[[z]]
       \simeq\mathbb F_2[[z]][e]/(e^2),\qquad e=z\delta.
\]
Write the weighted module in a constant coordinate and the
remaining coordinates. The terminal belongs to
\((z\mathcal A,z^2\mathcal A)\). At the root its unweighted
constants cancel and the extra sign term costs \(z^2\delta\).
All nonconstant estimates above were branchwise.

The normalized internal operators, after dividing by \(z\),
have block form over this same ring
\[
 F_b=\begin{pmatrix}a_b&zB_b\\ zC_b&z^2D_b\end{pmatrix},
                 \qquad a_b=1\bmod(z,e),\quad b=0,1 .
\]
Indeed each off-root estimate in the one-step proof holds
on each branch. Pullback lowers a positive level by at least one,
gaining two powers at level one and three thereafter before
division by \(z\). The variation of the internal scale at
output level \(i\) costs \(2^{i+1}\) powers. Only the constant
entry needs branch cancellation, and its sign term after division
is \(z\delta\) times a series. This accounts for the extra power
in the signed coefficient.

As in the one-step proof, the two alternating pair products
have rank-one commuting projectors that intertwine under each
step. The same squaring argument applies over \(\mathcal A\),
complete for \((z,e)\), with the reduced projector onto the
root. The projectors have off-diagonal entries divisible by
\(z\), by the block form of every power. Thus they preserve
\((z\mathcal A,z^2\mathcal A)\). In a complementary kernel,
if the nonconstant coordinates lie in \(z^r\mathcal A\)
then the constant coordinate lies in \(z^{r+1}\mathcal A\),
by the projector's root equation and its unit leading entry.
The block form increases \(r\) by at least two per step.

Starting at \(r=2\), after \(j-1\) normalized internal steps
the root error is in \(z^{2j+1}\mathcal A\). Restoring the
divisions puts it in \(z^{3j}\mathcal A\). Reading the
\(z^2\delta\) coefficient loses at most **one** power in this
ring, so the signed error has order at least \(3j-1\).
The unsigned error has order at least \(3j\). The initial
scale is a unit and switching from the odd-bit parity to a
physical sign is a fixed relabeling at each length.

## Decimation

Write \(s=W/2\). Comparing \(j\) and \(j+s\) introduces
\(s/2\) pairs on the projected line. Since this count is even,
the scalar's dual derivative disappears. The physical sign
translation also agrees at the two lengths since \(4\mid s\).
For either signed uncolored series \(U\), the error in
\[
                 U_{j+s}=z^s\eta^{s/2}U_j
\]
has order at least \(3j-1+s\). Here the unsigned normalized
scalar is \(\eta=1+z^2\bmod z^4\) from the one-step proof.
By Frobenius, \(z^s\eta^{s/2}=z^s\bmod z^{2s}\).
With \(j=W/2-c\) the error order is at least \(2W-3c-1\),
which is at least \(W\) when \(3c<W\). At these widths the
smaller \(j\) is always at least two.

Finally \(z^s=1+Y^s\), so multiplication by \(z^s\) only uses
the earlier word modulo \(z^s\) and duplicates it in the two
halves modulo \(z^W\). Any odd change of generator for the
dyadic square group commutes with this operation.

## Independent arithmetic

The [replay](quadratic_line_radius_strip_singular_grid_critical_check.py)
normalizes by \(b\). Its ratios are \(x=(a/2)/b,\ y=c_{\rm tree}/b\).
With \(q=3y+2\sigma x\) the next ratios are
\((1/q,(y-2\sigma x)/q)\). A bitset stores the exponent of
the signed representative \(\pm b=1\bmod4\) in base five
modulo \(4W\). Multiplication of \(b\) by \(q\), or by
\(1+2\sigma x\) at the terminal, rotates this bitset.
The actual pair \((a,b)\bmod3\) gives the terminal sign together
with \(w=(-1)^{k+1}\bmod4\). This uses a different scale,
generator and sign update from the main proof.

Unreduced integer enumeration agreed on 32,766 paths through
\(k=14\). The first disagreements over \(1\le c<W/2\) were
at \(6,11,22,43,86\) for widths \(16,32,64,128,256\).
For \(1\le c\le127\) use width 256 and replicate by \(W/256\).
Check primality of \(n=2(W-c)+1\) by trial division through
its square root. Each prime height has one marked proper lift
from height one, since \(n>7\). The replay computes the trace
of \(t^n\) in \(t^2=t-2\) modulo \(12W\), toggles its actual
signed cell once, and verifies that its square is nine modulo
16. It therefore misses every square-one cell.

| \(W\) | Prime heights | Exact-order odd cells, \(\chi=+1\) | Exact-order odd cells, \(\chi=-1\) | Net corrections \((+,-)\) | Combined |
| --- | ---: | ---: | ---: | --- | ---: |
| \(2^{29}\) | 11 | 2,793,406,464 | 3,011,510,271 | \(0,-1\) | 5,804,916,735 |
| \(2^{30}\) | 12 | 5,771,362,305 | 6,677,331,969 | \(+1,+1\) | 12,448,694,274 |

At \(2^{29}\) the prime-height offsets are
\(18,21,42,51,53,54,68,77,81,87,102\). The ten odd
square-one cells are \(18^\pm,42^+,53^-,54^\pm,68^\pm,87^+,102^+\).
Only \(54^\pm\) also has \(n+2\) prime. At \(2^{30}\) the
offsets are \(1,10,31,35,43,50,53,76,80,86,113,125\).
The thirteen odd square-one cells are
\(1^-,31^+,35^-,43^\pm,50^-,53^-,76^+,86^\pm,113^-,125^\pm\).
None has \(n+2\) prime.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_critical_check.py
~~~

The local run used .18 M4 CPU seconds, .19 wall seconds,
peak RSS 21,250,048 bytes. No production powers, model fitting,
GPU or cloud. These counts refer to whole-label parity including
square cofactors. The [sparse proof prices](quadratic_line_radius_strip_singular_grid_sparseproof.md)
apply if a prime is located in a compatible deep subcell.
