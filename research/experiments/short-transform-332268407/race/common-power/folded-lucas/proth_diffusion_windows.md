# Which upper costs can contribute?

Two finite-state results extend the [eight constant terms](proth_diffusion_core.md).

* For a binary word \(w\) of length \(k\), the projected table
  has rank \(\max(0,8-\operatorname{wt}(-w\bmod 2^k))\), where
  \(\operatorname{wt}\) counts set bits. This rank concerns the
  map before choosing terminal bands.
* With no projection, a word can have any response on the full
  342-state box exactly when
  \[
   \boxed{\min_{-4\le s\le28}
                \operatorname{wt}((s-w)\bmod 2^k)\le7.}         \tag{1}
  \]
  For any fixed bands the full response at an arbitrary cost
  is recoverable from at most 45 nearby projected bits per state,
  even when the cost includes carries from lower digits.

The projection greatly reduces the number of upper costs. The
[96-band formula](proth_diffusion_recode.md) still has at least
\(2^{j-1}\) distinct odd formal labels at a split \(F=R/2^j\)
for \(j\ge5\), before arithmetic simplification. In the first
four splits the same finite witness list left 0, 54, 198 and
1,015 parities open. [Replay](proth_diffusion_windows.py)

## Apply the result to all residual costs at bounded binary weight

Use \(M=2R^2,\ R=2^L,\ L=166096401\), and the two remaining
weights \(x,A\) after removing two digits. Choose \(G=M/2^k\)
with \(G\ge64\) and \(0<x<G/4\). Write
\[
                    A=W(G/64)+b,\qquad 0\le b<G/64.
\]
This division uses the **total** cost. Any carry from the lower
digits has already entered \(W\).

Take the two low bits \(i,j\in\{0,1\}\) of the removed digits
as in the [first-bit calculation](proth_diffusion_core.md).
With \(q=j+2x,\ p=i+2q,\ \sigma=\operatorname{lowbit}(p)\)
the state after the first step has
\[
 D=(64b+4i+16j-p+\sigma)/2,\quad \ell=i,\quad \epsilon=0 ,
\]
plus a common shift \(WG/2\). Require \(\sigma\) to be a
power of four. The bound \(p<G\) makes the shift independent
of this test. Put \(N=G/2\). Since
\(q<N,\ -N<D\le32b+10\le N-22\), the next \(\log_2 N\) steps
place \(D\) in \([0,18]\) and \(q\) in \([0,2]\). In fact
the new coordinates are
\(\lceil(D+3r+14s)/N\rceil\) and \(\lfloor(q+2s)/N\rfloor\)
for chosen low words \(r,s<N\). This leaves the shift \(W\)
and exactly \(k\) steps. For example \(k=L-2\) handles all
\(0<x<2R\) at cost width \(R/8\), including every lower cost
above the [first nonzero partial sum](proth_diffusion_coreedge.md)
in that binary-weight range. Larger \(x\) requires a coarser
cut or a separate calculation.

## Two binary matrices

Use states \((q,\ell,\epsilon,D)\) with \(0\le q,\ell\le2\),
\(0\le\epsilon\le1,\ 0\le D\le18\). Let \(B_i\) be the
[high-bit step](proth_diffusion_bridge.md) with \(i\) added
to \(D\) before choosing the two digit bits. Both matrices
preserve this box. The largest next index is
\(\lceil(18+1+3+14)/2\rceil=18\).
For \(W=h2^k+w\), read the \(k\) bits of \(w\) low first.
At the end add \(h\) to the terminal index and sum over
the two remaining unrestricted digits.

Let \(P\) be the eight rows of selectors in the [recoding
replay](proth_diffusion_recode.py). The matrix \(B_0^{10}\)
equals the eight constant-term columns times \(P\), and
\(PB_0=P\). Starting at the row space of \(P\), close under
both matrices, reducing the binary row basis at each step.
There are 35 spaces. At rank eight a zero preserves the rank
and a one lowers it by one. At every smaller rank a zero lowers
the rank by one down to zero, while a one preserves it.
For nonzero \(w\), negation keeps its lowest one and flips
all the higher bits. This proves the formula for projected rank.

Starting instead at the identity, the closure has 1,258 spaces.
To prove (1), track all possible signed carries, initialized to
\(-4,\ldots,28\) with zero cost. For bit \(i\) and carry \(c\),
the next carry and the increment in the number of ones are
\(\operatorname{divmod}(c-i,2)\). Keep the least cost at each
carry and discard any cost above seven. The product of this test
with the full row-space calculation closes after 1,264 states.
In every state a nonempty list of carries is equivalent to
a nonzero row space. The equivalence therefore holds at every
word length, including when the final carry is negative.

## Reconstructing the full response from the projection

Let \(F^k_t(d)\) be the response starting at key
\(t=(q,\ell,\epsilon)\) and signed cost index \(d\), including
its whole common shift. Write
\[
        C^k_a(d)=\bigoplus_{t,r}P_{a,(t,r)}F^k_t(d+r).
\]
These are the eight projected bits at integer argument \(d\).
For every \(k\ge2\) the replay constructs fixed sets \(I_t\)
of pairs \((a,s)\), with \(0\le s\le28\), such that
\[
                    F^k_t(d)=\bigoplus_{(a,s)\in I_t} C^k_a(d-s).
                                                                    \tag{2}
\]
The sizes of these sets range from four to 45.

To prove the reconstruction, form an 18 by 18 matrix \(U(X)\).
For a digit pair \(r,s\) and bit \(w\) in the recurrence,
add \(X^{3r+14s+w}\) in the entry for the next key.
Use all three allowed bit choices before the evenness test.
After two steps \(V(X)=U(X)U(X^2)\). A term \(X^l\) in
\(V_{t,t'}\) contributes \(F^{k-2}_{t'}((d+l)/4)\) exactly
when \(4\mid d+l\). This divisibility enforces both prior
evenness tests. Define \(P(X)_{a,t}=\sum_r P_{a,(t,r)}X^r\).
The certificate solves and verifies the polynomial identities
\[
             X^{28} V_t(X)=
             \sum_{(a,s)\in I_t} X^{28-s}(P(X)V(X))_a .
\]
There are 232 independent candidate rows for the right side.
Every monomial index is at most \(54+18+28=100\), below the
128-bit slot width. Equality before applying the final test
proves (2) for any terminal bands. The separate signed-operand
recursion verified 15,858 cases per mask at lengths 2, 3, 6
and 11, including negative arguments. These included 3,437
ones for the earlier 102 bands and 3,194 for the new 96 bands.

## How many upper costs survive?

For each row space count the nonnegative terminal heads that
give a nonzero vector, or count one for the space itself when
it is nonzero. Let this integer vector be \(v\) and \(A\)
the transition matrix counting both outgoing edges, including
repeated edges. The replay proves \(A^s(A-I)^8v=0\) by testing
the entire vector, so each count for \(k\ge s\) is
\(\sum_{i=0}^7 c_i\binom{k-s}{i}\). The coefficients below are
in increasing order. The two unrestricted rows count low words
only. The band rows also count the corresponding integer heads.

| Table | Selection | \(s\) | Coefficients |
|---|---|---:|---|
| Projected | Unrestricted | 0 | 1, 1, 1, 1, 1, 1, 1, 1 |
| Projected | 102 bands | 3 | 218, 215, 212, 205, 190, 145, 72, 16 |
| Projected | 96 bands | 5 | 810, 766, 700, 595, 433, 237, 82, 13 |
| Full | Unrestricted | 6 | 64, 64, 64, 64, 64, 64, 64, 33 |
| Full | 102 bands | 21 | 17741718, 9581276, 4245790, 1493950, 399745, 76210, 9202, 528 |
| Full | 96 bands | 22 | 21740306, 10910630, 4515444, 1491570, 376589, 68053, 7822, 429 |

At \(k=L-2\) the full 96-band table has about \(2.97\cdot10^{56}\)
nonzero upper costs. Even the eight sequences used for its
reconstruction have about \(9.00\cdot10^{54}\) nonnegative
arguments with nonzero output. These counts allow every state
in the box. The set reachable by legal lower digits may be
smaller. Listing these two tables explicitly is impractical.

## What happens when more upper digits are folded?

To evaluate a partial sum with the projected formula rather
than reconstruct individual responses, put
\[
 B=2^j,\quad F=R/B,\quad k=2j-5,\quad K=2^k=B^2/32 .
\]
Split at place \(F\) and write \(x=uF+y,\ A=vF^2+b\) for
the upper and lower digit weights. Use \(b<F^2/1024\) as in
the [constant-term proof](proth_diffusion_core.md). Here \(b\)
is the entire lower cost. Since \(64F^2=M/K\), the proof
applies with \(k\) high bits after the ten-step projection.
It gives the labels
\[
          a^2+ac\,2^{L+6-j},\qquad c=u-2d>0,\quad d\subseteq u,
\]
for each set bit of the code at \(v\). A sufficient range for
both formulas is \(3\le j\le55365462\). Indeed \(u\le v\le56K\)
by \(A\le42M/48\), and \(F\ge 2^{15}B^2\) in this range.
Hence \(F^2/1024>15uF+4\), \(4F(16F-15-15u)>13\),
and the argument bounding \(x\) and truncating the theta
expansion holds. Terminal indices eliminate \(v>d_{\max}K\).
At \(u=v=0\) both codes vanish, with the empty input also zero.

These partial sums include the previously contributing paths
when the split moves down. At a contributing path in the old
window the order estimate in (1) of the constant-term proof gives
\(b\le15uF+13/4\). This is bounded by
\(15(56/32)BR+13/4\), which grows with \(B\) and lies below
the new cutoff even at the new value of \(B\). The new lower
cost can only decrease.

Count one label for each surviving pair \((a,c)\) after all
upper XORs. Use the same prime witness list as the 96-band
formula, tests of valuation one with nonsquare cofactor and
odd valuations at primes congruent to three modulo four.
The cube identity also applies to \((1,2^j)\) at every split.

| Bands | \(j\) | Odd upper pairs | Active pairs | Positive \(c\) | Labels | Open with fixed witnesses |
|---:|---:|---:|---:|---:|---:|---:|
| 102 | 3 | 208 | 163 | 37 | 141 | 3 |
| 102 | 4 | 2,734 | 2,170 | 151 | 603 | 53 |
| 102 | 5 | 45,708 | 37,123 | 591 | 2,297 | 184 |
| 102 | 6 | 796,839 | 634,144 | 2,379 | 9,661 | 963 |
| 96 | 3 | 228 | 151 | 36 | 145 | 0 |
| 96 | 4 | 3,138 | 2,060 | 149 | 583 | 54 |
| 96 | 5 | 51,721 | 35,200 | 592 | 2,377 | 198 |
| 96 | 6 | 893,422 | 579,981 | 2,378 | 9,565 | 1,015 |

## Why explicit label growth persists

Here is an independent proof of the [102-band lower bound](proth_diffusion_coretheta.md)
and a stronger bound for 96 bands. Let \(m=j-3\ge2\), so
\(k=2m+1,\ B=8\cdot2^m\). Project the eight coordinates by
XOR within the four adjacent pairs. Keep only odd \(v\), since
these and only these give odd \(u\) and odd labels \(c\).
Let \(W(v)\) evaluate the ordinary radix-four digits with
binary weights. Carrying four units up one place strictly
decreases binary weight, so \(W(v)\le u\) with equality only
for the ordinary digits.

Use \(t=9\) for 102 bands and \(t=10\) for 96 bands. The replay
finds all odd \(v\) with a nonzero projection and
\(W(v)+3\le t2^m\). Every case gives equality and all four
projected bits. In full they are
\[
 v=(2h+t-9)4^m+(2^{2m-3}-1),\qquad h\in\{12,16,32\}.
\]
To verify this, read the low \(m\) digits of \(v\) in radix
four, low first. Apply two matrix steps per digit to the eight
selector rows. Start a carry at three and add the digit, keep
the low bit in a flag for any nonzero remainder and halve the
sum rounding down. At the end add \(W(2h+i)\) to this carry,
where \(i\) is the last binary bit below \(h\). This compares
\(W(v)+3\) with \(t2^m\) exactly. Track whether the low word
is a run of threes followed by one and zero, and cap the length
counter at two. Each product closes on 160 states. The orbit
of the run of threes has four states, each giving the required
equality for \(h=32\).

At \(h=12,16\) the ordinary expansion includes a digit two.
This violates the subset test since that digit makes its binary
weight even. At \(h=32\) all digits are zero, one or three,
which always pass. Hence in each projection the least odd
power of \(Y=z+z^{-1}\) in the upper polynomial is
\(u_*=t2^m-3\), with coefficient one. The order at \(z=1\)
is exactly \(2u_*\). The [repeated-root weight bound](proth_diffusion_coretheta.md)
gives at least \(2^{\operatorname{wt}(u_*)}\) Laurent terms.
Half have positive exponents by symmetry. The four disjoint
pairs therefore require at least \(2^{j-2}\) formal labels
for 102 bands and \(2^{j-1}\) for 96 bands. At the largest
split justified here the latter bound is \(2^{55365461}\).
Arithmetic certificates can reduce the number requiring a
separate parity evaluation.

The low-priority M4 replay used 2.2814 internal CPU seconds,
2.48 elapsed seconds and 79,413,248 bytes peak resident memory.
Exploration is additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_windows.py
~~~
