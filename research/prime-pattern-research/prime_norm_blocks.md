# Completing dyadic parameter blocks within the exact clip

## Test · 2026-12-19

Take the [adaptive exponent tree](prime_norm_tree.md). At an
exponent node \(L=2^{b-1}\le2^{63}\), write each unary list
as one or two bilateral quadratic progressions. Require odd
linear term on every branch so that the exponent map permutes
every dyadic quotient. Try shortening both ends of every
progression to a whole number of dyadic blocks, leaving
the desired three moments exactly unchanged. Price how much
of the actual stride each branch can cover. Test the simple
collapse at an unweighted cycle and at the three-turn lift.
Charge omitted odd-modulus information.

Use the 24 guarded cases from the [reader](prime_norm_reader.py),
all addresses reached by their root and the first two splits
when the shortened stride is integral. Compare the separate
quadratic progressions to the enumerated clips. Use the largest
power of two through 16 that is certified by the actual slack
at both ends of every branch, allowing a one-element block. Also
use a fixed block of eight without checking the slack, and retain
a missing contribution as a negative control. Check the arithmetic
on unguarded strides \(R=128,256,512,1024,\ l=3,7,15\),
\(r=0,\lfloor R/16\rfloor\), measuring only equality with the
original low band. Independently verify complete dyadic periods
up to 256 on the signed parameterization, with unweighted and
three-turn summaries. On the physical law charge atypically
large \(v_2(s)\) separately, then bound the largest complete
period of the three-turn coefficient calculation modulo \(2^{61}\).
No large parameter search.

Before the replay extend the collapse to a prescribed odd divisor
of the shortened stride. In particular test the entire odd base
wheel divided by three as one divisor, conditioning on
\(v_2(s)<111070072+128\). Price the exceptional slopes and the
ratio of the remaining odd period to the largest certified odd
factor that fits the shortening margin. For direct checks use
turn precision \(t=1,2,3,4,5\), dyadic period \(1\) through
256, odd part 1, 3, 5 and 7, and both quadratic leading terms.
Compare one whole block with the half period and dropping its
first term. Retain upper- and lower-end losses separately.

## Signed branches

With \(e=(x^2-1)/24\) in the residue \(a\bmod L\), choose
the unique \(x_0=1\bmod4\) in \([0,4L)\) satisfying
\(x_0^2=1+24a\bmod 8L\). The two sign classes modulo \(4L\)
are interchanged by negation. Working with signed \(x\), keep
only the class of \(x_0\) and omit multiples of three.
This leaves two representatives \(x_j\bmod12L\).
For \(f=(y^2-9)/32=c\bmod L\) take the unique \(y_0=3\bmod16\)
in \([0,16L)\) with \(y_0^2=9+32c\bmod32L\).
Each positive allowed coordinate now occurs exactly once
up to sign. The shortened exponents of the
[three-sum product](prime_norm_tree.md) have the forms
\[
 u(j,n)=\frac{(x_j^2-1)/24-a}{L}+x_j n+6Ln^2,\qquad
 v(n)=\frac{(y_0^2-9)/32-c}{L}+y_0 n+8Ln^2 .
\]
The respective signed steps are \(12L,16L\).
In each quadratic \(P(n)=\alpha n^2+\beta n+\gamma\)
the leading coefficient is even and the linear one odd.
Thus \(P(n)-P(m)\) is \(n-m\) times an odd number, proving
permutation modulo every power of two.

## Whole blocks within the target clip

Each signed parameter interval corresponds to the original
clip \(e,f<lR\). Trim inward on both sides to whole blocks of
any positive length \(D\le 2^{k-31}/L\). At either end any
lost coordinate is within one signed block step of the real clip
boundary. Both absolute coordinates at the boundaries are below
\(2^k\) by \(ls<X\). The decrease of original exponent from
\(lR\) to a discarded entry is at most
\[
 \max(2\cdot2^k\cdot12LD/24,\ 2\cdot2^k\cdot16LD/32)
 \le X/2^{31}.
\]
But \(R-r>15R/16>X/2^{31}\) because \(s>X/2^{22}\).
Every lost exponent exceeds the maximum required sum
\((l-1)R+r\). There are no new upper hits, and all remaining
guard diagonals are empty on each accepted row. This is exact
for **all** the requested moments.

## Which projected products vanish

Write \(R'=R/L=2^p V\) with \(V\) odd. Choose any divisor
\(h\mid V\) and set \(S=h2^p\). The three-turn projection at
this shorter stride is over
\[
  (\mathbb Z/2^t)[Z]/((Z^S-1)^3).
\]
The order of \(Z^S=1+T\) is \(2^{t+1}\) because both \(j\)
and \(\binom j2\) must vanish modulo \(2^t\). At every complete
block of length \(D=h2^{p+t+1}\), the polynomial exponents may
therefore be reduced modulo \(D\). Within each fixed parameter
residue modulo \(h\), the exponent has one fixed residue modulo
\(h\) and visits every dyadic residue modulo \(2^{p+t+1}\)
once. CRT gives every exponent in that odd class modulo \(D\)
once. For each occupied residue modulo \(S\) the turns range
from 0 through \(2^{t+1}-1\). Writing \(m_0=2^{t+1}\), the
three sums at that residue are \(m_0,\binom{m_0}2,\binom{m_0}3\),
all zero modulo \(2^t\). This holds separately on **each unary
branch**. The half-length block is already zero at the unweighted
cycle. Its first turn sum is nonzero somewhere since some odd
residue has an odd number of preimages among \(h\) inputs.

On the physical sampler \(w=v_2(s)\ge111070072\).
After removing this power of two the step in the slope index
is odd. The chance that \(w\ge111070072+128\) is at most
\(2^{-128}+8/J\). Off that exceptional set
\[
 p=w-5-\log_2 L,\qquad
 D=h2^{p+62}\le 2^{k-31}/L
 \quad\text{if}\quad h\le2^{k-w-88}.
\]
This admits at least a 55,026,133-bit exponent bound for the odd
part, so the entire base odd primorial divided by three is one
allowable \(h\). It divides \(V\) by the slope construction.
For every such slope one may choose a fixed alignment for that
divisor serving all nodes and all reads. Divisors of the chosen
\(h\) also vanish on this alignment. Different choices of \(h\)
can give different trimmed lists.

The full odd part \(V=s/(3\cdot2^w)>2^{H-w-24}\) exceeds
the largest certified odd budget \(2^{k-w-88}\) by a factor
greater than \(2^{166096484}\). The collapse only removes
projections. In the full-stride product the count at the
target address can be nonzero. Indeed, under the
[guarded sampling bounds](prime_norm_budget.md) a read contains
a prime with probability at least
\(.26347447784-.06941920653/2>.22876\). A prime has a genuine
point. Subtract the slope exception and count overflow to retain
a lower probability above .22876 for a nonzero count together
with vanishing shorter projection. Such a projection cannot
supply the full requested count on its own.

## Replay

The [arithmetic replay](prime_norm_blocks.py) covered 336
nodes. The certified block sizes 1, 2, 4, 8 were used 231,
84, 18 and three times respectively. It removed 152 lower
and 163 upper entries without changing the retained low counts.
Using eight everywhere changed 206 answers. All 360 complete
periods vanished through the three turns, with 81,760 residue
checks and 2,027,648 terms on the reduced inputs. Every half
period retained a first turn and deleting the first entry
broke the count. Use the [same single-thread runner](prime_scalar_lift.md)
with the command below.

~~~sh
run_scalar_check prime_norm_blocks.py
~~~
