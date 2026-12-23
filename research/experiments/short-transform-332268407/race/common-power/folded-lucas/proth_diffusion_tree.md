# Matching two digit sums by a binary tree

The [replay](proth_diffusion_tree.py) computes three partial
parities of the real \(1+29\cdot2^{332192807}\) in 9.05 CPU
seconds. All three are zero. Each uses every path with digits
at most five and a specified number of occurrences of four
(zero, one or two). These restrictions change the answer on
known examples. In particular the prime at exponent 27 disappears
when the first three parities are added. A separate
[large-digit calculation](proth_diffusion_bands.md) proves that
one entire omitted class contributes one at the real exponent.

## From a power series to bounded digits

Rescale the [inverse-theta paths](proth_eta_paths.md) by a factor
of eight in the exponent, so digit \(d_p\) corresponds to \(r_{p+3}\)
there. This includes the very first digit, which was unrestricted
in the [first-row calculation](proth_diffusion_binary_cut.md).
For odd \(m\) set \(b=m-3,\ c=b/2,\ T=2^c,\ D=2^b\).
At multiplier 29 the [mask](proth_diffusion_scalar.md) takes the
XOR at \(u=5,21,29\). A path at \(u\) satisfies
\[
 A=\sum_{p\ge0}4^p d_p,\quad Z=\sum_{p\ge0}2^p d_p,\qquad
 2A-Z+2^i=uD,\quad i\ge1\text{ odd}.
\]
The digit condition is \(d_p\subseteq2v_p+1\) in binary bits,
where \(v_p=d_p+2v_{p+1}\). With cap five the possible digits
are \(0,1,3,4,5\). The last two require the next digit to be
odd. This follows by inspecting the low three bits. Carries
are allowed across the entire word.

Assume \(b\ge12\). Positions above \(c+1\) cannot occur because
the weight \(2\cdot4^{c+2}-2^{c+2}\) exceeds \(29D\).
Thus \(Z<20T<D\). In a nonempty path the valuation of \(2A-Z\)
equals that of \(Z\). At a first nonzero digit in position \(p\)
the valuation of \(Z\) is \(p\) for an odd digit and \(p+1\)
for a four, since the next digit is odd. In either case \(2A\)
is divisible by twice that lowest bit. As none of the three
\(u\)'s is a power of two, empty paths are impossible. Therefore
\(i=\nu_2(Z)<b\), and
\[
             2A=uD+\big(Z-\operatorname{lowbit}(Z)\big).        \tag{1}
\]

### Two targets cancel, even after marking every four

Let \(a=d_{c+1},\ f=d_c\). The lower radix-four contribution
is strictly below \(10D/3\), and \(0\le Z-2^i<D\).
So \(u-10/3<8a+2f\le u\).
The highest digit is \(0,1,3\). Testing this short list gives
\((a,f)=(1,5)\) at 21 and \((3,1)\) at 29.
Exchanging these pairs preserves \(v_c=7\), all lower requirements,
the number of fours and \(Z\), while increasing \(2A\) by \(8D\).
Both pairs satisfy their own conditions. This is a bijection.
Only \(u=5\) is left. It requires \(a=0,\ f=1\), so \(Z<6T\).

## A finite state machine on the positions

Read digits in increasing positions \(p\). A state stores the
radix-four carry, the binary carry, whether this digit must be odd,
and whether a one has already appeared in \(Z\). The initial
state has all four fields zero. With carries \(a,b'\), digit
\(d\) emits the two bits of \((a+d)\bmod4\) and accepts the
incoming bit \((b'+d)\bmod2\). At the first one of \(Z\)
the incoming bit must instead be zero and its position must
be odd. Carry forward \(\lfloor(a+d)/4\rfloor,\lfloor(b'+d)/2\rfloor\).
The final state has seen a one, has zero carries and requires
no further odd digit.

By (1), position \(p\) supplies incoming bits to \(2p+1\)
and \(2p+2\), low bit first. The root bit is zero.
Use a complete tree with \(n\) external leaves at positions
\(n-1,\ldots,2n-2\), with \(n\) the largest power of two
at most \(b+1\). The replay takes exponents with
\(c+3\le n-1,\ b+3\le2n-1\). This includes all four matched
controls and the prize exponent. All bits of \(Z\) fit below the
leaves. The external bits are those of \(5D\). Consecutive entire
levels follow one another in the ordinary digit order, so the
end state of a level must be the start state of the next.

## Contraction and exact compression

For a row, write \(F_s(w)\) for the weighted sum of completions
starting in horizontal state \(s\) with incoming word \(w\).
Work over binary coefficients, optionally with
\(\epsilon^3=0\) and weight \(\epsilon\) for each digit four.
Initially the word must equal the prescribed leaves and the
state must be terminal. For a parent row,
\[
       F'_s(w)=\sum_{s\xrightarrow{w/v}r}
                    \epsilon^{\#4} F_r(v),
\]
where \(v\) contains the successive pairs of emitted bits.

The code stores a matrix for each possible input bit at each
position. It scans a word from the higher end first. Processing
a parent digit multiplies its two child matrices for the two
emitted bits and follows the horizontal transition backwards.
The intermediate vector records the child matrix index, the current
state, the guessed end state and the tag degree. At the left
edge, identify the guessed state with the input state of \(F\)
and multiply the tags, dropping degrees above two.

In the first sweep, binary elimination retains a basis of reachable
vectors. In the return sweep, a row is represented by its two
responses in the already compressed output basis. A row relation
is preserved on every remaining input word by linearity.
For a repeated stretch the algorithm jumps only when the full
ordered basis or return map repeats exactly. Thus it skips identical
operations without estimating numerical rank.

The target used \(2^{28}\) leaves. Across the contractions the
largest intermediate basis had 887 vectors, the largest compressed
width was 42, and the maximum number of stored runs in one row
was 15. The first sweep processed 363 groups of four child
matrices explicitly. The widths are observed for this tag limit.
The full cap-five calculation was tested through the matched
controls. The truncated tags are the only tree result claimed
at the prize exponent.

## Cross-checks and consequences

Direct high-to-low enumeration retained the original Lucas subset
test and looped separately over \(i\). All 33 tested odd exponents
from 15 through 95 satisfying the layout inequalities agreed
for all three tags and the untagged cap-five sum. The pairing at
21 and 29 agreed separately at every count of fours.

An independent integer counter also works through \(m=1191\).
For remaining digits \(q,\ldots,0\) put
\(H(q)=2\cdot4^q-3\cdot2^q\), and write the residual including
the power of two as \(H(q+1)+x\). At \(q\ge3,\ |x|<4^q\),
digits zero and one cannot reach the residual even with all
lower digits set to five and the shift at most \(2^{q+1}\).
Five overshoots. If \(x\le0\), a four leaves \(x-2^{q+1}\le0\).
It is also forbidden once both allowed fours have been used.
In either case three is forced and
\(H(q+1)-3(2\cdot4^q-2^q)=H(q)\), so skip the whole forced
run. A possible last nonzero digit determines \(i\) by valuation.

| \(m\) | Counts with 0, 1, 2 fours | XOR through two | XOR at cap five, all fours | Actual prime |
|---:|---:|---:|---:|---:|
| 27 | 0, 1, 5 | 0 | 1 | Yes |
| 93 | 0, 5, 32 | 1 | 1 | Yes |
| 1,175 | 0, 34, 1,151 | 1 | 0 | Yes |
| 1,191 | 0, 27, 886 | 1 | 0 | No |
| 332,192,807 | Parities 0, 0, 0 | 0 | Open | Open |

Base-three Proth proofs and FLINT confirmed the reference labels.
The cap-five sum also misses the prime at \(m=11\) by direct
enumeration. Neither truncation supports rejecting a candidate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_tree.py
~~~

The target portion used 9.0512 CPU seconds. The initial replay
including small controls used 11.9853 internal CPU seconds,
20.00 elapsed seconds and 51,871,744 bytes peak resident memory.
The controls including the added independent integer counter were
rerun separately in 3.83 user CPU seconds. All runs used one
low-priority Apple M4 thread and zero GPU or Colab time.
