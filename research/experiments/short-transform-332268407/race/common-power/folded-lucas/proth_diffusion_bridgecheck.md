# Independent scaled checks of the seven-label reduction

The [exponent reduction](proth_diffusion_bridge.md) predicts a
cancellation in the 102-band ZERO mask. A separate computation
kept the prize-size high columns and varied the low length
\(\ell\), including all paths with the extra leading digit one
and residual cost below \(32\cdot2^\ell\). All four tested
lengths satisfying \(2^\ell>240\) agreed with direct
enumeration of the seven two-square counts. The extra control
at \(\ell=7\) agreed as well.
The [branch truncation](proth_diffusion_highdigits.md) uses
\(2^\ell>2^2 H\) at maximum height \(H=60\).
[Replay](proth_diffusion_bridgecheck.py)

## What varies in a control

Put \(R=2^\ell\), \(L=166096401\), and use the
[aligned coordinates](proth_diffusion_normalize.md). The
104-dimensional machine for the ZERO mask sees
\[
 x=R+y,\qquad V=16A-8x=8R^2+16b-8(R+y).
\]
Read the low \(\ell\) bits of \(y\) and \(16b-8y\). For the
upper columns let \(i=1+\lfloor y/R\rfloor\) and
\(p=\lfloor(16b-8y)/R\rfloor-8\). The upper input uses
\[
                       i,\qquad 4\cdot2^{L+1}+p .
\]
Thus the long constant run in the upper input has its actual
prize length. The replay skips it upon exact vector repetition.
This scaling matters because shortening the high run along with
the low word can change the response. The right side uses
\(J_a^{(\ell+4)}(4a)\), with \(\ell\) matched to the low word.

## Complete bottom-digit sum

For every test length the replay checks that a nonzero response
with \(0\le y\le b<32R\) requires \(b-y<R\). Keep the signed
carry of \(16b-8y\) and the subtraction borrow for \(b-y\).
At each pair of input bits, propagate a binary basis per carry
and borrow. For final borrow \(r\), the forbidden upper inputs
are exactly those with \(\lfloor b/R\rfloor\ge i+r\). All pairings
on these inputs vanish.

Write \(u,z\) for the binary and radix-four weights of the
remaining lower digits after removing the bottom digit \(d\).
Put \(W=2z-u\), so
\[
 y=2u+d,\qquad b=4z+d=y+2W,\qquad 0\le u\le W<R/2.
\]
Above the bottom digit, the lower digits cannot see the leading
one because each is below \(R/2^j\) at position \(j\ge1\).
At the bottom the replay tests the full mask
\(d\subseteq2(R+y)+1\), including its extra bit.

The next machine reads \(u,16W\) and sums over the allowed
bits of \(d\), producing \(y,8y+32W\) before the high-word
adjustment. Write \(d=sR+d_0\) with \(d_0<R\) and
\(q=\lfloor(2u+d_0)/R\rfloor\in\{0,1\}\).
At the high boundary the condition is
\(s\subseteq2(1+q+s)+j\), where \(j\) is the preceding bit of
\(y\). Check \(0\le s<32\). The mask excludes \(s=31\) and
excludes \(s=30\) when \(q=1\). Every retained case has
\(s+q\le30\), hence \(b=y+2W<32R\). This proves the high
enumeration exact. The resulting machine has dimension 243.

## Tail parity and independent counts

For each \(u\), store the odd coefficients of the ordinary
\(D_u\) at coordinate \(W\) below \(R/2\). Its first digit
has form \((u\bmod2)+2s\) with \(s\) a submask of \(u\)
excluding its highest bit. The child is \(c=\lfloor u/2\rfloor-s\).
Writing \(W_c\) for the child's coordinate gives \(W=u+4W_c\).
Thus each row packed at index \((W-u)/4\) is just an XOR of
child rows packed at their actual coordinates. Only child
coordinates below \(R/8\) need to be kept. The base row at
zero has its one at zero. For each surviving input, evaluate
the 243-dimensional machine from both ends and pair at the cut.
All 76 inputs at \(\ell=7\) also passed literal enumeration
of the bottom digit.

The last column lists integer counts of positive odd/even
representations of \(a^2+4a\,2^{\ell+4}\) in order
\(a=1,3,5,9,11,13,15\). The number of odd bottom-digit sums and
the total direct count have parity zero in each row.

| \(\ell\) | Tail inputs | Odd bottom-digit sums | Direct counts |
|---:|---:|---:|---|
| 7 | 76 | 32 | 0, 0, 0, 0, 0, 0, 0 |
| 9 | 795 | 332 | 0, 0, 4, 2, 0, 0, 0 |
| 11 | 11,931 | 5,034 | 0, 0, 0, 0, 0, 0, 0 |
| 13 | 196,715 | 82,658 | 0, 0, 0, 2, 0, 0, 0 |
| 15 | 3,304,034 | 1,401,036 | 0, 0, 4, 0, 0, 0, 0 |

An exploratory \(\ell=5\) calculation gave different parities,
zero and one, outside the \(R>240\) range of the branch argument.
The full-size identity rests on the separate symbolic proof.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_bridgecheck.py
~~~

The single-thread low-priority replay used 2.5782 internal CPU
seconds, 2.88 elapsed seconds and 54,378,496 bytes peak resident
memory. GPU and Colab use was zero.
