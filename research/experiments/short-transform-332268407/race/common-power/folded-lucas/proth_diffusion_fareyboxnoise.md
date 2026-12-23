# How often can noisy probes hit a large prime factor?

Even if guidance knows every factor beforehand, applying independent
25% flips to the final 1,024 bits of one coefficient makes the chance of
hitting **any prime factor above \(2^{1024}\) anywhere in the archive less
than \(2^{-289}\)** over \(2^{100}\) shared proposals. The same
calculation works for noise spread across coefficients. This bounds
direct factor detection after corruption. Scoring nonzero signs,
deterministic decoding after noise and computing entire supports
require their own analysis.
[Replay](proth_diffusion_fareyboxnoise.py)

## Fixed archive and noise assumptions

Fix the actual \(T=2^{26}\) labels, including those already eliminated,
\[
 s_i=3073+6i,\quad Y=2^{55\,365\,467},\quad S_i=4s_iY^3,\quad
 n_i=1+58S_i^2=1+D_iY^6,\quad D_i=928s_i^2.
\]
Every \(n_i<2^L,\ L=332\,192\,870\). For \(K=1024\), each label
has at most \(r=\lfloor(L-1)/K\rfloor=324\,407\) distinct prime
divisors above \(2^K\). This gives at most
\(M=Tr=21\,770\,585\,243\,648\) incidences \((i,p)\).
A hit means \(p\) divides the evaluated probe. This counts even
an uninformative multiple of the whole label.

Before each proposal, allow arbitrary earlier feedback, guidance,
label-dependent probe centers and fixed coefficients of any size.
Condition on all these choices. For the final \(d\) bits require
the conditional probability of the next bit being one to lie in
\([1/4,3/4]\) after every reachable prefix. Independent 25% XOR
flips of a prescribed center suffice. For a shared proposal each
label may use any preselected injective encoding of this string
into its allowed low-bit windows. All bits outside the windows
are fixed under this conditioning. A common power-of-two shift
or multiplication by another unit preserves the test.

This assumption concerns the final tested coefficients. A denoiser
may instead output the exact same center on many noise strings.
If at most \(c\) strings encode each output, multiply the allowed
string counts below by \(c\). With unlimited postprocessing the
argument gives no useful guarantee. Rejection sampling must count
every proposal, including discarded ones.

## Separation at a fixed prime

For any prime \(p>2^K\) dividing \(n_i\), at most one encoded
string can hit \(p\) under each condition below.

* Vary one coefficient of \(G(Y)=\sum_{j=0}^5 a_jY^j\) in a
  \(K\)-bit window. Its multiplier is a unit and two possible
  low values differ by less than \(2^K\). The same holds for
  either coefficient of \(A+B S_i\).
* Vary low windows of \(A,B\) of widths \(a,b\). Two hits imply
  \(p\mid 58(\Delta A)^2+(\Delta B)^2\), using \(58S_i^2=-1\bmod p\).
  A nonzero difference gives a positive norm below
  \(58\cdot4^a+4^b\). At \(K=1024\), take \(a=509,\ b=510\).
* Vary all six coefficients of \(G\) with 111 low bits each.
  Two hits force \(p\) to divide
  \(R=|\operatorname{Res}(1+D_i t^6,\Delta G(t))|\).
  For a nonzero difference,
  \(0<R<2^{6\cdot111+356}\) by the
  [short resultant bound](proth_diffusion_fareywindowbox.md).
  The degree-six polynomial is irreducible since the reciprocal
  roots have 2-adic valuation \(5/6\).

A sharper six-variable bound uses widths \(h_j\) in increasing
degree order. For the six complex roots \(z\) of \(1+D_i t^6\),
orthogonality of the sixth roots of unity gives
\[
 \tfrac16\sum_z|\Delta G(z)|^2
     =\sum_j|\Delta a_j|^2D_i^{-j/3}.
\]
AM–GM and \(\deg(\Delta G)\le5\) give
\[
 0<R < \left(\sum_{j=0}^5 4^{h_j} D_i^{(5-j)/3}\right)^3 .
\]
Taking \(C=5\,318\,702\ge D_{\max}^{1/3}\), the replay checks
\((\sum_j4^{h_j} C^{5-j})^3\le 2^K\) by integer arithmetic.

| \(K\) | Low widths \(h_0,\ldots,h_5\) | Total |
|---:|---|---:|
| 1,024 | 113, 125, 136, 147, 158, 169 | 848 |
| 560 | 36, 47, 58, 70, 81, 92 | 384 |

These totals are maximal for this particular bound. At the largest
\(D_i\), AM–GM bounds the cubed expression from below by
\(6^3 2^{\sum h_j}D_{\max}^{5/2}\). One more bit exceeds each cutoff.
The separation argument also holds at any fixed root of
\(1+D_i t^6\) over a finite extension field of characteristic \(p\).
For a test accepting any of its roots, allow six strings per incidence.

## Adaptive probability bound

Let \(B_d(m)\) be the sum of the \(m\) largest atoms of independent
25% flips on \(d\) bits. The atoms are \(3^{d-j}/4^d\) with
multiplicity \(\binom dj\), read from \(j=0\) upward and truncated
after \(m\) entries. Under the prefix condition, any \(m\) strings
have probability at most \(B_d(m)\). To prove this, split the strings
into \(m_0,m_1\) by the first bit and bound the conditional masses
inductively. The mixture of \(B_{d-1}(m_0)\) and \(B_{d-1}(m_1)\)
is largest at an endpoint weight \(1/4\) or \(3/4\). Either endpoint
takes \(m\) atoms of the independent law, bounded by its largest \(m\).

For a shared string, the union of possible hits has at most \(M\)
strings. For separate strings apply the same argument with \(r\)
per label and sum. For a fresh shared draw compared to all earlier
probes at the same label, each earlier proposal provides one target
per label. Each target gives at most one string per incidence by
separation of two proposed matches. This allows up to \(QM\)
strings per draw for \(Q=2^{100}\) draws. The following table gives
strict upper bounds on the chance of **any** large-prime hit.

| Windows | Shared \(QB_d(M)\) | Separate \(QT B_d(r)\) | Shared versus all earlier \(QB_d(QM)\) |
|---|---:|---:|---:|
| One 1,024-bit | \(2^{-289}\) | \(2^{-283}\) | \(2^{-213}\) |
| \(509+510\) | \(2^{-287}\) | \(2^{-281}\) | \(2^{-211}\) |
| Six times 111 | \(2^{-141}\) | \(2^{-135}\) | \(2^{-69}\) |
| Six totaling 848 | \(2^{-216}\) | \(2^{-210}\) | \(2^{-142}\) |

The bounds hold after conditioning on every past transcript,
so summing the conditional probabilities covers adaptation and
early stopping. For a product test allow one target per constituent
for which separation holds. Testing all differences uses the last
column whenever each newer endpoint receives the stipulated fresh
noise. Reusing one tail on both sides of a subtraction can cancel it.

## Planted checks

On the actual index 25,829,808, the [known prime](proth_diffusion_fareyboxzeros.md)
\(p=26\,132\,819\) divides both \(n_i\) and \(Y^3-31\).
Perturb the low 12 bits of the constant \(2^{12}p-31\).
For a larger controlled example set \(y=2^{167}\), \(s=3181\).
The replay proves the 1,036-bit \(p=1+928s^2y^6\) prime by
Proth's test. Replacing \(s\) by \(s+6p\) makes \(p\) a proper
factor of a larger synthetic input. The small representative \(s\)
still supplies the polynomial relation modulo \(p\).
For each synthetic row the replay chose 1,401-bit starting coefficients,
adjusted the constant to hit \(p\) and verified that the gcd was \(p\).

Each row exhaustively checks all 4,096 masks, distributing twelve bits
equally among its coefficients. Only mask zero hit the planted prime.
The trial then samples 8,192 masks with independent quarter flips and
uses the same masks starting one bit off. The expected hit counts are
259.49 and 86.50. Each synthetic row also evaluates 1,024 fresh
full-width perturbations with periodic direct gcd checks.

| Probe | Exact center | One bit off | Full-width hits |
|---|---:|---:|---:|
| Actual constant | 280 | 76 | Small window only |
| Synthetic scalar | 255 | 97 | 0 |
| Synthetic quadratic | 233 | 85 | 0 |
| Synthetic sextic, equal widths | 279 | 77 | 0 |
| Synthetic sextic, weighted widths | 258 | 94 | 0 |

The small trials exercise the arithmetic and noise law. The tail bounds
come from the proof. The replay also checked 4,080 partial sums on
conditional binary trees against the independent law.

## Interpretation under a local comparison

The fixed-integer result addresses hits. A discovery probability
requires an additional model. Use the [shared-unit comparison](proth_diffusion_fareybudget.md)
with hidden strike masks through \(2^{166\,096\,435}\), all local
data through \(2^K\) free, and twelve terminal attempts. Here the
selector may use visible history and independent coins. The probe
oracle returns only strike or gcd information from the masks.
A formally zero probe returns a fixed saturation flag. Terminal
attempts reveal success or failure alone.
Nonzero Jacobi signs supply a different channel. At each prime with
synthetic shared unit \(Z_p\) replacing \(2^{166\,096\,403}\), take a cube root
\(Y_p\) of \(Z_p/4\) over the algebraic closure. Then at a strike
\(1+D_iY_p^6=0\), so the separation arguments apply.

These synthetic masks need not obey an integer factor-count bound.
For each label the expected number of strikes above \(2^K\) is at
most the sum of \(2/(p-1)\) over the split primes in range, bounded
by \(\log R(2^{166\,096\,435})<17\) using the earlier sieve product.
Condition on all masks, apply the per-string bound \((3/4)^d\)
to each incidence and average. Up to the first hidden hit or success,
the transcript agrees with one returning just the visible data and
failing all terminal tests. On that path the twelve terminal labels
each have conditional prime probability at most \(vR(2^K)\), with
\(v=1.125\cdot10^{-7}\). Thus for \(Q\) single-probe draws,
\[
 \Pr(\text{discovery})\le12vR(2^K)+17TQ(3/4)^d.
\]

| Sufficient final noise | \(K\) | Model success upper |
|---|---:|---:|
| Any of the four full windows | 1,024 | 0.025209% |
| Six windows totaling 384 bits | 560 | 0.013963% |
| Scalar 384 bits or quadratic \(189+190\) | 384 | 0.009700% |

The smaller windows apply to independent flips on a larger window
by conditioning on all omitted bits. For a general conditional noise
law the retained bits must still meet the prefix condition.

One further model bound covers even deterministic gcd probes when
coefficient magnitudes are below \(2^L\). On the visible-only path
each nonzero probe has at most \(\lfloor(6L+356)/192\rfloor=10\,381\,029\)
possible strike primes above \(2^{192}\) per label by its resultant
or quadratic norm. Identically zero probes give a known answer and
are omitted. Apply the model's \(2/(p-1)\) incidence bound to those
primes on this path. This adds at most \(2TQ\cdot10\,381\,029/2^{192}\)
to \(12vR(2^{192})\), giving **less than 0.0050439%** under this
comparison. All these discovery estimates depend on the stipulated
information and prime model.

The replay used 0.14145 internal CPU seconds, 0.38 seconds elapsed
and 52.25 MB peak resident memory on one low-priority thread.
Small exploratory checks were additional. GPU use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyboxnoise.py
~~~
