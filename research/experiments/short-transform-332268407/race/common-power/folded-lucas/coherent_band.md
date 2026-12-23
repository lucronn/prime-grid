# Quantum search after the joint sieve

An ideal Grover search of the **18,701,202** remaining Riesel and Proth
positions needs **1,026 calls** for one output at 50% modeled success.
Each call would have to mark prime inputs coherently. Measuring the
candidate and asking a classical computer for its primality bit permits
at most **0.01652%** success at this call count, including a free guess.
Even an adaptive choice of which **13.9 million** indices to cover
coherently at each step falls short of 50% in this model.
[Calculation](coherent_band.py) · [Interval bounds](coherent_band.json)

The direct implementation needs **25 logical qubits** for the index,
then **332,192,839 logical qubits** for one ordinary Riesel residue.
A reversible circuit must also clear any work registers carrying
information about the index before the diffusion step. No affordable
implementation supplying this operation has been demonstrated here.

## Inputs, prior and query counts

Take the [two lists after the 30-bit sieve](paired_band.md).
Each individual primality bit has a deterministic implementation.
On \(R_i\) use the [Lucas trace criterion](proof.md). On \(P_j\) the
odd multiplier is smaller than the power of two and \(P_j\equiv5\bmod12\).
Thus 3 has Jacobi symbol \(-1\). Euler's criterion gives
\(3^{(P_j-1)/2}=-1\bmod P_j\) on primes, and Proth's theorem proves
the converse. Use the family tag to control the calculation, flip the
phase on a pass, then uncompute. The query model allows free reversible
access to the screened lists, noiseless operations and free processing
independent of the hidden marks. The only information about which
candidates are prime comes through a queried bit or phase. A new
arithmetic predictor would change the model.

For \(m=332192808\), the input sizes lie between \(2^{m+5}\) and
\(2^{m+31}\), using the extreme eligible Proth multipliers and the
Riesel bounds. Model independent prime probabilities as
\(30 e^\gamma/\log_2 n_i\). First take the common lower endpoint
\(p=30 e^\gamma/(m+31)\). Couple each position to its own probability
using the same independent uniform draw. The probability any label
changes is at most
\[
 \delta=N(30e^\gamma/(m+5)-p)<2.36\cdot10^{-7}.
\]
This supplies two-sided error bounds even when Grover overshoots.
The uncertainty of the prime-density heuristic itself lies outside
these bounds. The common model gives an expected 3.008 primes, with a
4.939% chance of an empty combined list. The classical median is
4,309,361 distinct positions at either endpoint.

| List | Outputs | Ideal calls | Ceiling one call earlier | Achieved lower bound |
| --- | ---: | ---: | ---: | ---: |
| Riesel only | 1 | 1,069 | 49.96547% | 50.01525% |
| Combined | 1 | 1,026 | 49.99171% | 50.05936% |
| Combined | 2 | 1,025 | 49.93795% | 50.00562% |

Condition on the number \(h\) of marks in a uniform list of size \(N\)
and set \(\theta=\arcsin\sqrt{h/N}\). Grover yields
\(\sin^2((2Q+1)\theta)\) with \(Q\) calls. For \(g\) distinct guesses
put \(\eta_g=\arcsin\sqrt{1-\binom{N-h}g/\binom Ng}\).
By the [query angle argument](quantum.md#a-tight-query-count-for-this-probability-model)
the success ceiling is
\[
    F_g(Q,h)=\sin^2(\min\{\pi/2,2Q\theta+\eta_g\}).
\]
Here \(\sin^2\eta_g\) bounds success for a hidden set independent of
the output, even allowing a correlated list of guesses. Average over
the binomial prior, bounding the omitted tail by \(10^{-30}\) and
adding or subtracting the coupling allowance. This accounts for empty
lists, multiple primes and rotation past the optimal angle.

### Saving a call with two final guesses

Let \(u\) be the uniform vector. A mark-independent isometry maps
\(u\) to \(u\otimes u\) and each \(v\perp u\) to
\((v\otimes u+u\otimes v)/\sqrt2\). The images preserve inner products.
In a basis with \(u\) first, append a blank index and a zero flag.
Hadamard the flag if the first register is nonzero. Swap registers
conditioned on the flag. XOR the flag with the test that the second
register is nonzero, which clears it. Return both registers to the
original basis and measure.

In units of \(1/\sqrt N\), the amplitude on each unmarked index after
\(Q\) iterations is \(b=\cos((2Q+1)\theta)/\cos\theta\) for \(h<N\),
with mean \(\mu=\cos(2Q\theta)\). Every ordered pair of unmarked
indices has amplitude \((\mu+\sqrt2(b-\mu))/N\). Hence the success
probability, allowing duplicate guesses, is
\[
      1-(1-h/N)^2(\mu+\sqrt2(b-\mu))^2 .
\]
The all-marked case succeeds surely. The spare guess costs a possible
extra classical test. Under the proof budget below the single-output
plan has more time per query.

## What can a GPU do for the quantum search?

Suppose each call first chooses a **classical** subset of at most \(B\)
addresses. That choice can depend on earlier measurements. Permit
coherence within the subset and unrestricted quantum memory between
calls. The subset can change at every step. A processor that receives
an ordinary address and returns just its primality bit corresponds to
\(B=1\). Reading several classical bits costs one call per bit.
This model also grants arbitrary computation of the candidate list
beforehand, independent of the hidden prime labels.

Fix \(h\). Compare the true algorithm with one answering the first
\(t\) queries as if no positions were marked. Change one query at
a time, always starting its comparison with a prefix of empty answers.
Each such input is independent of the hidden set, including its
classical subset choice. Pad the chosen subset to size \(B\).
Let \(X\) count its marked positions. For a fixed subset and fixed
\(X=x\), the expected probability weight \(w\) on marked addresses
is at most \(x/B\) by symmetry. Purifying the query input, the Euclidean
norm change from a phase flip is \(2\sqrt w\) or less, also bounding
trace distance. A bit query acts as a phase on the minus component of
its answer qubit and obeys the same bound. Average over classical
branches and apply Jensen's inequality within each \(x\) to obtain
\[
 L_h(B)=2\sum_x
  \frac{\binom Bx\binom{N-B}{h-x}}{\binom Nh}\sqrt{x/B}.
\]
Subsequent arbitrary processing with the same oracle for each fixed
hidden set contracts trace distance. With the first \(t\) calls erased,
only \(Q-t\) informative calls remain. The conditional success is thus
at most
\[
        \min_{0\le t\le Q} \{tL_h(B)+F_g(Q-t,h)\}.
\]
Each choice of \(t\) is a separate upper bound, so it can depend on
\(h\) in this analysis. All earlier classical measurement records
can be retained in orthogonal blocks. A coherent selection among
subsets is a larger address space and needs its full support counted.

| Coherent addresses available per call | Calls | Outputs | Modeled success ceiling |
| ---: | ---: | ---: | ---: |
| 1 | 1,026 | 1 | 0.01652% |
| 64 | 1,026 | 1 | 0.2640% |
| 1,024 | 1,026 | 1 | 1.0526% |
| 1,048,576 | 1,026 | 1 | 28.3213% |
| 8,388,608 | 1,026 | 1 | 48.7771% |
| 13,900,000 | 1,026 | 1 | 49.99465% |
| 17,200,000 | 1,025 | 2 | 49.99938% |

The first row uses the sharper classical bound
\(1-(1-p_{\max})^{Q+1}\), since the all-negative path and one final
guess cover at most \(Q+1\) distinct positions. For the 13.9 million
row, erasing 59, 178 and 268 calls respectively at \(h=2,3,4\) and
zero otherwise gives the stated ceiling. The last row needs just
105 erased calls when \(h=3\). This gives necessary widths at the
minimum query budgets. More queries or information beyond the bit
would require a new estimate.

## One year and the remaining arithmetic

Reserve 21 seconds for the recorded joint sieve using the existing
archives, plus 2,256,001 seconds each for proof and independent
verification following the [previous timing model](shift_budget.md).
That leaves 27,023,977 seconds, **7.316 hours per complete call** for
one output. A second possible classical test leaves 6.712 hours per
call for the two-output version. These allowances must cover state
preparation, data access, uncomputation and all overhead. The direct
Lucas branch alone has \(2(m-2)1026=681659637912\) serial modular
updates before the short odd-multiplier ladders, allowing **39.65
microseconds per update**. Using the [T4 Mersenne extrapolation](../../broad-screen/cuda/summary.json)
of 26.111 days as a hypothetical duration for a whole query gives
73.4 years for 1,026 calls. Actual hardware time for that quantum
circuit is unknown.

A separate strategy needs a cheap sign of a modular square. Under
the [previous phase assumptions](phase_screen.md) and the same
[sequential decisions](shift_budget.md), the smaller Riesel list
gives these revised conditional targets. Six index qubits in the third
row select 64 inputs *within one candidate*. They require an additional
circuit supplying the phase. The [tested shortcut](hensel_phase.md)
lost the prime signal.

| Conditional screen | Positions | Trial cap | Seconds allowed per trial | Modeled success floor |
| --- | ---: | ---: | ---: | ---: |
| Classical shifted pair, 95% | 6,210,000 | 21,900,000 | 1.233971 | 50.2945% |
| Classical shifted pair, 79.16% | 10,800,000 | 143,100,000 | 0.188846 | 50.2771% |
| Six index qubits | 6,300,000 | 11,550,000 | 2.339738 | 50.6095% |
| Full Fourier register | 4,860,000 | 10,050,000 | 2.688952 | 50.3577% |

[Recalculation](screen_band.py) · [Budgets](screen_band.json)

## Checks

The CPU simulation marked 148 small inputs by Lucas or Proth tests
and checked them by trial division. At five iteration counts it
compared direct diffusion and all ordered output pairs with the
closed forms. It also enumerated 328 small hypergeometric cases.
An independent calculation rotated good and bad amplitudes directly,
checked the two-output transformation on 1,280 eight-index cases,
and reproduced the two wide-subset bounds using hypergeometric
mass ratios. The screen budgets use directed mass rounding and an
independent decimal sum over zero through three and at least four
prime positions. These checks used classical hardware.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B coherent_band.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B screen_band.py
