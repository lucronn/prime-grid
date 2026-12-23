# Could reordering just the multiplies recover the encoded distance?

## Protocol · December 21, 2026

The [native cost study](gfn_carry_mid_cost.md) assigns
one extra distance unit to a low multiply followed by
another multiply and three to a high multiply followed
by another multiply. Vary the order inside each maximal
consecutive run of the two opcodes, on the same two
compiled programs. Leave other positions fixed. Evaluate
the maximum possible saving of the centered build
against the **unmodified** lane-negative control.
Use both shifts and multipliers, the actual field branches,
and first-poll multiplicities.

* Ignore dependencies first, allowing every permutation.
  Then retain register read-after-write, write-after-read
  and write-after-write order as a stricter comparison.
  Test the formula against exhaustive permutations of
  short words and small precedence graphs. Require a case
  where ignoring dependencies overstates the savings.
* Compare the attainable change of the adjacency term
  with 13,818,560. Hold visits and the residual distance
  fixed in this diagnostic. If even arbitrary permutations
  fall short, retire run-only reordering under that model.
  If one passes, test the impact of recomputing the other
  costs before proposing any compiler trial. No change
  to a binary or claim about real issue time.

## Result

Rearranging just these runs cannot close the gap in
the stated model. The [enumerator](gfn_carry_mid_order.py)
gives a maximum saving of 7,095,232 even granting every
permutation. Respecting register order reduces it to
3,998,592. At fixed residual this leaves at least
**6,723,328** extra distance units with free permutations
and 9,819,968 with register order.

For a maximal run with n instructions, assign
\(w_i=1\) to IMAD and \(w_i=3\) to IMAD.HI. Its
adjacency charge in order \(\pi\) is
\[
 A(\pi)=\sum_{i=1}^n w_i-w_{\pi(n)}.
\]
If there is an order constraint pointing from i to a
later operation then i cannot end the run. Every other
operation can end it by moving just that operation to
the tail, preserving order on the rest. Thus subtract
the largest weight among the sinks. With no constraints
a run can save exactly two when it ends low and contains
a high, and zero otherwise. A one-operation run costs
zero. This proof permits arbitrary dependencies outside
the run to be ignored in the upper bound on savings.

The [control-word reader](gfn_carry_mid_cost.py) recovers
the actual program counter multiplicities. Every run
has constant multiplicity within each role, with no
incoming branch at any interior position. The second
test disallows register conflicts in either direction,
including a conservative register pair for a high
addend held in registers. Implicit compiler constraints
and distance residues would require recompilation.
All 1,098 combinations of lengths one to four, binary
weights and subsets of forward precedence edges agreed
with brute-force legal permutations. Register-style
ordering can matter, with 265 strict differences in
the exhaustive graph test.

| Centered role | Runs | Adjacency | Free saving | Register-order saving |
| --- | ---: | ---: | ---: | ---: |
| Carry | 3,344,160 | 7,406,624 | 393,472 | 262,336 |
| Forward | 3,089,152 | 15,521,088 | 2,171,136 | 1,176,384 |
| Inverse | 3,308,448 | 14,349,984 | 983,488 | 536,448 |
| Middle | 10,059,776 | 38,502,400 | 3,547,136 | 2,023,424 |
| Total | 19,801,536 | 75,780,096 | 7,095,232 | 3,998,592 |

The lane-negative control's own free and register-order
savings are 5,959,744 and 2,105,472. Both shifts and
both multipliers reproduce each row exactly. A successful
strategy in this model must also change the run
boundaries, the opcode mix or the residual. Next test
moving arithmetic separators across short runs. Require
a full new compiler audit of any surviving proposal.

Use the two [returned compiler trees](gfn_carry_mid.md#reproduction),
or supply the same combined directory twice.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_order.py "$one_root" "$four_root"
~~~

One M4 thread used .20 CPU seconds, .23 elapsed,
peak 32,473,088 bytes. Two probes bring the total
to .34 CPU, .39 elapsed. This diagnostic changes
no modeled discovery odds or price.
