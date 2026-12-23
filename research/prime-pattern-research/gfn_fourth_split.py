"""Separate the two field paths inside one 256-thread fourth-power middle."""

from gfn_discovery_rotated_native import sources as original
from gfn_five_sources import _replace
from gfn_skip_layers import rounded


TERMINAL = "PAIR_INLINE void terminal(S* x, S q, const Bank* table, int start) {"
MIDDLE = "__global__ void __launch_bounds__(256,3) middle(U* data, const Bank* __restrict__ roots) {"
SCRATCH = "    __shared__ TileWord scratch[1088];"


def function(header, signature):
    start = header.index(signature)
    return header[start:header.index("\n}", start)+2]


def separate_ends(header):
    """T uses the original chained dot and finish, reading the port's end roots."""
    reference = original("reference", 0)[rounded.LAYOUT]
    dot = "PAIR_INLINE void dot8("
    assert function(header, dot) == function(reference, dot)
    old = function(header, TERMINAL)
    fixed = function(reference, TERMINAL)
    start = old.index("    const auto ends")
    stop = old.index("    I a[8], b[8];")
    fixed = _replace(fixed, """    const Root w = load<deep>(table,start+deep,q);
    const Root inverse = load<deep,true>(table,start,q);
""", old[start:stop])
    fixed = _replace(fixed, "void terminal(", "void fixed_terminal(")
    variable = _replace(old, "void terminal(", "void variable_terminal(")
    variable = _replace(variable, "    if (q<=last_variable) {", "    {")
    # The CPU replay dispatches using q. The device makes its uniform
    # decision by field index before entering either transform.
    replay = TERMINAL+"""
    if (q<=last_variable) variable_terminal(x,q,table,start);
    else fixed_terminal(x,q,table,start);
}"""
    return _replace(header, old, fixed+"\n\n"+variable+"\n\n"+replay)


def specialize(data):
    """Return a new source mapping, retaining the original grid, storage and ABI."""
    header = separate_ends(data[rounded.LAYOUT])
    old = function(header, MIDDLE)
    inner = _replace(old, MIDDLE+"\n"+SCRATCH, """template<bool Variable>
PAIR_INLINE void field_middle(U* data, const Bank* __restrict__ roots, TileWord* scratch) {""")
    inner = _replace(inner, "    terminal(x,q,table,start);", """
    if constexpr (Variable) variable_terminal(x,q,table,start);
    else fixed_terminal(x,q,table,start);""")
    # Keep shared storage outside the branch. Every thread in a block
    # enters the same specialization, including all synchronization sites.
    dispatch = MIDDLE+"\n"+SCRATCH+"""
    static_assert(fields==11);
    static_assert(primes[0]<=last_variable && primes[1]<=last_variable &&
                  primes[2]<=last_variable && primes[3]<=last_variable &&
                  primes[4]<=last_variable);
    static_assert(primes[5]>last_variable && primes[6]>last_variable &&
                  primes[7]>last_variable && primes[8]>last_variable &&
                  primes[9]>last_variable && primes[10]>last_variable);
    if (blockIdx.y<5) field_middle<true>(data,roots,scratch);
    else field_middle<false>(data,roots,scratch);
}"""
    result = data.copy()
    result[rounded.LAYOUT] = _replace(header, old, inner+"\n\n"+dispatch)
    return result
