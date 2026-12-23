"""Trace, transpose and range-check the central modular circuits."""

from collections import Counter
from dataclasses import dataclass
from functools import cache
from itertools import product
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from flint import nmod_mat

from gfn_discovery_thirteen_binary import BANK, WORD, cap, fold_cap, shift, weighted
from gfn_discovery_thirteen_joint import COUNTS, SEED, functional, parameters, projection, units
from gfn_discovery_thirteen_mirror import mont_product
from gfn_discovery_thirteen_quartet import COMPILER, HEADER, ROOT, RUNTIME, encode, kernel_bodies


class Wire:
    def __init__(self, ops, op, a, b):
        self.ops = ops
        self.index = len(ops)
        ops.append((op, a, b))

    def __add__(self, other):
        return Wire(self.ops, "+", self.index, other.index)

    def __sub__(self, other):
        return Wire(self.ops, "-", self.index, other.index)

    def __rmul__(self, scalar):
        return Wire(self.ops, "fixed", self.index, scalar)


def circuit(mode, p):
    """Accumulate the transpose by reversing the very same straight-line program."""
    n, products, sums = COUNTS[mode]
    ops = []
    inputs = [Wire(ops, "input", i, None) for i in range(n)]
    rows = projection(mode, inputs, p)
    forward = ops.copy()
    # Contributions include a sign so subtraction never requires a separate negate.
    pending = [[] for _ in forward]
    for j, row in enumerate(rows):
        pending[row.index].append((1, Wire(ops, "diag", row.index, j)))
    out = [None]*n
    for i in reversed(range(len(forward))):
        op, a, b = forward[i]
        (sign, value), *others = pending[i]
        for relative, term in others:
            if sign == relative:
                value = value+term
            elif sign == 1:
                value = value-term
            else:
                sign, value = 1, term-value
        if op == "input":
            assert sign == 1
            out[a] = value.index
        elif op == "fixed":
            pending[a].append((sign, b*value))
        else:
            pending[a].append((sign, value))
            pending[b].append((sign if op == "+" else -sign, value))
    tally = Counter(op for op, _, _ in ops)
    assert (tally["fixed"]+tally["diag"], tally["+"]+tally["-"]) == (products, sums)
    constants = list(dict.fromkeys(b for op, _, b in ops if op == "fixed"))
    code = [(op, a, constants.index(b) if op == "fixed" else b) for op, a, b in ops]
    return code, out, constants


@dataclass
class Schedule:
    code: list
    outputs: list
    constants: dict
    limits: list
    exit_folds: int

    @property
    def tally(self):
        return Counter(op for op, _, _ in self.code)


@cache
def schedule(mode):
    """Generate one legal static schedule for the entire bank. Reuse a fold on later edges."""
    base, outputs, _ = circuit(mode, BANK[0])
    constants = {}
    for p in BANK:
        code, ends, constants[p] = circuit(mode, p)
        assert code == base and ends == outputs
    code, limits, latest = [], [], {}

    def emit(op, a, b, bounds):
        assert max(bounds) < WORD//2
        code.append((op, a, b))
        limits.append(bounds)
        return len(code)-1

    def folded(i):
        return [fold_cap(x, p) for x, p in zip(limits[latest[i]], BANK)]

    def add_bounds(a, b):
        return [x+y for x, y in zip(limits[latest[a]], limits[latest[b]])]

    for i, (op, a, b) in enumerate(base):
        if op == "input":
            latest[i] = emit(op, a, b, [p//2 for p in BANK])
        elif op in ("fixed", "diag"):
            bounds = [cap(x, p) for x, p in zip(limits[latest[a]], BANK)]
            latest[i] = emit(op, latest[a], b, bounds)
        else:
            while max(add_bounds(a, b)) >= WORD//2:
                def improvement(j):
                    return max(limits[latest[j]])-max(folded(j))
                target = max((a, b), key=improvement)
                assert improvement(target) > 0
                latest[target] = emit("fold", latest[target], None, folded(target))
            latest[i] = emit(op, latest[a], latest[b], add_bounds(a, b))
    extra = 0
    for i in outputs:
        if any(2*x >= 3*p for x, p in zip(limits[latest[i]], BANK)):
            assert all(2*x < 3*p for x, p in zip(folded(i), BANK))
            extra += 1
    return Schedule(code, [latest[i] for i in outputs], constants, limits, extra)


def replay(plan, p, row, diagonal):
    index = BANK.index(p)
    values = []
    for (op, a, b), bounds in zip(plan.code, plan.limits, strict=True):
        if op == "input":
            value = row[a]
        elif op == "fold":
            value = shift(values[a], p)
        elif op in ("fixed", "diag"):
            constant = diagonal[b] if op == "diag" else plan.constants[p][b]
            value = mont_product(values[a], constant, p)
            assert value == weighted(values[a], constant, p)
        else:
            value = values[a]+values[b] if op == "+" else values[a]-values[b]
        assert abs(value) <= bounds[index]
        values.append(value)
    return [values[i] for i in plan.outputs]


def source(mode):
    """Emit host and device code from the same trace, with one diagonal per lane."""
    plan = schedule(mode)
    n = len(plan.outputs)
    size = max(1, len(plan.constants[BANK[0]]))
    width = plan.tally["diag"]
    lines = [f"""
struct Field_{mode} {{ S q; Constant fixed[{size}]; }};
inline void core_{mode}(const S* x, const Constant* d, S* out, Field_{mode} field) {{
    const S q = field.q;
"""]
    for i, (op, a, b) in enumerate(plan.code):
        if op == "input":
            expr = f"x[{a}]"
        elif op == "fold":
            expr = f"fold(v{a},q)"
        elif op in ("fixed", "diag"):
            table = "d" if op == "diag" else "field.fixed"
            expr = f"times<true>(v{a},{table}[{b}],q)"
        else:
            expr = f"v{a} {op} v{b}"
        lines.append(f"    const S v{i} = {expr};")
    lines.extend(f"    out[{j}] = v{i};" for j, i in enumerate(plan.outputs))
    lines.append("}")
    core = "\n".join(lines)
    host = f"""
    if (name == "{mode}") {{
        Field_{mode} field{{}};
        S x[{n}], out[{n}];
        Constant d[{width}];
        std::cin >> field.q;
        for (auto& c : field.fixed) std::cin >> c.value >> c.aux;
        for (auto& c : d) std::cin >> c.value >> c.aux;
        for (S& v : x) std::cin >> v;
        if (!std::cin) return 1;
        core_{mode}(x,d,out,field);
        for (S v : out) std::cout << v << ' ';
        std::cout << '\\n';
        continue;
    }}
"""
    device = f"""
extern "C" __global__ void test_{mode}(const S* x, const Constant* d, S* out, Field_{mode} field) {{
    const U i = blockDim.x*blockIdx.x+threadIdx.x;
    core_{mode}(x+i*{n},d+i*{width},out+i*{n},field);
}}
"""
    return core, host, device


def samples(n, p, rng):
    for i, row in enumerate(units(n)):
        yield row, units(n)[n-1-i]
    for signs in product((-1, 1), repeat=4):
        yield [signs[i % 4]*(p//2) for i in range(n)], [rng.randrange(p) for _ in range(n)]
    for _ in range(16):
        yield [rng.randint(-(p//2), p//2) for _ in range(n)], [rng.randrange(p) for _ in range(n)]


def cases():
    for mode, (n, _, _) in COUNTS.items():
        plan = schedule(mode)
        rng = Random(SEED)
        for p in BANK:
            for index, (row, moments) in enumerate(samples(n, p, rng)):
                _, diagonal = parameters(mode, moments, p)
                x = nmod_mat(n, 1, [v % p for v in row], p)
                target = list(map(int, (functional(moments, p)*x).entries()))
                expected = replay(plan, p, row, diagonal)
                assert [v % p for v in expected] == target
                constants = plan.constants[p] or [0]
                def record(factors):
                    data = [mode, p]
                    for c in constants+factors:
                        data.extend(encode(c, p, True))
                    return " ".join(map(str, data+row))

                yield record(diagonal), expected
                if index == 0:
                    damaged = [4*c % p for c in diagonal]
                    wrong = replay(plan, p, row, damaged)
                    assert [v % p for v in wrong] == [4*y % p for y in target] != target
                    yield record(damaged), wrong


def host(folder, sources):
    program = HEADER+"\n#include <iostream>\n#include <string>\n"
    program += "\n".join(core for core, _, _ in sources)
    program += "\nint main() { std::string name; while (std::cin >> name) {\n"
    program += "".join(block for _, block, _ in sources)+"return 2; } }\n"
    exe = folder/"check"
    run([*COMPILER, "-I", ROOT, "-x", "c++", "-", "-o", exe],
        input=program, text=True, check=True, timeout=45)
    lines, expected = zip(*cases())
    result = run([exe], input="\n".join(lines)+"\n", text=True, capture_output=True, timeout=30)
    assert result.returncode == 0, result.stderr
    for line, row in zip(result.stdout.splitlines(), expected, strict=True):
        assert list(map(int, line.split())) == row
    print("UBSan blocks, words, including damaged blocks",
          len(lines), sum(map(len, expected)), len(COUNTS)*len(BANK))


def device(folder, sources):
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    program = HEADER+"\n".join(core.replace("inline void", "__device__ __forceinline__ void")+entry
                               for core, _, entry in sources)
    seen = set()
    print("Mode, internal folds, exit prefolds, diagonal, PTX sites, high, read bytes, write bytes")
    for name, _, ops in kernel_bodies(folder, program):
        mode = name.removeprefix("test_")
        seen.add(mode)
        plan = schedule(mode)
        n, products, _ = COUNTS[mode]
        assert not any(op.startswith(("bra", "bar", "shfl")) for op in ops)
        assert ops["mul.hi.s32"] == 2*products
        read = 4*ops["ld.global.b32"]+8*ops["ld.global.b64"]
        written = 4*ops["st.global.b32"]+8*ops["st.global.b64"]
        assert read == 4*n+8*plan.tally["diag"] and written == 4*n
        print(mode, plan.tally["fold"], plan.exit_folds, plan.tally["diag"],
              ops.total(), ops["mul.hi.s32"], read, written)
    assert seen == set(COUNTS)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable schedule checks")
    programs = [source(mode) for mode in COUNTS]
    with TemporaryDirectory() as tmp:
        host(Path(tmp), programs)
        device(Path(tmp), programs)
