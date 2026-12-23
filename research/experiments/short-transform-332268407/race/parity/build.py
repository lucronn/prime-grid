"""Build an isolated 8M-word, parity-assisted PRPLL Metal replay."""
from pathlib import Path
import subprocess
import os

here = Path(__file__).resolve().parent
os.chdir(here)
src = Path("../checked-prpll/src")
assert (src.parent/"revision").read_text()=="1f58cbc624bc8659f01ee556398bf164f32a500d"
cl = src/"cl"


def section(name, edits):
    code = (cl/name).read_text()
    marker = "#elif FFT_TYPE == FFT3161\n"
    parts = code.split(marker)
    if len(parts) != len(edits)+1:
        raise ValueError(f"wrong count in {name}")
    for index,changes in enumerate(edits,1):
        body,sep,tail = parts[index].partition("#elif FFT_TYPE == FFT323161")
        for old,new,count in changes:
            if body.count(old)!=count:
                raise ValueError((name,old,body.count(old),count))
            body = body.replace(old,new)
        parts[index] = body+sep+tail
    Path(name).write_text(marker.join(parts))


# For each of the NW pairs loaded by one lane, keep the low bits of
# both signed digits. The upper half of the packed word is normally 0.
pack = """
    packedBits |= ((u32)DIGIT.x & 1u) << (2*i);
    packedBits |= ((u32)DIGIT.y & 1u) << (2*i+1);
"""
section("fftp.cl", [[
    ("Trig smallTrig) {","Trig smallTrig, P(u32) savedBits) {",1),
    ("  in += g * WIDTH;", "  u32 packedBits = 0;\n  in += g * WIDTH;",1),
    ("    // Convert and weight input",pack.replace("DIGIT","in[p]"),1),
    ("  fft_WIDTH(lds31,", "  savedBits[g*G_W+me] = packedBits;\n  fft_WIDTH(lds31,",1),
]])

# In a square, off-diagonal terms occur twice. Of the two possible
# diagonal terms at even index 2d, exactly one has a unit weight.
lookup = """
#if PFA || (NWORDS != 8388608) || (EXP != 332268407) || (NW != 8)
#error Only the checked power-of-two geometry is supported
#endif
u32 expectedParity(CP(u32) savedBits, u32 col, u32 row) {
    u32 d = col*BIG_HEIGHT+row;
    // r_i = (-i*p) mod N. The unscaled term has r_i < N/2.
    u32 upper = ((0u - d*(u32)EXP) & (NWORDS/2)) != 0;
    u32 srcRow = (col & 1)*(BIG_HEIGHT/2) + (row >> 1);
    u32 srcLane = (col >> 1) % G_W;
    u32 packedBits = savedBits[srcRow*G_W+srcLane];
    u32 bit = 2*(col/(2*G_W)) + (row&1) + upper*NW;
    // Bit 16 marks a regular multiplication or the uncorrected control.
    return ((packedBits >> bit) & 1) | ((packedBits >> 15) & 2);
}
"""
lift = """
  // Signed CRT coefficient = n61*M31 + n31. M31*M61 is odd.
  if (parity < 2 && (((u32)n61 ^ n31 ^ parity) & 1u)) {
    n61 += n61 < 0 ? (i64)M61 : -(i64)M61;
    atomic_add(counters, 1u);
  }
  // Flag values within 1/16 of the reconstruction boundary. Regular
  // products have half as much range as parity-assisted squares.
  u32 ceiling = parity < 2 ? 0x1e000000u : 0x0f000000u;
  if ((u32)abs((i32)hi32(n61)) >= ceiling) atomic_add(counters+1, 1u);
"""
section("carryinc.cl", [
    [
        ("// Apply inverse weight,",lookup+"\n// Apply inverse weight,",1),
        ("u32* maxROE) {","u32* maxROE, u32 parity, P(u32) counters) {",1),
        ("i64 n61 = balancedModM61(u61);","i64 n61 = balancedModM61(u61);\n"+lift,1),
    ],
    [
        ("float* carryMax) {","float* carryMax, u32 parity, P(u32) counters) {",2),
        ("hasInCarry, inCarry, maxROE);","hasInCarry, inCarry, maxROE, parity, counters);",2),
        ("true, midCarry, maxROE);","true, midCarry, maxROE, parity & 2u, counters);",2),
    ],
])
section("carry.cl", [[
    ("P(uint) bufROE) {","P(uint) bufROE, CP(u32) priorBits, P(u32) counters) {",1),
    ("&roundMax, &carryMax);","&roundMax, &carryMax,\n"
     "                                expectedParity(priorBits,G_W*gx+me,line+i),counters);",1),
]])
section("carryfused.cl", [[
    ("NttWtTab nttWeights) {","NttWtTab nttWeights, CP(u32) priorBits, P(u32) nextBits, P(u32) counters) {",1),
    ("&roundMax, &carryMax);","&roundMax, &carryMax,\n"
     "                      expectedParity(priorBits,lowMe+i*G_W,line),counters);",1),
    ("  // Apply each 32 or 64 bit carry", "  u32 packedBits = 0;\n  // Apply each 32 or 64 bit carry",1),
    ("wu[i] = carryFinal(wu[i], carry[i], biglit0);",
     "wu[i] = carryFinal(wu[i], carry[i], biglit0);"+pack.replace("DIGIT","wu[i]"),1),
    ("  fft_WIDTH2(lds31", "  nextBits[line*G_W+lowMe] = packedBits;\n  fft_WIDTH2(lds31",1),
]])

files = sorted((src/"cuda").glob("*.cuh")) + sorted(cl.glob("*.cl"))
files = [Path(f.name) if Path(f.name).is_file() else f for f in files]
with open("bundle.cpp","wb") as dest:
    subprocess.run(["bash","../checked-prpll/genbundle.sh",*files,"--",*sorted((cl/"gcd").glob("*.cl"))],
                   check=True,stdout=dest)
objects = [p for p in sorted((src.parent/"build-metal").glob("*.o")) if p.name not in ("bundle.o","main.o")]
worker = (src/"main.cpp").read_text()
prefix = worker.split("struct CheckedBlock {")[0]
Path("inputs.h").write_text(prefix)

def replace(old,new):
    global worker
    if worker.count(old)!=1:
        raise ValueError(old)
    worker = worker.replace(old,new)

replace('1:512:9:1K:101','1:512:8:1K:101')
replace('plan.maxExp() < exponent',
        'plan.shape.size() != (1u<<23) || plan.maxExp() + (1u<<22) < exponent')
replace("    bool paced;", """    bool paced;
    static constexpr unsigned lanes = (1u<<23)/16;
    Buffer<u32> a{nullptr,&gpu.queue,lanes};
    Buffer<u32> b{nullptr,&gpu.queue,lanes};
    Buffer<u32> off{nullptr,&gpu.queue,lanes};
    Buffer<u32> stats{nullptr,&gpu.queue,2};""")
replace("        const auto x = loadValue(file(start, false));",
        """        if (gpu.useLongCarry || gpu.wantROE) throw std::runtime_error("unsupported carry path");
        off.write(std::vector<u32>(lanes,1u<<16));
        gpu.kfftP.setFixedArgs(3,a);
        const auto x = loadValue(file(start, false));""")
replace("            gpu.square(buf, buf, lead, out, tripleLast && i == count);",
        """            auto& prior = i%2 ? a : b;
            auto& next = i%2 ? b : a;
            if (i == count) {
                auto& finalCarry = tripleLast ? gpu.kCarryM : gpu.kCarryA;
                finalCarry.setFixedArgs(5,prior,stats);
            } else {
                gpu.kCarryFused.setFixedArgs(8,prior,next,stats);
            }
            gpu.square(buf, buf, lead, out, tripleLast && i == count);""")
replace("        for (unsigned k = start + block;", "        stats.zero();\n        for (unsigned k = start + block;")
replace("            gpu.modMul(gpu.bufCheck, gpu.bufData);",
        """            gpu.kCarryA.setFixedArgs(5,off,stats);
            gpu.modMul(gpu.bufCheck, gpu.bufData);""")
replace("        saveValue(file(end, false), x);",
        r"""        auto counts = stats.read();
        std::printf("PARITY corrections=%u near_limit=%u\n",counts[0],counts[1]);
        if (counts[1]) throw std::runtime_error("coefficient near range limit, retry on 9M");
        saveValue(file(end, false), x);""")
Path("worker.cpp").write_text(worker)
flags = ["clang++","-std=c++20","-O3","-DNDEBUG","-flto","-DMETAL_BACKEND",
         "-I"+str(src),"-I"+str(src/"metal"),"-isystem","/opt/homebrew/include"]
subprocess.run([*flags,"-c","bundle.cpp","-o","bundle.o"],check=True)
for name,binary in (("parity.cpp","replay"),("worker.cpp","checked-8m")):
    subprocess.run([*flags,"-L/opt/homebrew/lib",name,"bundle.o",*objects,
                    "-lgmpxx","-lgmp","-framework","Metal","-framework","Foundation","-o",binary],check=True)
