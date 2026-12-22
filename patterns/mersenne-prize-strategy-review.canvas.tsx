import { Divider, H1, H2, Row, Select, Stack, Text, useHostTheme, useState } from "cursor/canvas";

const candidates = [
  { p: 332268407, digits: 100022758, bits: 82, label: "Screened GPU candidate · M332268407",
    screen: "PrimeNet records a completed Pollard P−1 screen with bounds 100,000 and 1,000,000. The checked base-3 test started from seed 3." },
  { p: 344700023, digits: 103765047, bits: 76, label: "CPU and factoring candidate · M344700023",
    screen: "The pilot included trial factoring and Pollard P−1. The Mac and the former A100 run independently matched all 43,087,503 bytes at step 24,000." },
];

export default function PrizeReview() {
  const theme = useHostTheme();
  const [selected, select] = useState(String(candidates[0].p));
  const c = candidates.find(item => String(item.p) === selected) || candidates[0];
  const odds = c.p * 0.5772156649015329 / (c.bits - 1);
  const linkStyle = { color: theme.text.link };
  return (
    <Stack gap={17} style={{ maxWidth: 810, margin: "0 auto", padding: 24, color: theme.text.primary }}>
      <H1>Mersenne prime prize review</H1>
      <Text tone="secondary" size="small">December 2026 · The checkpoints, screening depths and odds below describe the initial Mersenne pilot.</Text>
      <Text><strong>The pilot found no prize-winning prime.</strong> EFF paid the original $100,000 award in 2009. The 100-million-digit award was set at $150,000. The GIMPS policy allocated $50,000 to the eligible discoverer. At the screened candidate’s modeled odds, even if every successful test earned that share, the expected gross payout would be about 2.1¢ per test.</Text>
      <H2>The screened candidate</H2>
      <Text>For 2^332268407 − 1, an independent CPU calculation from seed 3 matched all 41,533,551 bytes in each of the two GPU registers at step 55. The scheduling estimate used a local test without a PrimeNet reservation.</Text>
      <Text><strong>The pilot saved step 4,151 of 332,268,407, about 0.00125%.</strong> The first block of 2,048 updates passed at step 2,103 in 185.85 seconds, or 90.75 ms per update. The next block took 375.84 seconds and passed at step 4,151. The factoring job resumed during that second block. Sustaining the first rate would take about 349 days for one test, before interruptions, proof generation and independent confirmation. Both checks verified intermediate arithmetic.</Text>
      <Text>The full base-3 test takes 332,268,407 squarings. A completed power-7 proof would let a verifier check the computation with 2,595,847 final squarings and seven challenge rounds. A positive result would still need a deterministic primality proof.</Text>
      <Text>PrimeNet’s prior trial factoring covers divisors below 2^82. A ten-second CPU search screened the next 100,000,000 multipliers in q = 2kp + 1. After sieving, 5,782,387 modular exponentiations found no factor. The entire next band would take about 24 years at this one-core rate. A daily public check can retire the local test early for an exactly verified divisor or two matching, verified Lucas–Lehmer results reported by different users.</Text>
      <Divider />
      <H2>Why the screened run checks its arithmetic</H2>
      <Text>On the known prime 2^21701 − 1, a single bit was flipped two updates before the end, before checksumming. The released Mac GPU client produced a nonzero result. Both Jacobi checks passed at all three steps, both result files agreed, and the production supervisor archived the complete residue and closed the isolated run as composite. An independent CPU run started only for a positive or conflict would miss this prime.</Text>
      <Text>The checked Lucas–Lehmer mode caught the same fault, rolled back one step and recovered all 2,713 zero bytes. In the earlier low-bit experiment, 22 of 64 injected flips passed both signs at all three steps. Repeated checks are correlated because the next two offsets are x² and (x−2)(x+2). The real hardware fault rate is unknown.</Text>
      <Divider />
      <H2>Compare candidates</H2>
      <Text>A scan of 2,409 prime exponents near the threshold found 295 with no recorded primality test or known factor. Exact modular arithmetic confirmed proper factors for 1,603 others. PrimeNet marked another 299 composite and listed 212 with unconfirmed composite reports. The selected exponent ranked first among the unassigned candidates screened, assuming equal time per update. A higher-ranked 83-bit candidate already had a probable-prime test assigned.</Text>
      <label style={{ display: "inline-flex", alignItems: "center", gap: 12 }}>
        <Text tone="secondary" size="small">Exponent</Text>
        <Select value={selected} options={candidates.map(item => ({ value: String(item.p), label: item.label }))} onChange={select} />
      </label>
      <Row wrap gap={28}>
        <Stack gap={2}><Text tone="secondary" size="small">Estimated chance of primality</Text><H2>1 in {(odds / 1000000).toFixed(2)} million</H2></Stack>
        <Stack gap={2}><Text tone="secondary" size="small">Decimal digits</Text><H2>{c.digits.toLocaleString("en-US")}</H2></Stack>
        <Stack gap={2}><Text tone="secondary" size="small">Modeled gross prize per test*</Text><H2>{(5000000 / odds).toFixed(2)}¢</H2></Stack>
      </Row>
      <Text>GIMPS lists completed trial factoring through 2^{c.bits}. {c.screen}</Text>
      <Text tone="secondary" size="small">*The estimate uses GIMPS’s trial-factoring heuristic and assumes every prime found wins the $50,000 share. It excludes costs, competition and the extra screening from Pollard P−1.</Text>
      <Text>An earlier estimate of 16.2% more modeled chance per GPU day assumed equal time per update. The older exponent averaged 56.211 ms over 4,096 classic Lucas–Lehmer steps. The smaller exponent would need to average under 65.34 ms to beat that rate after allowing for its better odds and shorter test. Its checked run measured 90.75 ms. The two short benchmarks used different error checks and ran at different times.</Text>
      <Text>At the screened candidate’s modeled odds, a predictor that always answers “composite” scores about 99.99996% accuracy and discards every winner. A prediction model would need to demonstrate more primes found per GPU day on previously unseen candidates at comparable factoring depths.</Text>
      <Row wrap gap={15}>
        <a style={linkStyle} href={"https://www.mersenne.org/M" + c.p}>Candidate history</a>
        <a style={linkStyle} href={"https://www.mersenne.org/assignments/?exp_lo=" + c.p + "&exp_hi=" + c.p + "&f=j"}>Assignment status</a>
        <a style={linkStyle} href="https://www.mersenne.org/various/math.php">GIMPS probability model</a>
      </Row>
      <Divider />
      <H2>Independent checks on M344700023</H2>
      <Text>The Mac CPU and A100 agreed on all 43,087,503 bytes of the Lucas–Lehmer state at step 24,000. The Mac CPU saved step 37,000 of 344,700,021 at 07:51 UTC. Pollard P−1 stage one found no factor at bound 10,000. An early GCD of the saved stage-two product was 1 at 10.10% of its run through 500,000.</Text>
      <Text><strong>Timing determines how much factoring is worthwhile.</strong> After clearance through 79 bits, the GIMPS heuristic gives the 80-bit band about a 1-in-79 chance of exposing a divisor. Against a 224-day classic test, that band saves expected GPU time if it takes less than about 68 GPU-hours. Its local runtime is still unmeasured. This calculation assumes a full test would otherwise run on the same GPU.</Text>
      <Text><strong>The probable-prime pilot checks for arithmetic faults.</strong> On this candidate the stock client caught an injected error, rolled back, and agreed with an independent CPU calculation at step 87. An independent CPU replay matched all 43,087,503 bytes of each register after a normal restart to step 343. A separate timing replay retained its log only. The pilot did not establish sustained speed in checked mode. This sequence starts at 3 and is separate from the scheduled classic Lucas–Lehmer calculation.</Text>
      <Text><strong>The proof file matters.</strong> On a known prime, the GPU matched all 2,261 bytes of a CPU-generated power-7 proof. Removing one saved midpoint before restart reduced the proof power to 6. On a known composite, an unwritable path produced a correct composite report with no proof. Independent verification can check the file and its final residue. A positive probable-prime result still needs deterministic confirmation.</Text>
      <Text><strong>Faster verification still requires a completed run.</strong> A power-7 proof for this exponent would take 2,692,969 final squarings and seven challenge rounds to verify. Producing it takes 344,700,023 squarings. Mersenne reduction makes each update cheaper. Each update still needs the previous residue. The first saved proof point is at step 2,692,969, well beyond the pilot.</Text>
      <Text><strong>A discovery needs prompt private reporting.</strong> Someone else can start the same exponent. The team planned to record a possible prime locally for private reporting. GIMPS uses receipt time in close races. EFF requires a deterministic proof of a specific integer and publication in a refereed journal before a claim. Every prime divisor of (10^10000000)! + 1 exceeds 10^10000000. This bound reaches the old tier. An open-tier claim requires an explicitly identified and verified prime with at least 100 million digits.</Text>
      <Row wrap gap={15}>
        <a style={linkStyle} href="https://www.eff.org/awards/coop">EFF award tiers</a>
        <a style={linkStyle} href="https://www.eff.org/awards/coop/rules">EFF claim rules</a>
        <a style={linkStyle} href="https://www.mersenne.org/legal/">GIMPS award rules</a>
      </Row>
    </Stack>
  );
}
