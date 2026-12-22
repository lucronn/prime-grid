import { Button, Divider, H1, H2, Row, Select, Stack, Text, useHostTheme, useMemo, useState } from "cursor/canvas"

// Every distinct nonwrapping square with 35 or more primes, excluding folds.
// [center integer, prime count], ordered by count and then center integer.
const records: [number, number][] = [
  [440177, 40], [410147, 39], [247607, 38], [380117, 38], [470207, 38],
  [650263, 38], [199937, 37], [208003, 37], [259997, 37], [283273, 37],
  [290027, 37], [320057, 37], [350087, 37], [192587, 36], [194143, 36],
  [217577, 36], [229967, 36], [238033, 36], [254203, 36], [268187, 36],
  [277637, 36], [298217, 36], [418967, 36], [448997, 36], [500113, 36],
  [500237, 36], [530143, 36], [530267, 36], [560173, 36], [560297, 36],
  [590327, 36], [620233, 36], [620357, 36], [2086787, 36], [193183, 35],
  [195913, 35], [208127, 35], [208723, 35], [222617, 35], [224173, 35],
  [229843, 35], [238157, 35], [268063, 35], [284233, 35], [319933, 35],
  [483647, 35], [489193, 35], [517333, 35], [547363, 35], [566563, 35],
  [577393, 35], [595453, 35], [607423, 35], [735017, 35], [797897, 35],
  [1142507, 35], [1172537, 35], [1408573, 35], [1577627, 35], [1996697, 35],
  [2026727, 35], [4597843, 35], [10110013, 35], [10140043, 35], [10170073, 35],
  [15113803, 35], [18396403, 35], [29799437, 35], [29829467, 35],
]
const width = 30030
const saved = 15113803
const sameColumn = 489193
const offsets = Array.from({length: 13}, (_, i) => 6-i)
const format = (n: number) => n.toLocaleString("en-US")
const signed = (n: number) => n>0 ? "+"+n : String(n)
const cuts = [
  {value: "0", label: "All primes"},
  {value: "13", label: "Survive divisors through 13"},
  {value: "23", label: "Survive divisors through 23"},
  {value: "719", label: "Survive divisors through 719"},
]
const options = records.map(([center, count]) => ({
  value: String(center),
  label: count+" primes · "+format(center)+(center===saved ? " · saved" : "")
}))

function leastDivisor(n: number) {
  if (n%2===0) return 2
  for (let d=3; d*d<=n; d+=2) {
    if (n%d===0) return d
  }
  return n
}

function square(center: number, reverse: boolean) {
  // Match the upper half of the viewer, increasing up and to the left.
  const xs = reverse ? [...offsets].reverse() : offsets
  const cells = offsets.flatMap(y => xs.map(x => {
    const n = center + width*y + x
    const factor = leastDivisor(n)
    const prime = factor===n
    const strikes = [17,19,23].filter(p => n%p===0)
    const detail = prime ? "Prime" : format(factor)+" × "+format(n/factor)
    return {n, x, y, factor, prime, detail, strikes}
  }))
  return {center, cells, xs}
}

const reference = square(saved, false)
type Board = ReturnType<typeof square>

export default function PrimeSquares() {
  const theme = useHostTheme()
  const colors = theme.chart.palette
  const [center, setCenter] = useState(records[0][0])
  const [reverse, setReverse] = useState(false)
  const [cut, setCut] = useState(0)
  const [cursor, setCursor] = useState(84)
  const other = useMemo(() => square(center, reverse), [center, reverse])
  const shown = (c: Board["cells"][number]) => cut===0 ? c.prime : c.factor>cut
  const common = reference.cells.map((c, k) => shown(c) && shown(other.cells[k]))
  const matches = common.filter(Boolean).length
  const unit = cut===0 ? "primes" : "survivors"
  const legend = [
    ["Both squares", colors.purple], ["Saved only", colors.green], ["Comparison only", colors.blue],
    ...(cut===23 ? [["Multiple strikes", colors.deepOrange]] : []),
    ["Removed after 13", theme.fill.primary], ["Blocked by 2–13", theme.fill.quaternary],
  ]
  function choose(n: number) {
    setCenter(n)
    setCursor(84)
    setReverse(false)
  }
  function board(data: Board, title: string, color: string) {
    const cells = data.cells
    const total = cells.filter(shown).length
    const column = cells.filter(c => c.x===0 && shown(c)).length
    const active = cells[cursor]
    const gridStyle = {display:"grid", gridTemplateColumns:"repeat(13, minmax(0, 1fr))", gap:3}
    return <Stack gap={6} style={{flex:"1 1 288px", minWidth:0}}>
      <H2>{title}</H2>
      <Text>{total} {unit} · {column} in the middle column</Text>
      <Text size="small" tone="secondary">Center {format(data.center)} · column offset</Text>
      <div style={gridStyle}>
        {data.xs.map(x=><span key={x} style={{textAlign:"center", fontSize:11, color:theme.text.secondary}}>{signed(x)}</span>)}
      </div>
      <div role="grid" aria-label={title+" · use arrow keys to inspect cells"} style={gridStyle}>
        {cells.map((c,k) => {
          const multiple = cut===23 && c.factor>13 && c.strikes.length>1
          const fill = multiple ? colors.deepOrange : common[k] ? colors.purple : shown(c) ? color :
            c.factor<=13 ? theme.fill.quaternary : theme.fill.primary
          const label = format(c.n)+" · "+c.detail+(multiple ? " · divisible by "+c.strikes.join(" and ") : "")
          const cross = c.x===active.x || c.y===active.y
          return <button key={k} role="gridcell" type="button" title={label} aria-label={label}
            tabIndex={k===cursor ? 0 : -1}
            onMouseEnter={()=>setCursor(k)} onClick={()=>setCursor(k)} onFocus={()=>setCursor(k)}
            onKeyDown={(e: {key: string, preventDefault(): void, currentTarget: HTMLButtonElement})=>{
              const delta: Record<string,number> = {ArrowUp:-13,ArrowDown:13,ArrowLeft:-1,ArrowRight:1}
              if (!(e.key in delta)) return
              e.preventDefault()
              const next = k+delta[e.key]
              if (!cells[next] || (Math.abs(delta[e.key])===1 && cells[next].y!==c.y)) return
              const target = e.currentTarget.parentElement?.children[next] as HTMLButtonElement | undefined
              target?.focus()
            }}
            style={{minWidth:0, aspectRatio:"1", background:fill, cursor:"crosshair", padding:0, border:0,
              borderRadius:shown(c) && c.x!==0 ? "50%" : 2,
              outline:k===cursor ? "2px solid "+theme.text.primary : cross ? "1px solid "+theme.stroke.primary : "none",
              outlineOffset:-1}}/>
        })}
      </div>
      <div style={gridStyle}>
        {data.xs.map(x=><span key={x} style={{fontSize:12, textAlign:"center", color:theme.text.secondary}}>
          {cells.filter(c=>c.x===x && shown(c)).length || "·"}
        </span>)}
      </div>
      <Text weight="semibold">{format(active.n)} · {active.detail}</Text>
      <Text size="small" tone="secondary">Row {signed(active.y)} · column {signed(active.x)}
        {active.strikes.length>1 ? " · divisible by "+active.strikes.join(" and ") : ""}</Text>
    </Stack>
  }

  return <Stack gap={15}>
    <H1>Thirteen primes down the middle</H1>
    <Text>At width 30,030, the line starting at 14,933,623 is the only run of 13 vertical primes through 536,838,145. Its square contains 35 primes.
      The densest square has 40 primes, with 10 down the middle.</Text>
    <Row wrap gap={8}>
      <Select aria-label="Comparison square" value={String(center)} options={options}
        onChange={v=>choose(Number(v))} style={{flex:"1 1 220px"}}/>
      <Select aria-label="Sieve stage" value={String(cut)} options={cuts}
        onChange={v=>setCut(Number(v))} style={{flex:"1 1 220px"}}/>
    </Row>
    <Row wrap gap={8}>
      <Button onClick={()=>choose(records[0][0])}>Densest square</Button>
      <Button onClick={()=>choose(sameColumn)}>Same column</Button>
      <Button onClick={()=>setReverse(!reverse)}>{reverse ? "Restore orientation" : "Mirror comparison"}</Button>
      <Button variant="ghost" onClick={()=>{setCut(23);setCursor(7*13+2)}}>Show double strikes</Button>
    </Row>
    <div style={{display:"flex", flexWrap:"wrap", gap:24}}>
      {board(reference,"Saved line",colors.green)}
      {board(other,reverse ? "Comparison · mirrored" : "Comparison",colors.blue)}
    </div>
    <Row wrap gap={12}>
      <Text weight="semibold">{matches} shared positions</Text>
      {legend.map(([label,fill])=><span key={label} style={{display:"inline-flex", alignItems:"center", gap:5}}>
        <span style={{width:12, height:12, background:fill, border:"1px solid "+theme.stroke.tertiary}}/>
        <Text size="small">{label}</Text>
      </span>)}
    </Row>
    <Text size="small" tone="secondary">Each row up adds 30,030. Each column left adds 1{reverse ? " on the saved square and subtracts 1 on its comparison" : ""}.
      The bottom row counts highlighted cells per column. Point at a cell or use the arrow keys to compare integers.</Text>
    <Divider/>
    <H2>Why these five columns?</H2>
    <Text>30,030 is the product of 2, 3, 5, 7, 11 and 13. Each divides an entire column or misses it in these squares.
      Only 192 of the 30,030 starting positions per cycle leave five columns clear.
      All 69 distinct squares with at least 35 primes have the same arrangement or its mirror.</Text>
    <Text>{cut===23 ? "Gold marks a cell struck more than once by 17, 19 or 23 after screening through 13. They hit nine times in the saved square, removing only seven cells. Just four of the 240 residue combinations that preserve the center achieve this minimum." :
      cut===719 ? "The saved square retains 13 center primes and 26 neighbors. Of those neighbors, 22 are prime. A local comparison with other survivors predicts 18.5 on average." :
      cut===13 ? "The saved square and the densest square have 65 eligible cells each. Mirroring the densest square brings all 65 into alignment." :
      "Two squares centered in the same grid column each contain 35 primes. The earlier one has three primes in its center column. The saved one has all thirteen."}</Text>
    <Text size="small" tone="secondary">December 22, 2026 · Prime Grid census from 1 through 536,838,145. Among 536,281,258 distinct 13 × 13 squares visible on a single side, 34 contain more primes than the saved square and 35 equal it. The 360,227 placements crossing the fold reach 39 prime pixels. Overlapping placements count separately.</Text>
  </Stack>
}
