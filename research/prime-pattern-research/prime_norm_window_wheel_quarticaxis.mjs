// In-memory parity of positive odd square sums, including repeated inputs.
function axisTest(limit, broad = false) {
  const degrees = [9, 17, 25, 33, 65, 73, 129, 257]
  const marks = {}
  for (const degree of degrees) {
    const bits = new Uint8Array(limit + 1)
    const high = degree === 25 ? 16 : degree === 73 ? 64 : degree - 1
    const rest = degree - 1 - high
    for (let x = 1; x*x <= limit; x += 2) {
      for (let y = 1; x*x + high*y*y <= limit; y += 2) {
        const base = x*x + high*y*y
        if (!rest) {
          bits[base] ^= 1
        } else {
          for (let z = 1; base + rest*z*z <= limit; z += 2) {
            bits[base + rest*z*z] ^= 1
          }
        }
      }
    }
    marks[degree] = bits
  }

  const counts = {}
  const examples = {}
  for (let n = broad ? 9 : 33; n <= limit; n += broad ? 8 : 32) {
    if (Number.isInteger(Math.sqrt(n))) continue
    let kind = 0
    for (let d = 3; d*d <= n; d += 2) {
      if (n % d === 0) kind = 1
      if (n % (d*d) === 0) {
        kind = 2
        break
      }
    }
    const [a, b, c, d, e, f, g, h] = degrees.map(degree => marks[degree][n])
    const old = a && b
    const cubic = d && e && !f
    const left = c && d && h
    const right = c && e && g
    const high = c && (d ^ g) && (e ^ h)
    const wide = c && (a ^ d ^ g) && (b ^ e ^ h)
    if (kind === 1 && (high || wide)) throw Error('merged collision ' + n)
    if ((n === 257 || n === 257*31*31) && !(high && wide)) throw Error('missing witness')
    if (n % 32 !== 1) continue
    if (!kind && (high !== (left || right) || wide !== (old || left || right))) {
      throw Error('wrong merged tag ' + n)
    }
    const merged = wide || cubic
    const union = old || cubic || left || right
    if (kind === 1 && union) throw Error('squarefree collision ' + n)
    if (!kind && old + cubic + left + right > 1) throw Error('prime overlap ' + n)
    if (!kind && (left !== (d && h) || right !== (e && g))) throw Error('prime mismatch ' + n)
    for (const [name, hit] of Object.entries({all: true, old, cubic, left, right, union, high, wide, merged})) {
      if (!hit) continue
      counts[name] ??= [0, 0, 0]
      counts[name][kind]++
      if (kind === 2) examples[name] ??= n
    }
  }
  return {counts, examples}
}

console.log(JSON.stringify(axisTest(65536)))
console.log(JSON.stringify(axisTest(262144, true)))
