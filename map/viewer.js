"use strict";

const $ = id => document.getElementById(id);
const format = new Intl.NumberFormat("en-US").format;
const clamp = (value, low, high) => Math.max(low, Math.min(value, high));
const width = heptagonTen.width;
const mid = (width - 1) / 2;
const last = (width * width + 1) / 2;
const tileSize = 151;
const tiles = width / tileSize;
const board = $("board");
const patch = $("cells");
const layer = $("layer");
const number = $("number");
const options = new URLSearchParams(location.hash.slice(1) || location.search);
const layouts = [...$("layouts").children];
const shapes = [...$("shapes").children];
let layout = layouts.find(b => b.dataset.layout === options.get("layout"))?.dataset.layout || "staggered";
let shape = shapes.find(b => b.dataset.shape === options.get("shape"))?.dataset.shape || "heptagon";
if ([...layer.options].some(o => o.value === options.get("layer"))) layer.value = options.get("layer");
if (location.protocol === "file:") $("back").href = "../Explore%20Prime%20Grid.html";

// Signed keys keep both placements of each integer. The negative half is
// reached by rotating 180 degrees. On the spiral each arm uses half a ring.
function point(key) {
  const d = Math.abs(key) - 1;
  const sign = Math.sign(key);
  if (layout !== "spiral") {
    const y = Math.floor((sign * d + mid) / width);
    return { x: sign * d - y * width, y };
  }
  const r = Math.ceil((Math.sqrt(2 * d + 1) - 1) / 2);
  const offset = d - 2 * r * (r - 1);
  const x = offset <= 2 * r ? r : 3 * r - offset;
  const y = offset <= 2 * r ? offset - r : r;
  return { x: x * sign, y: y * sign };
}

function keyAt(x, y) {
  if (Math.max(Math.abs(x), Math.abs(y)) > mid) return 0;
  if (layout !== "spiral") {
    const d = y * width + x;
    return d < 0 ? d - 1 : d + 1;
  }
  if (x + y < 0 || (x + y === 0 && x > 0)) return -keyAt(-x, -y);
  const r = Math.max(x, y);
  return 1 + 2 * r * (r - 1) + (x === r ? r + y : 3 * r - x);
}

const data = () => patternMaps[layout === "spiral" ? "spiral" : "rows"];
const extreme = () => layer.value === "empty" || layer.value === "isolated";
let groups, markers, selected, groupIndex, density, outline;
let cells, inspected;
let zoom = 1, panX = 0, panY = 0;
let view, frame, revealCenter;

function records() {
  const list = [];
  if (layer.value === "density") return list;
  if (layout === "staggered") {
    const catalogs = extreme()
      ? [[layer.value, layer.value === "empty" ? heptagonEmpty : heptagonIsolated]]
      : [["ten", heptagonTen], ["nine", heptagonNine]];
    for (const [study, catalog] of catalogs) {
      for (const group of catalog.groups) {
        const keys = group.centers.map(n => group.half === "lower" ? n : -n);
        list.push({ keys, study, count: catalog.primes, radius: catalog.radius });
      }
    }
  } else if (extreme()) {
    const { centers, radius } = data()[layer.value];
    for (const key of centers) list.push({ keys: [key], radius, count: layer.value === "empty" ? 0 : 1 });
  } else {
    for (const [count, patterns] of Object.entries(data().dense)) {
      for (const keys of patterns) list.push({ keys, count: Number(count), radius: 3 });
    }
  }
  list.sort((a, b) => b.count - a.count || b.keys.length - a.keys.length ||
    Math.abs(a.keys[0]) - Math.abs(b.keys[0]));
  if (layer.value === "repeats") return list.filter(g => g.keys.length >= 3);
  if (layer.value === "max") return list.filter(g => g.count === list[0].count);
  return list;
}

function geometry(sides) {
  const corners = Array.from({length: sides}, (_, i) => {
    const angle = 2 * Math.PI * i / sides;
    return { x: Math.sin(angle), y: -Math.cos(angle) };
  });
  const right = Math.max(...corners.map(p => p.x));
  const height = 1 + Math.max(...corners.map(p => p.y));
  const profile = corners.slice(0, Math.floor(sides / 2) + 1)
    .map(p => ({ row: (1 + p.y) / height, span: p.x / right }));
  return { corners, profile, aspect: 2 * right / height };
}

function span(v) {
  if (shape === "square") return 1;
  const profile = outline.profile;
  for (let i = 1; i < profile.length; ++i) {
    const a = profile[i - 1], b = profile[i];
    if (v <= b.row) return a.span + (v - a.row) * (b.span - a.span) / (b.row - a.row);
  }
  return 0;
}

function mapPoint(key) {
  const { x, y } = point(key);
  const v = (y + mid + .5) / width;
  return { u: .5 + x / width * span(v), v };
}

function tileIndex({ x, y }) {
  return Math.floor((y + mid) / tileSize) * tiles + Math.floor((x + mid) / tileSize);
}

// A color represents every cell in a tile. Rebuild the texture only when
// changing layouts. Panning and zooming rescale the existing counts.
function makeDensity() {
  const texture = document.createElement("canvas");
  texture.width = texture.height = tiles;
  const pen = texture.getContext("2d");
  const palette = [[16,24,49], [41,67,135], [22,122,154], [49,200,189], [218,255,195]];
  const pixels = pen.createImageData(tiles, tiles);
  data().counts.forEach((count, i) => {
    const percent = count * 100 / (tileSize * tileSize);
    const position = clamp((percent - 4) * 4 / 3, 0, 4);
    const stop = Math.min(3, Math.floor(position));
    for (let c = 0; c < 3; ++c) {
      const a = palette[stop][c], b = palette[stop + 1][c];
      pixels.data[4 * i + c] = a + (b - a) * (position - stop);
    }
    pixels.data[4 * i + 3] = 255;
  });
  pen.putImageData(pixels, 0, 0);
  return texture;
}

function surface(canvas) {
  const w = canvas.clientWidth, h = canvas.clientHeight;
  const ratio = Math.min(2, window.devicePixelRatio || 1);
  if (canvas.width !== Math.round(w * ratio)) canvas.width = Math.round(w * ratio);
  if (canvas.height !== Math.round(h * ratio)) canvas.height = Math.round(h * ratio);
  const ctx = canvas.getContext("2d");
  ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
  ctx.clearRect(0, 0, w, h);
  return { ctx, w, h, ratio };
}

function screen({ u, v }) {
  return { x: view.left + u * view.w, y: view.top + v * view.h };
}

function copies() {
  if (groupIndex < 0) return [selected];
  const keys = groups[groupIndex].keys;
  return layout !== "staggered" && selected < 0 ? keys.map(key => -key) : keys;
}

function paint() {
  frame = 0;
  const { ctx, w, h, ratio } = surface(board);
  const room = w < h * outline.aspect + 345 ? 42 : 0;
  const height = zoom * Math.min(h - room - 26, (w - 26) / outline.aspect);
  const length = height * outline.aspect;
  if (revealCenter && zoom > 1) {
    const { u, v } = mapPoint(selected);
    panX = (.5 - u) * length;
    panY = (.5 - v) * height;
  }
  revealCenter = false;
  panX = clamp(panX, -length / 2, length / 2);
  panY = clamp(panY, -height / 2, height / 2);
  view = { left: (w - length) / 2 + panX, top: (h - room - height) / 2 + panY, w: length, h: height };
  ctx.imageSmoothingEnabled = false;
  ctx.save();
  ctx.resetTransform();
  const first = Math.max(0, Math.ceil(view.top * ratio));
  const end = Math.min(board.height, Math.floor((view.top + height) * ratio));
  for (let i = first; i < end; ++i) {
    const v = ((i + .5) / ratio - view.top) / height;
    const rowWidth = length * span(v);
    const start = view.left + (length - rowWidth) / 2;
    ctx.drawImage(density, 0, Math.floor(v * tiles), tiles, 1,
      Math.round(start * ratio), i, Math.round(rowWidth * ratio), 1);
  }
  ctx.restore();

  const dot = markers.size > 20000 ? .85 : markers.size > 7000 ? 1.25 : markers.size > 250 ? 2 : 3;
  const size = Math.min(3, dot * Math.sqrt(zoom));
  ctx.fillStyle = markers.size > 7000 ? "#ffffffa8" : "#f7fcff";
  for (const marker of markers.values()) {
    const x = view.left + marker.u * length, y = view.top + marker.v * height;
    if (x < 0 || x > w || y < 0 || y > h) continue;
    ctx.fillRect(x - size / 2, y - size / 2, size, size);
  }
  const keys = copies();
  ctx.lineWidth = 2;
  ctx.textAlign = "center";
  ctx.textBaseline = "middle";
  ctx.font = "bold 11px system-ui";
  for (const [i, key] of keys.entries()) {
    const { x, y } = screen(mapPoint(key));
    const active = key === selected;
    ctx.fillStyle = active ? "#ffc46a" : "#0d2034";
    ctx.strokeStyle = active ? "#102034" : "#ffc46a";
    ctx.beginPath();
    ctx.arc(x, y, active ? 10 : 8, 0, 2 * Math.PI);
    ctx.fill();
    ctx.stroke();
    ctx.fillStyle = active ? "#0d1a29" : "#ffc46a";
    if (keys.length > 1) ctx.fillText(i + 1, x, y);
    else ctx.fillRect(x - 2, y - 2, 4, 4);
  }
  $("scale").textContent = Number(zoom.toFixed(1)) + "×";
  $("minus").disabled = zoom <= 1;
  $("plus").disabled = zoom >= 32;
}

function redraw() {
  if (!frame) frame = requestAnimationFrame(paint);
}

function fit() {
  zoom = 1;
  panX = panY = 0;
  redraw();
}

function magnify(factor, x = board.clientWidth / 2, y = board.clientHeight / 2) {
  const target = clamp(zoom * factor, 1, 32);
  if (target === 1) return fit();
  const cx = view.left + view.w / 2 - panX;
  const cy = view.top + view.h / 2 - panY;
  panX = x - cx - (x - cx - panX) * (target / zoom);
  panY = y - cy - (y - cy - panY) * (target / zoom);
  zoom = target;
  redraw();
}

const primes = [];
for (let n = 2; n * n <= last; ++n) {
  if (!factor(n)) primes.push(n);
}
function factor(n) {
  for (const p of primes) {
    if (p * p > n) break;
    if (n % p === 0) return p;
  }
  return 0;
}

function neighborhood() {
  const { x, y } = point(selected);
  const radius = groups[groupIndex]?.radius || 3;
  const staggered = layout === "staggered";
  const result = [];
  for (let dx = -radius; dx <= radius; dx++) {
    for (let dy = -radius; dy <= radius; dy++) {
      const shift = staggered ? (((x + mid + dx) & 1) - ((x + mid) & 1)) / 2 : 0;
      if (staggered && Math.abs(dy + shift) + Math.abs(dx) / 2 > radius) continue;
      const key = keyAt(x + dx, y + dy);
      if (!key) continue;
      const n = Math.abs(key);
      const divisor = factor(n);
      result.push({ key, n, divisor, prime: n > 1 && !divisor, dx, dy, shift });
    }
  }
  return result;
}

function drawPatch() {
  const { ctx, w } = surface(patch);
  const size = (w - 12) / (2 * (groups[groupIndex]?.radius || 3) + 1);
  const staggered = layout === "staggered";
  const pitch = staggered ? Math.sqrt(3) / 2 : 1;
  const diameter = size * (staggered && shape === "square" ? .79 : .93);
  for (const cell of cells) {
    const x = cell.x = w / 2 + cell.dx * size * pitch;
    const y = cell.y = w / 2 + (cell.dy + cell.shift) * size;
    ctx.beginPath();
    if (shape === "square") ctx.rect(x - diameter / 2, y - diameter / 2, diameter, diameter);
    else for (const vertex of outline.corners) ctx.lineTo(x + vertex.x * diameter / 2, y + vertex.y * diameter / 2);
    ctx.closePath();
    ctx.fillStyle = cell.prime ? "#52efd5" : "#1c3049";
    ctx.fill();
    if (cell.key === selected || cell === inspected) {
      ctx.strokeStyle = cell.key === selected ? "#ffc46a" : "#f3f7ff";
      ctx.lineWidth = 2;
      ctx.stroke();
    }
  }
  const { n, divisor, prime } = inspected;
  const check = n === 1 ? "Unit" : prime ? "Prime" : format(divisor) + " × " + format(n / divisor);
  $("readout").textContent = format(n) + " · " + check;
}

function select(key, reveal = false) {
  const marker = markers.get(key);
  selected = key;
  groupIndex = marker?.index ?? -1;
  const group = groups[groupIndex];
  const n = Math.abs(key);
  const keys = copies();
  const place = $("copyList");
  place.replaceChildren();
  $("pattern").textContent = group ? (extreme() ? "Location " : "Pattern ") +
    format(groupIndex + 1) + " of " + format(groups.length) : "Selected region";
  $("steps").hidden = !groups.length;
  $("summary").textContent = !group ? (groups.length ? "This center is outside the current results." : "Select any region to inspect its cells.") :
    extreme() ? group.radius + " complete rings of composites" :
    keys.length === 1 ? "One occurrence in this half" : keys.length + " copies · " +
      format(group.count * keys.length) + " distinct primes";
  if (keys.length > 1) {
    place.textContent = "Copy ";
    keys.forEach((k, i) => {
      const button = document.createElement("button");
      button.textContent = i + 1;
      button.title = "Center " + format(Math.abs(k));
      button.setAttribute("aria-pressed", String(k === key));
      button.onclick = () => select(k, true);
      place.append(button);
    });
  }
  $("mirror").hidden = n === 1 || Boolean(group?.study);
  $("placements").hidden = keys.length === 1;
  $("copies").lastChild.textContent = group ? "Selected pattern" : "Selected region";
  $("center").textContent = format(n);
  $("side").textContent = n === 1 ? "Origin" : layout === "spiral"
    ? (key < 0 ? "Left arm" : "Right arm") : (key < 0 ? "Upper half" : "Lower half");
  cells = neighborhood();
  inspected = cells.find(cell => cell.key === key);
  const count = cells.filter(cell => cell.prime).length;
  $("measure").textContent = count + (count === 1 ? " prime" : " primes") + " in " + cells.length + " cells · Mint marks primes";
  drawPatch();
  const total = data().counts[tileIndex(point(key))];
  $("tile").textContent = format(total) + " primes in this 151 × 151 tile · " +
    (100 * total / (tileSize * tileSize)).toFixed(2) + "%";
  const code = (key < 0 ? "U" : "L") + n;
  $("detail").hidden = !group?.study;
  if (group?.study) $("detail").href = "../milestones/index.html#heptagon-" + group.study + "/" + code;
  $("gridLink").href = $("back").href + "?patch=" + code + "&radius=" + (group?.radius || 3);
  $("gridLink").hidden = n === 1;
  revealCenter = reveal;
  const query = new URLSearchParams({ layout, shape, layer: layer.value, center: code });
  if ($("keep").checked) query.set("keep", "1");
  history.replaceState(null, "", "#" + query);
  redraw();
}

function setOutline() {
  for (const button of shapes) button.setAttribute("aria-pressed", String(button.dataset.shape === shape));
  outline = shape === "square" ? { aspect: 1 } : geometry(shape === "hexagon" ? 6 : 7);
}

function loadLayout(requested) {
  for (const button of layouts) button.setAttribute("aria-pressed", String(button.dataset.layout === layout));
  layer.querySelector('[value=dense]').textContent = layout === "staggered" ? "All dense · 9+ in 37" : "All dense · 10+ in 49";
  groups = records();
  markers = new Map();
  groups.forEach(({ keys }, index) => {
    for (const key of keys) {
      markers.set(key, { ...mapPoint(key), index });
      if (layout !== "staggered") markers.set(-key, { ...mapPoint(-key), index });
    }
  });
  density = makeDensity();
  $("matches").hidden = !markers.size;
  $("matches").querySelector("span").textContent = format(markers.size) + " placements";
  $("method").textContent = layout === "staggered" ?
    "The scan covers 1,073,086,553 complete 37-cell neighborhoods within the two halves. Dense clusters have at least 9 primes. Staggering makes the two halves different, so each was scanned separately." :
    "The scan covers " + format(2 * data().complete) + " complete 7 × 7 neighborhoods within the two arms. Dense clusters have at least 10 primes. Opposite arms are exact rotations. Both appear on the map, with each pattern counted once.";
  fit();
  select(requested || groups[0]?.keys[0] || 1);
}

function step(delta) {
  if (!groups.length) return;
  const index = groupIndex < 0 ? (delta > 0 ? 0 : groups.length - 1) :
    (groupIndex + delta + groups.length) % groups.length;
  const sign = layout !== "staggered" && selected < 0 ? -1 : 1;
  select(sign * groups[index].keys[0], true);
}

for (const button of layouts) button.onclick = () => {
  if (layout === button.dataset.layout) return;
  layout = button.dataset.layout;
  loadLayout($("keep").checked || !groups.length ? selected : null);
};
for (const button of shapes) button.onclick = () => {
  if (shape === button.dataset.shape) return;
  shape = button.dataset.shape;
  setOutline();
  for (const [key, marker] of markers) Object.assign(marker, mapPoint(key));
  select(selected, true);
};
$("keep").onchange = () => select(selected);
layer.onchange = () => loadLayout(layer.value === "density" ? selected : null);
$("prev").onclick = () => step(-1);
$("next").onclick = () => step(1);
$("mirror").onclick = () => select(-selected, true);
$("fit").onclick = fit;
$("minus").onclick = () => magnify(1 / 1.6);
$("plus").onclick = () => magnify(1.6);
number.oninput = () => number.setCustomValidity("");
$("jump").onsubmit = event => {
  event.preventDefault();
  const n = Number(number.value.replace(/[, ]/g, ""));
  if (!Number.isInteger(n) || n < 1 || n > last) {
    number.setCustomValidity("Enter a number from 1 to " + format(last));
    return number.reportValidity();
  }
  const key = markers.has(-n) && !markers.has(n) ? -n : n;
  $("keep").checked = true;
  select(key, true);
  number.value = "";
};

function pick(x, y, radius) {
  // A highlighted badge covers several nearby centers at the full scale.
  // Resolve its visible face first, then the smaller background markers.
  let best = 0, limit = 10 * 10;
  for (const k of copies()) {
    const p = screen(mapPoint(k));
    const d = (p.x - x) ** 2 + (p.y - y) ** 2;
    if (d < limit) {
      best = k;
      limit = d;
    }
  }
  if (best) return best;
  limit = radius * radius;
  for (const [key, marker] of markers) {
    const dx = view.left + marker.u * view.w - x;
    const dy = view.top + marker.v * view.h - y;
    const d = dx * dx + dy * dy;
    if (d < limit) {
      limit = d;
      best = key;
    }
  }
  if (best) return best;
  const v = (y - view.top) / view.h;
  if (v < 0 || v >= 1 || !span(v)) return 0;
  const u = .5 + ((x - view.left) / view.w - .5) / span(v);
  if (u < 0 || u >= 1) return 0;
  return keyAt(Math.floor(u * width) - mid, Math.floor(v * width) - mid);
}

let drag;
const tooltip = $("tooltip");
board.onpointerdown = event => {
  if (event.button !== 0 || !event.isPrimary) return;
  board.setPointerCapture(event.pointerId);
  drag = { x: event.offsetX, y: event.offsetY, panX, panY, moved: false };
  tooltip.hidden = true;
};
board.onpointermove = event => {
  if (!event.isPrimary) return;
  const x = event.offsetX, y = event.offsetY;
  if (drag) {
    const dx = x - drag.x, dy = y - drag.y;
    if (Math.hypot(dx, dy) > 4) drag.moved = true;
    if (drag.moved && zoom > 1) {
      board.classList.add("drag");
      panX = drag.panX + dx;
      panY = drag.panY + dy;
      redraw();
    }
    return;
  }
  if (event.pointerType !== "mouse") return;
  const key = pick(x, y, 8);
  tooltip.hidden = !key;
  if (!key) return;
  const hit = markers.get(key);
  const count = data().counts[tileIndex(point(key))];
  tooltip.textContent = hit ? (extreme() ? "Location " : "Pattern ") + format(hit.index + 1) + " · " + format(Math.abs(key)) :
    format(count) + " primes in 151 × 151";
  tooltip.style.left = Math.min(x + 14, board.clientWidth - tooltip.offsetWidth - 6) + "px";
  tooltip.style.top = (y > 46 ? y - 39 : y + 13) + "px";
};
board.onpointerleave = () => { tooltip.hidden = true; };
board.onpointerup = event => {
  if (!drag || !event.isPrimary) return;
  if (!drag.moved) {
    const key = pick(event.offsetX, event.offsetY, event.pointerType === "touch" ? 13 : 8);
    if (key) select(key);
  }
  drag = null;
  board.classList.remove("drag");
};
board.onlostpointercapture = () => {
  drag = null;
  board.classList.remove("drag");
};
board.addEventListener("wheel", event => {
  event.preventDefault();
  tooltip.hidden = true;
  const delta = event.deltaY * (event.deltaMode === 1 ? 16 : 1);
  magnify(Math.exp(-delta * .0025), event.offsetX, event.offsetY);
}, { passive: false });

function inspect(event) {
  if (event.type === "pointermove" && event.pointerType !== "mouse") return;
  let distance = Infinity, closest;
  for (const cell of cells) {
    const d = (event.offsetX - cell.x) ** 2 + (event.offsetY - cell.y) ** 2;
    if (d < distance) {
      distance = d;
      closest = cell;
    }
  }
  if (closest !== inspected) {
    inspected = closest;
    drawPatch();
  }
}
patch.onpointerdown = patch.onpointermove = inspect;
board.onkeydown = patch.onkeydown = event => {
  if (!["ArrowLeft", "ArrowRight", "ArrowUp", "ArrowDown"].includes(event.key)) return;
  event.preventDefault();
  const dx = Number(event.key === "ArrowRight") - Number(event.key === "ArrowLeft");
  const dy = Number(event.key === "ArrowDown") - Number(event.key === "ArrowUp");
  if (event.target === board) {
    const { x, y } = point(selected);
    const next = keyAt(x + dx, y + dy);
    if (next) select(next, true);
  } else {
    const next = cells.find(c => c.dx === inspected.dx + dx && c.dy === inspected.dy + dy);
    if (next) {
      inspected = next;
      drawPatch();
    }
  }
};

const linked = /^([UL])(\d{1,9})$/.exec(options.get("center"));
const initial = linked && Number(linked[2]);
$("keep").checked = options.get("keep") === "1";
const requested = initial >= 1 && initial <= last ? initial : null;
setOutline();
loadLayout(requested > 1 && linked[1] === "U" ? -requested : requested);
new ResizeObserver(redraw).observe(board);
new ResizeObserver(drawPatch).observe(patch);
