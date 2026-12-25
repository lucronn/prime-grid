(() => {
  const canvas = document.querySelector("#hull-plot");
  const ctx = canvas.getContext("2d");
  const slider = document.querySelector("#hull-slider");
  const controls = document.querySelectorAll("#hull-presets button");
  const mint = "#5fe6ca";
  const gold = "#ffca73";
  const lilac = "#d9a5ff";
  const coral = "#ff9393";

  // In the straightened volume-two box the corners are (±1, ±1, ±1).
  // Apply the original edge basis to read the exact grid indices.
  function site(u, v, w) {
    const {center, edges} = primeSolids[0];
    const grid = center.map((c, i) => c + (u*edges[0][i] + v*edges[1][i] + w*edges[2][i])/2);
    return {u, v, w, grid, value: latticeValue(...grid)};
  }

  const center = site(0, 0, 0);
  const box = [center];
  for (const u of [-1, 1]) {
    for (const v of [-1, 1]) {
      for (const w of [-1, 1]) box.push(site(u, v, w));
    }
  }
  const low = site(0, 2, -2);
  const high = site(0, -2, 2);
  const fourth = site(2, 2, -2);
  const first = site(3, 3, -3);
  const second = site(1, -3, 3);
  const middle = site(2, 0, 0);
  const options = [low, high, fourth, site(0, 2, 0), site(2, 2, 0), first, second];
  // Each tip forces one extra midpoint. Together they force a composite.
  const shapes = [];
  for (let mask = 0; mask < 2**options.length; mask++) {
    const extra = options.filter((_, i) => mask & (1 << i));
    if (extra.includes(first) && !extra.includes(fourth)) continue;
    if (extra.includes(second) && !extra.includes(high)) continue;
    if (extra.includes(first) && extra.includes(second)) continue;
    shapes.push(box.concat(extra));
  }
  shapes.sort((a, b) => a.length - b.length);
  const presets = {
    box: 0,
    mirror: shapes.findIndex(s => s.length === 11 && s.includes(low) && s.includes(high)),
    first: shapes.findIndex(s => s.length === 15 && s.includes(first)),
    second: shapes.findIndex(s => s.length === 15 && s.includes(second)),
    merge: shapes.length
  };
  shapes.push(box.concat(options, middle));
  slider.max = shapes.length;

  // A supporting plane through three sites has all sites on one side.
  // Identify coplanar faces by their full set of site indices.
  function facesOf(points) {
    const planes = new Map();
    const incidence = points.map(() => 0);
    for (let i = 0; i < points.length; i++) {
      const p = points[i];
      for (let j = i+1; j < points.length; j++) {
        const q = points[j];
        for (let k = j+1; k < points.length; k++) {
          const r = points[k];
          const a = (q.v-p.v)*(r.w-p.w) - (q.w-p.w)*(r.v-p.v);
          const b = (q.w-p.w)*(r.u-p.u) - (q.u-p.u)*(r.w-p.w);
          const c = (q.u-p.u)*(r.v-p.v) - (q.v-p.v)*(r.u-p.u);
          if (!a && !b && !c) continue;
          const sides = points.map(t => a*(t.u-p.u) + b*(t.v-p.v) + c*(t.w-p.w));
          if (Math.min(...sides) < 0 && Math.max(...sides) > 0) continue;
          const ids = sides.flatMap((s, index) => s === 0 ? [index] : []);
          planes.set(ids.join(), ids);
        }
      }
    }
    for (const ids of planes.values()) {
      for (const index of ids) incidence[index]++;
    }
    // Points on a face or along an edge stay visible as dots.
    return Array.from(planes.values(), ids =>
      ids.filter(index => incidence[index] >= 3).map(index => points[index]));
  }

  let points, faces, selected, yaw, pitch;
  function draw() {
    const width = canvas.clientWidth;
    const height = canvas.clientHeight;
    const ratio = devicePixelRatio;
    canvas.width = Math.round(width*ratio);
    canvas.height = Math.round(height*ratio);
    ctx.scale(ratio, ratio);
    for (const p of points) {
      const depth = p.w*Math.cos(yaw) - p.u*Math.sin(yaw);
      p.x = p.u*Math.cos(yaw) + p.w*Math.sin(yaw);
      p.y = depth*Math.sin(pitch) - p.v*Math.cos(pitch);
    }
    const xs = points.map(p => p.x);
    const ys = points.map(p => p.y);
    const spanX = Math.max(...xs) - Math.min(...xs);
    const spanY = Math.max(...ys) - Math.min(...ys);
    const scale = Math.min((width-46)/spanX, (height-46)/spanY);
    for (const p of points) {
      p.x = width/2 + (p.x - Math.min(...xs) - spanX/2)*scale;
      p.y = height/2 + (p.y - Math.min(...ys) - spanY/2)*scale;
    }
    for (const face of faces) {
      const x = face.reduce((sum, p) => sum+p.x, 0)/face.length;
      const y = face.reduce((sum, p) => sum+p.y, 0)/face.length;
      const angle = p => Math.atan2(p.y-y, p.x-x);
      const outline = face.slice().sort((p, q) => angle(p)-angle(q));
      ctx.beginPath();
      for (const p of outline) ctx.lineTo(p.x, p.y);
      ctx.closePath();
      ctx.fillStyle = face.includes(first) || face.includes(second) ? "#bd8cff15" : "#60c6f512";
      ctx.fill();
      ctx.lineWidth = 1.35;
      ctx.strokeStyle = "#81b6eb80";
      ctx.stroke();
    }
    const merged = points.includes(middle);
    const diagonal = points.includes(first) && !merged;
    let segment;
    if (merged) segment = [first, second];
    if (diagonal) segment = [first, box.find(p => p.u === -1 && p.v === -1 && p.w === 1)];
    if (points === shapes[presets.mirror]) segment = [low, high];
    if (segment) {
      const [start, end] = segment;
      ctx.beginPath();
      ctx.moveTo(start.x, start.y);
      ctx.lineTo(end.x, end.y);
      ctx.strokeStyle = merged ? coral : gold;
      ctx.lineWidth = 2.5;
      ctx.stroke();
    }
    for (const p of points) {
      const tip = p === first || p === second;
      const size = tip || p === middle ? 10 : 6;
      const color = tip ? lilac : p === middle ? coral : p === center ? gold : mint;
      ctx.beginPath();
      ctx.arc(p.x, p.y, size, 0, Math.PI*2);
      ctx.fillStyle = color;
      ctx.fill();
      ctx.lineWidth = 2;
      ctx.strokeStyle = "#080f1b";
      ctx.stroke();
      if (tip || p === middle) {
        ctx.fillStyle = "#080f1b";
        ctx.textAlign = "center";
        ctx.textBaseline = "middle";
        ctx.font = "bold 14px system-ui";
        ctx.fillText(p === middle ? "×" : p === first ? "1" : "2", p.x, p.y);
      }
    }
    ctx.beginPath();
    ctx.arc(selected.x, selected.y, 15, 0, Math.PI*2);
    ctx.lineWidth = 1.5;
    ctx.strokeStyle = "white";
    ctx.stroke();
  }

  function inspect(p) {
    selected = p;
    const [x, a, b] = p.grid;
    let label = "Prime";
    if (p === middle) label = "Composite midpoint";
    if (p === center) label = "Box center";
    if (p === first || p === second) label = p === first ? "Prime at tip 1" : "Prime at tip 2";
    document.querySelector("#hull-point").textContent = label;
    const number = document.querySelector("#hull-number");
    number.textContent = format(p.value);
    number.style.color = p === middle ? coral : mint;
    document.querySelector("#hull-detail").textContent = p === middle
      ? "73 × " + format(p.value/73n) : "Column " + (x+1) + " · A " + a + " · B " + b;
    draw();
  }

  function show(index) {
    index = (index + shapes.length) % shapes.length;
    slider.value = index + 1;
    points = shapes[index];
    faces = facesOf(points);
    for (const button of controls) {
      button.setAttribute("aria-pressed", presets[button.dataset.hull] === index);
    }
    const merged = index === presets.merge;
    document.querySelector("#hull-position").textContent = merged ? "Both tips" : "Shape " + (index+1) + " of 64";
    document.querySelector("#hull-score").textContent = merged
      ? "16 primes, 1 composite" : points.length + " of " + points.length + " prime";
    let note = "All grid points on the surface and inside this shape are prime.";
    if (index === presets.box) note = "The eight corners and the gold center form the starting box.";
    if (index === presets.mirror) note = "Add pair 3 to the box. This is the grid’s largest convex 3D shape with only primes and a prime center of symmetry.";
    if (points.includes(first)) note = "Tip 1 completes the five-prime diagonal. Each step adds 445,167,407,564,880.";
    if (index === presets.second) note = "Tip 2 takes the same 14 primes in a different direction. The fifth prime on the diagonal falls outside.";
    if (merged) note = "The line joining the two tips passes through one more grid point. Exactly halfway along, the prime pattern breaks.";
    document.querySelector("#hull-description").textContent = note;
    inspect(index === presets.box ? center : points.at(-1));
  }

  function reset() {
    yaw = 1.48;
    pitch = -.48;
  }
  let drag;
  canvas.onpointerdown = event => {
    if (!event.isPrimary || event.button !== 0) return;
    canvas.setPointerCapture(event.pointerId);
    drag = {x: event.clientX, y: event.clientY, yaw, pitch, moved: false};
  };
  canvas.onpointermove = event => {
    if (!drag || !event.isPrimary) return;
    const dx = event.clientX - drag.x;
    const dy = event.clientY - drag.y;
    if (!drag.moved && Math.hypot(dx, dy) < 5) return;
    drag.moved = true;
    yaw = drag.yaw + dx*Math.PI/canvas.clientWidth;
    pitch = drag.pitch + dy*Math.PI/canvas.clientHeight;
    draw();
  };
  canvas.onpointerup = event => {
    if (!drag || !event.isPrimary) return;
    if (!drag.moved) {
      const {left, top} = canvas.getBoundingClientRect();
      const distance = p => Math.hypot(p.x+left-event.clientX, p.y+top-event.clientY);
      const closest = points.reduce((a, b) => distance(a) < distance(b) ? a : b);
      if (distance(closest) <= 18) inspect(closest);
    }
    drag = null;
  };
  canvas.onlostpointercapture = () => { drag = null; };
  canvas.onkeydown = event => {
    const step = {ArrowLeft: -1, ArrowRight: 1}[event.key];
    if (!step) return;
    event.preventDefault();
    inspect(points[(points.indexOf(selected) + points.length + step) % points.length]);
  };
  for (const button of controls) button.onclick = () => show(presets[button.dataset.hull]);
  slider.oninput = () => show(slider.valueAsNumber-1);
  document.querySelector("#hull-prev").onclick = () => show(slider.valueAsNumber-2);
  document.querySelector("#hull-next").onclick = () => show(slider.valueAsNumber);
  document.querySelector("#hull-reset").onclick = () => { reset(); draw(); };
  document.querySelector("#hull-turn").onclick = () => { yaw += Math.PI/6; draw(); };
  reset();
  show(presets.merge);
  new ResizeObserver(draw).observe(canvas);
})();
