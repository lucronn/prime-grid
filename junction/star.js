{
  const center = latticeValue(6, 6, 6);
  const pairs = [];
  // Reflect the 13³ cube about (6,6,6). The last A layer has no opposite.
  for (let b = 0; b <= 12; b++) {
    for (let a = 0; a <= 12; a++) {
      for (let x = 0; x <= 12; x++) {
        if (primeRows[b][a][x] !== "1" || primeRows[12-b][12-a][12-x] !== "1") continue;
        const lower = latticeValue(x, a, b);
        if (lower >= center) continue;
        const upper = latticeValue(12-x, 12-a, 12-b);
        pairs.push({lower, upper, offset: [x-6, a-6, b-6]});
      }
    }
  }
  pairs.sort((p, q) => p.lower > q.lower ? -1 : 1);

  const canvas = document.querySelector("#rays");
  const pen = canvas.getContext("2d");
  const slider = document.querySelector("#ray-slider");
  slider.max = pairs.length;
  let current = 0;
  let yaw, pitch, projected;

  function draw() {
    const w = canvas.clientWidth;
    const h = canvas.clientHeight;
    const ratio = devicePixelRatio;
    canvas.width = Math.round(w * ratio);
    canvas.height = Math.round(h * ratio);
    pen.setTransform(ratio, 0, 0, ratio, w*ratio/2, h*ratio/2);

    // Orthographic projection preserves both the midpoint and the equal gaps.
    const offsets = pairs.map(({offset: [x, a, b]}) => {
      const along = b*Math.cos(yaw) - x*Math.sin(yaw);
      return [x*Math.cos(yaw) + b*Math.sin(yaw), along*Math.sin(pitch) - a*Math.cos(pitch)];
    });
    const extent = axis => Math.max(...offsets.map(point => Math.abs(point[axis])));
    const scale = Math.min((w/2-16)/extent(0), (h/2-16)/extent(1));
    projected = offsets.map(([x, y]) => [x*scale, y*scale]);

    function dot(x, y, radius, color) {
      pen.beginPath();
      pen.arc(x, y, radius, 0, Math.PI*2);
      pen.fillStyle = color;
      pen.fill();
    }

    function ray([x, y], selected) {
      pen.lineWidth = selected ? 2.4 : 1.2;
      pen.strokeStyle = selected ? "#ffca73" : "#769bd483";
      pen.beginPath();
      pen.moveTo(x, y);
      pen.lineTo(-x, -y);
      pen.stroke();
    }

    projected.forEach(point => ray(point, false));
    const radius = Math.min(4.3, w/90);
    for (const [x, y] of projected) {
      dot(x, y, radius, "#5fe6ca");
      dot(-x, -y, radius, "#d9a5ff");
    }
    ray(projected[current], true);
    const [x, y] = projected[current];
    for (const [u, v, color] of [[x, y, "#5fe6ca"], [-x, -y, "#d9a5ff"], [0, 0, "#ffca73"]]) {
      dot(u, v, 13, color + "36");
      dot(u, v, 9, "#080f1b");
      dot(u, v, 6.5, color);
    }
  }

  function selectPair(index) {
    current = (index + pairs.length) % pairs.length;
    slider.value = current + 1;
    const {lower, upper} = pairs[current];
    document.querySelector("#ray-number").textContent = "Pair " + slider.value + " of " + pairs.length;
    document.querySelector("#small-prime").textContent = format(lower);
    document.querySelector("#middle-prime").textContent = format(center);
    document.querySelector("#large-prime").textContent = format(upper);
    document.querySelector("#ray-sum").textContent = format(lower + upper);
    for (const label of document.querySelectorAll("#ray-data .gap")) {
      label.textContent = "+ " + format(center - lower);
    }
    draw();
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
    yaw = drag.yaw + dx * Math.PI / canvas.clientWidth;
    pitch = drag.pitch + dy * Math.PI / canvas.clientHeight;
    draw();
  };
  canvas.onpointerup = event => {
    if (!drag || !event.isPrimary) return;
    if (!drag.moved) {
      const rect = canvas.getBoundingClientRect();
      const x = event.clientX - rect.left - rect.width/2;
      const y = event.clientY - rect.top - rect.height/2;
      const distances = projected.map(([u, v]) => Math.min(Math.hypot(u-x, v-y), Math.hypot(u+x, v+y)));
      const nearest = Math.min(...distances);
      if (nearest <= 18) selectPair(distances.indexOf(nearest));
    }
    drag = null;
  };
  canvas.onlostpointercapture = () => { drag = null; };

  function resetView() {
    yaw = -.6;
    pitch = .25;
    draw();
  }
  document.querySelector("#reset-star").onclick = resetView;
  document.querySelector("#turn-star").onclick = () => {
    yaw += Math.PI/6;
    draw();
  };
  document.querySelector("#previous-ray").onclick = () => selectPair(current-1);
  document.querySelector("#next-ray").onclick = () => selectPair(current+1);
  slider.oninput = () => selectPair(slider.valueAsNumber-1);
  resetView();
  selectPair(0);
  new ResizeObserver(draw).observe(canvas);
}

{
  const grid = document.querySelector("#five-grid");
  const terms = document.querySelector("#five-terms");
  const points = [];
  const a = 6;
  for (let b = 12; b >= 0; b--) {
    for (let x = 0; x <= 12; x++) {
      const mark = document.createElement("span");
      if (primeRows[b][a][x] === "1") mark.className = "prime";
      if (b+x === 12 && b >= 4 && b <= 10) {
        points[b-4] = mark;
        mark.classList.add("term");
        if (b === 6) mark.classList.add("center");
      }
      grid.append(mark);
    }
  }

  points.forEach((mark, i) => {
    const b = i + 4;
    const x = 12 - b;
    const value = latticeValue(x, a, b);
    const prime = mark.classList.contains("prime");
    const label = prime ? "Prime " + i : "Stop";
    const button = document.createElement("button");
    button.className = mark.className;
    const name = document.createElement("span");
    name.textContent = label;
    button.append(name, format(value));
    const inspect = () => {
      points.forEach(point => point.classList.toggle("active", point === mark));
      for (const item of terms.children) item.setAttribute("aria-pressed", item === button);
      const position = "Column " + (x+1) + " · " + b + " B steps";
      const factor = i === 0 ? 529n : 97n;
      const detail = prime ? (b === 6 ? "Center of the 35 pairs" : "Prime " + i + " of 5")
        : format(factor) + " × " + format(value / factor);
      document.querySelector("#five-reading").textContent = position + " · " + detail;
    };
    button.onclick = inspect;
    mark.onclick = inspect;
    terms.append(button);
  });
  terms.children[2].click();
}
