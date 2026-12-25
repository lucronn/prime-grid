// Coordinates use zero-based original columns and whole steps along A and B.
(() => {
  const plot = document.querySelector("#projection");
  const canvas = plot.querySelector("canvas");
  const cloud = document.querySelector("#show-cloud");
  const colors = ["#5fe6ca", "#90baff", "#d9a5ff"];
  const corners = [];
  let selected = 0;

  // A parallel projection keeps equal steps the same length on each edge.
  function project(x, a, b) {
    return [.055 + .66*x/12 + .23*b/12, .82 + .116*x/12 - .62*a/13 - .158*b/12];
  }

  // The largest pair is above Number.MAX_SAFE_INTEGER. Convert before adding.
  function value(x, a, b) {
    return BigInt(lines[0].start) + BigInt(x)*BigInt(lines[0].step)
      + BigInt(a)*BigInt(lines[1].step) + BigInt(b)*BigInt(lines[2].step);
  }

  // Three bits choose the low or high endpoint on each axis. Complementing
  // all three gives the opposite corner, and changing one gives an edge.
  for (let index = 0; index < 8; index++) {
    const x = index & 1 ? 8 : 2;
    const a = index & 2 ? 12 : 0;
    const b = index & 4 ? 11 : 0;
    const [left, top] = project(x, a, b);
    const number = value(x, a, b);
    const coords = "Column " + (x + 1) + " · " + a + " A steps · " + b + " B steps";
    const button = document.createElement("button");
    button.style.left = left * 100 + "%";
    button.style.top = top * 100 + "%";
    button.setAttribute("aria-label", coords + ", prime " + format(number));
    button.addEventListener("click", () => selectCorner(index));
    plot.append(button);
    corners.push({left, top, number, coords, button});
  }

  function draw() {
    const width = plot.clientWidth;
    const height = plot.clientHeight;
    const scale = window.devicePixelRatio;
    canvas.width = Math.round(width * scale);
    canvas.height = Math.round(height * scale);
    const ctx = canvas.getContext("2d");
    ctx.scale(scale, scale);
    if (cloud.checked) {
      ctx.fillStyle = "#819bbb99";
      const radius = Math.max(1.1, width / 310);
      primeRows.forEach((layers, b) => layers.forEach((row, a) => {
        for (let x = 0; x < row.length; x++) {
          if (row[x] !== "1") continue;
          const [left, top] = project(x, a, b);
          ctx.beginPath();
          ctx.arc(left*width, top*height, radius, 0, 2*Math.PI);
          ctx.fill();
        }
      }));
    }

    function connect(start, end, color) {
      ctx.strokeStyle = color;
      ctx.beginPath();
      ctx.moveTo(start.left * width, start.top * height);
      ctx.lineTo(end.left * width, end.top * height);
      ctx.stroke();
    }
    ctx.lineWidth = 2.5;
    corners.forEach((corner, index) => {
      colors.forEach((color, axis) => {
        const next = index | (1 << axis);
        if (next !== index) connect(corner, corners[next], color);
      });
    });
    ctx.setLineDash([6, 5]);
    ctx.lineWidth = 2;
    connect(corners[selected], corners[7-selected], "#ffca73");
  }

  function selectCorner(index) {
    selected = index;
    const first = corners[index];
    const opposite = corners[7-index];
    corners.forEach(({button}, i) => {
      button.setAttribute("aria-pressed", i === index);
      button.classList.toggle("opposite", i === 7-index);
    });
    document.querySelector("#pair-label").textContent = "Diagonal " + (1 + Math.min(index, 7-index)) + " of 4";
    document.querySelector("#near-coords").textContent = first.coords;
    document.querySelector("#near-value").textContent = format(first.number);
    document.querySelector("#far-coords").textContent = opposite.coords;
    document.querySelector("#far-value").textContent = format(opposite.number);
    document.querySelector("#corner-sum").textContent = format(first.number + opposite.number);
    draw();
  }

  function cycle(delta) {
    selectCorner((Math.min(selected, 7-selected) + 4 + delta) % 4);
  }
  document.querySelector("#back-pair").onclick = () => cycle(-1);
  document.querySelector("#next-pair").onclick = () => cycle(1);
  cloud.onchange = draw;
  new ResizeObserver(draw).observe(plot);
  selectCorner(0);
})();
