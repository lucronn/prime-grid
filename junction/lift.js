(() => {
  const grid = document.querySelector("#lift-grid");
  const readings = document.querySelectorAll("#lift-readings > div");
  // Verified by prime_thirteen_hull_lift.py. The common slope is P × 2^e.
  // Keep floor(slope / 10^(100000000-70)) and slope modulo 10^24.
  const head = 19557905294721607714413136220326050730373608868847064n;
  const tail = 776872266566359538728960n;
  const smallWheel = 384261327324253070792183691221959345n;
  const layers = new Map();
  let active;

  function proth(n) {
    let base = 3n;
    let residue = 1n;
    for (let power = (n-1n)/2n; power; power >>= 1n) {
      if (power & 1n) residue = residue*base % n;
      base = base*base % n;
    }
    return residue === n-1n;
  }

  function layer(a) {
    if (layers.has(a)) return layers.get(a);
    const sites = [];
    for (let b = 12; b >= 0; b--) {
      for (let x = 0; x < 13; x++) {
        const seed = latticeValue(x, a, b);
        const coefficient = 10n**17n + seed;
        const control = 1n + ((coefficient*smallWheel) << 255n);
        const original = primeRows[b][a][x] === "1";
        const prime = proth(control);
        sites.push({x, a, b, seed, coefficient, control, original, prime});
      }
    }
    layers.set(a, sites);
    return sites;
  }

  function inspect(site, focus = false) {
    if (active) {
      active.button.tabIndex = -1;
      active.button.setAttribute("aria-pressed", "false");
    }
    active = site;
    site.button.tabIndex = 0;
    site.button.setAttribute("aria-pressed", "true");
    if (focus) site.button.focus();
    document.querySelector("#lift-location").textContent =
      "Column " + (site.x+1) + " · B " + site.b + " · Seed " + format(site.seed);
    const index = site.a*169 + site.b*13 + site.x;
    document.querySelector("#lift-sieve").href = "../shared/#sieve-" + index;
    readings.forEach((row, i) => {
      const multiplier = site.coefficient << BigInt(i);
      const prefix = head*multiplier / 10n**46n;
      const suffix = (tail*multiplier + 1n) % 10n**24n;
      const [start, end] = row.querySelectorAll("code");
      start.textContent = prefix + "…";
      end.textContent = "…" + String(suffix).padStart(24, "0");
    });
    document.querySelector("#lift-verdict").textContent =
      site.prime ? "130 digits · Proven prime" : "130 digits · Composite";
    document.querySelector("#lift-control").textContent = site.control;
  }

  function show(x, a, b) {
    const sites = layer(a);
    grid.replaceChildren();
    for (const site of sites) {
      const button = document.createElement("button");
      button.tabIndex = -1;
      if (site.original) button.classList.add("original");
      if (site.prime) button.classList.add("proven");
      button.setAttribute("aria-label", "Column " + (site.x+1) + ", B " + site.b +
        (site.original ? ", original prime" : ", original composite") +
        (site.prime ? ", 130-digit prime" : ", 130-digit composite"));
      button.onclick = () => inspect(site);
      site.button = button;
      grid.append(button);
    }
    document.querySelector("#lift-layer").textContent = "A = " + a + " · " +
      sites.filter(site => site.prime).length + " proven here";
    inspect(sites[(12-b)*13+x]);
  }

  grid.onkeydown = event => {
    const move = {ArrowUp: [0, 1], ArrowDown: [0, -1], ArrowLeft: [-1, 0], ArrowRight: [1, 0]}[event.key];
    if (!move) return;
    event.preventDefault();
    const x = (active.x + move[0] + 13) % 13;
    const b = (active.b + move[1] + 13) % 13;
    inspect(layer(active.a)[(12-b)*13+x], true);
  };
  document.querySelector("#lift-prev").onclick = () => show(active.x, (active.a+13)%14, active.b);
  document.querySelector("#lift-next").onclick = () => show(active.x, (active.a+1)%14, active.b);
  document.querySelector("#lift-corner").onclick = () => show(7, 6, 5);
  document.querySelector("#lift-mid").onclick = () => show(7, 9, 6);
  show(7, 9, 6);
})();
