import { render, type JSX } from "preact"
import { useEffect, useState } from "preact/hooks"
import Squares from "./prime-squares.canvas.tsx"
import Lines from "./prime-thirteen.canvas.tsx"
import Mersenne from "./mersenne-prize-strategy-review.canvas.tsx"

const views = [
  { id: "squares", title: "Squares", file: "prime-squares.canvas.tsx", View: Squares },
  { id: "lines", title: "Lines", file: "prime-thirteen.canvas.tsx", View: Lines },
  { id: "mersenne", title: "Mersenne", file: "mersenne-prize-strategy-review.canvas.tsx", View: Mersenne },
]

function currentView() {
  return views.find(view => "#" + view.id === location.hash) ?? views[0]
}

function navigate(event: JSX.TargetedKeyboardEvent<HTMLAnchorElement>, index: number) {
  const last = views.length - 1
  const targets: Record<string, number> = {
    ArrowLeft: index === 0 ? last : index - 1,
    ArrowRight: index === last ? 0 : index + 1,
    Home: 0,
    End: last,
    " ": index,
  }
  const target = views[targets[event.key]]
  if (!target) return
  event.preventDefault()
  const tab = document.getElementById("tab-" + target.id)!
  tab.focus()
  tab.click()
}

function App() {
  const [active, setActive] = useState(currentView)
  useEffect(() => {
    const onChange = () => setActive(currentView())
    window.addEventListener("hashchange", onChange)
    return () => window.removeEventListener("hashchange", onChange)
  }, [])
  useEffect(() => {
    document.title = active.title + " · Prime Grid"
  }, [active])

  return <>
    <header>
      <nav aria-label="Prime Grid">
        <a class="brand" href="../">
          <span class="mark" aria-hidden="true">
            {Array.from({ length: 16 }, (_, i) => <i key={i} />)}
          </span>
          Prime Grid
        </a>
        <div role="tablist" aria-label="Patterns and search">
          {views.map(({ id, title }, index) =>
            <a key={id} id={"tab-" + id} href={"#" + id} role="tab"
              aria-selected={active.id === id} aria-controls={"panel-" + id}
              tabIndex={active.id === id ? 0 : -1}
              onKeyDown={event => navigate(event, index)}>
              {title}
            </a>
          )}
        </div>
        <div class="links">
          <a href={"../milestones/index.html" + (active.id === "lines" ? "#thirteen-primes" : "")}>Milestones</a>
          <a class="source" href={"https://github.com/lucronn/prime-grid/blob/main/patterns/" + active.file}>
            TSX source <span aria-hidden="true">↗</span>
          </a>
        </div>
      </nav>
    </header>
    <main>
      {views.map(({ id, View }) =>
        <section key={id} id={"panel-" + id} role="tabpanel" tabIndex={0}
          aria-labelledby={"tab-" + id} hidden={active.id !== id}>
          {id === "mersenne" && <p class="archive">Historical snapshot · December 2026</p>}
          {id === active.id && <View />}
        </section>
      )}
    </main>
  </>
}

render(<App />, document.getElementById("app")!)
