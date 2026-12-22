import type { ComponentChildren, JSX } from "preact"
export { useMemo, useState } from "preact/hooks"

// The browser and the editor share the TSX. These are its browser controls.
const theme = {
  bg: { editor: "var(--bg)" },
  text: { primary: "var(--ink)", secondary: "var(--muted)", link: "var(--mint)" },
  fill: { primary: "var(--open)", quaternary: "var(--blocked)" },
  stroke: { primary: "var(--guide)", tertiary: "var(--line)" },
  chart: { palette: {
    green: "var(--mint)", blue: "var(--blue)", purple: "var(--purple)", deepOrange: "var(--gold)",
  } },
}

export function useHostTheme() {
  return theme
}

type Content = { children: ComponentChildren }
type Layout = Content & { gap?: number, style?: JSX.CSSProperties }

export function Stack({ children, gap, style }: Layout) {
  return <div class="stack" style={{ gap, ...style }}>{children}</div>
}

export function Row({ children, gap, wrap, align = "center", style }: Layout & {
  wrap?: boolean, align?: JSX.CSSProperties["alignItems"],
}) {
  return <div class="row" style={{ gap, alignItems: align, flexWrap: wrap ? "wrap" : "nowrap", ...style }}>
    {children}
  </div>
}

export function H1({ children }: Content) {
  return <h1>{children}</h1>
}

export function H2({ children }: Content) {
  return <h2>{children}</h2>
}

export function Divider() {
  return <hr />
}

export function Text({ children, tone, size, weight }: Content & {
  tone?: string, size?: string, weight?: string,
}) {
  return <span data-tone={tone} data-size={size} data-weight={weight}>{children}</span>
}

export function Button({ variant, ...props }: JSX.ButtonHTMLAttributes<HTMLButtonElement> & { variant?: string }) {
  return <button type="button" class="button" data-variant={variant} {...props} />
}

type SelectProps = {
  value: string
  options: { value: string, label: string }[]
  onChange: (value: string) => void
  "aria-label"?: string
  style?: JSX.CSSProperties
}

export function Select({ value, options, onChange, style, "aria-label": label }: SelectProps) {
  const selected = options.find(option => option.value === value)
  return <select value={value} style={style} aria-label={label ?? selected?.label}
    onChange={event => onChange(event.currentTarget.value)}>
    {options.map(option => <option key={option.value} value={option.value}>{option.label}</option>)}
  </select>
}
