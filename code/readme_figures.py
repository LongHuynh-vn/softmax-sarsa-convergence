"""Draws the pictures of README.md (Python standard library). They prove nothing.

ring-*.svg:       the simulation of Figure 1. The curves are read from paper/ringthree.tex, which figure.py writes.
threshold-*.svg:  the discount threshold gamma_n against the number n of actions.
Each picture has a light and a dark version. Writes the four files to the current folder.
"""
import math
import pathlib
import re

FONT = "-apple-system,BlinkMacSystemFont,'Segoe UI','Noto Sans',Helvetica,Arial,sans-serif"
THEMES = {
    "light": dict(card="#ffffff", edge="#d1d9e0", ink="#1f2328", soft="#59636e", grid="#e4e8ec",
                  states=("#257de0", "#f47230", "#00b894"), good="#257de0", bad="#dc3c3d", tint=0.10),
    "dark": dict(card="#0d1117", edge="#3d444d", ink="#f0f6fc", soft="#9198a1", grid="#262c36",
                 states=("#338ced", "#e76624", "#00a888"), good="#338ced", bad="#eb6263", tint=0.17),
}


def text(x, y, words, colour, size=15, anchor="start", weight=400):
    return (f'<text x="{x:.1f}" y="{y:.1f}" fill="{colour}" font-size="{size}" font-weight="{weight}" '
            f'text-anchor="{anchor}">{words}</text>')


def line(x1, y1, x2, y2, colour, width=1.0, more=""):
    return f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{colour}" stroke-width="{width}"{more}/>'


def save(name, height, title, style, body, c):
    pathlib.Path(name).write_text("\n".join([
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 820 {height}" width="820" height="{height}" role="img" font-family="{FONT}">',
        f"<title>{title}</title>", f"<style>{style}</style>",
        f'<rect x="0.5" y="0.5" width="819" height="{height - 1}" rx="12" fill="{c["card"]}" stroke="{c["edge"]}"/>',
        *body, "</svg>", ""]), encoding="utf-8")


# ---------------------------------------------------------------- the ring of three states

source = pathlib.Path(__file__).resolve().parent.parent / "paper" / "ringthree.tex"
paths = [[tuple(map(float, point)) for point in re.findall(r"\(([-\d.]+),([-\d.]+)\)", row)]
         for row in source.read_text().splitlines() if row.startswith("\\draw")]

X0, X1, Y0, SCALE = 385, 775, 190, 125                                   # the plot: left, right, zero line, pixels per unit
SECONDS, HOLD = 30, 94                                                   # one loop; the last six per cent show the end


def plot(point):
    return X0 + point[0]*(X1 - X0), Y0 - point[1]*SCALE


def halo(value):
    """Radius of the coloured disc of a state, from its value minus the mean."""
    return 33 + 17*value


def keyframes(name, frames):
    return f"@keyframes {name}{{" + "".join(f"{100*t:.4g}%{{{rule}}}" for t, rule in frames) + "}"


def ring(theme, c):
    style, body = [], []
    move = f"{SECONDS}s linear infinite"
    # without animation the picture shows the end of the run
    style.append(keyframes("show", [(0, "transform:scaleX(0)"), (HOLD/100, "transform:none"), (1, "transform:none")]))
    style.append(f".show{{transform-origin:{X0}px 0;animation:show {move}}}")
    for i, path in enumerate(paths):
        end_x, end_y = plot(path[-1])
        size, place = [], []
        for t, value in path:
            x, y = plot((t, value))
            size.append((t*HOLD/100, f"transform:scale({halo(value)/halo(path[-1][1]):.3f})"))
            place.append((t*HOLD/100, f"transform:translate({x - end_x:.1f}px,{y - end_y:.1f}px)"))
        style += [keyframes(f"h{i}", size + [(1, "transform:none")]), keyframes(f"p{i}", place + [(1, "transform:none")])]
        style.append(f".h{i}{{animation:h{i} {move}}}.p{i}{{animation:p{i} {move}}}")
    style.append("@media (prefers-reduced-motion:reduce){*{animation:none!important}}")

    body.append(text(28, 38, "Three states on a ring", c["ink"], 17, weight=600))
    cx, cy, radius = 175, 215, 100
    body.append(f'<defs><marker id="tip" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="7" markerHeight="7" orient="auto">'
                f'<path d="M1 1L8 5L1 9" fill="none" stroke="{c["soft"]}" stroke-width="1.6"/></marker>'
                f'<clipPath id="run"><rect class="show" x="{X0}" y="50" width="{X1 - X0}" height="280"/></clipPath></defs>')
    for i, path in enumerate(paths):
        angle = math.radians(120*i - 90)
        a, b = angle + math.radians(35), angle + math.radians(84)
        body.append(f'<path d="M{cx + radius*math.cos(a):.1f} {cy + radius*math.sin(a):.1f}A{radius} {radius} 0 0 1 '
                    f'{cx + radius*math.cos(b):.1f} {cy + radius*math.sin(b):.1f}" fill="none" stroke="{c["soft"]}" '
                    f'stroke-width="1.8" marker-end="url(#tip)"/>')
        body.append(f'<g transform="translate({cx + radius*math.cos(angle):.1f} {cy + radius*math.sin(angle):.1f})">'
                    f'<circle class="h{i}" r="{halo(path[-1][1]):.1f}" fill="{c["states"][i]}"/><circle r="16" fill="{c["card"]}"/>'
                    + text(0, 6, i + 1, c["ink"], 17, "middle", 700) + "</g>")
    body += [text(cx, cy - 1, "stay pays 1", c["soft"], 14, "middle"), text(cx, cy + 19, "move pays 0", c["soft"], 14, "middle")]

    body.append(text(X0 - 40, 38, "Value of each state, minus the mean", c["ink"], 17, weight=600))
    for value, label in ((0.5, "+0.5"), (0, "0"), (-0.5, "−0.5")):
        y = Y0 - SCALE*value
        body += [line(X0, y, X1, y, c["grid"], 1.5 if value == 0 else 1), text(X0 - 9, y + 5, label, c["soft"], 14, "end")]
    for t, label in ((0, "0"), (0.5, "50,000"), (1, "100,000")):
        body.append(text(X0 + t*(X1 - X0), 332, label, c["soft"], 14, "middle"))
    body.append(text(X0 + 0.25*(X1 - X0), 332, "time k", c["soft"], 14, "middle"))
    body.append('<g clip-path="url(#run)">')
    for i, path in enumerate(paths):
        points = " ".join("%.1f,%.1f" % plot(point) for point in path)
        body.append(f'<polyline points="{points}" fill="none" stroke="{c["states"][i]}" stroke-width="2" stroke-linejoin="round"/>')
    body.append("</g>")
    for i, path in enumerate(paths):
        x, y = plot(path[-1])
        body.append(f'<g class="p{i}"><circle cx="{x:.1f}" cy="{y:.1f}" r="9.5" fill="{c["card"]}" stroke="{c["states"][i]}" stroke-width="3"/>'
                    + text(x, y + 4.5, i + 1, c["ink"], 12, "middle", 700) + "</g>")
    body.append(text(28, 366, "Simulation with γ = 0.9 and β = 2.4. A large disc means a value above the mean.", c["soft"], 14))
    save(f"ring-{theme}.svg", 386, "SARSA on a ring of three states: the high value wanders around the ring", "".join(style), body, c)


# ---------------------------------------------------------------- the threshold

def gamma_n(n):
    """The solution of (n - 1)(1 + g)/(1 - g) = exp(2/g), by bisection."""
    low, high = 0.05, 0.999999
    for _ in range(60):
        g = (low + high)/2
        low, high = (g, high) if math.log((n - 1)*(1 + g)/(1 - g)) < 2/g else (low, g)
    return low


def threshold(theme, c):
    left, right, top, bottom = 70, 792, 64, 324
    first, last = 1.65, 130

    def at(n, g):
        return left + (right - left)*math.log(n/first)/math.log(last/first), bottom - (bottom - top)*g

    curve = [at(n, gamma_n(n)) for n in (2*(last/2)**(j/120) for j in range(121))]
    curve = [(left, curve[0][1])] + curve                                # there is no n below 2
    path = "L".join(f"{x:.1f} {y:.1f}" for x, y in curve)
    body = [text(28, 38, "How large may the discount γ be?", c["ink"], 17, weight=600),
            f'<path d="M{path}L{right} {top}L{left} {top}Z" fill="{c["bad"]}" fill-opacity="{c["tint"]}"/>',
            f'<path d="M{path}L{right} {bottom}L{left} {bottom}Z" fill="{c["good"]}" fill-opacity="{c["tint"]}"/>']
    for g in (0, 0.25, 0.5, 0.75, 1):
        y = at(2, g)[1]
        body.append(text(left - 10, y + 5, f"{g:g}", c["soft"], 14, "end"))
    body.append(f'<path d="M{path}" fill="none" stroke="{c["ink"]}" stroke-width="2.5"/>')
    for n in (2, 3, 5, 10, 100):
        x, y = at(n, gamma_n(n))
        body.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="{c["ink"]}" stroke="{c["card"]}" stroke-width="2"/>')
        body.append(text(x, y + 23, f"{math.floor(1e4*gamma_n(n))/1e4:.4f}", c["ink"], 14, "middle", 600))
        body.append(text(x, bottom + 21, n, c["soft"], 14, "middle"))
    body.append(text(at(32, 0)[0], bottom + 21, "number n of actions in a state", c["soft"], 14, "middle"))
    x, y = at(2, 0.9)
    body.append(f'<path d="M{x - 5:.1f} {y - 5:.1f}l10 10m0 -10l-10 10" stroke="{c["bad"]}" stroke-width="3" stroke-linecap="round"/>')
    body.append(text(x + 14, y + 5, "the ring above", c["ink"], 14))
    x = at(32, 0)[0]
    body += [text(x, 112, "In some problem SARSA never converges", c["ink"], 16, "middle", 600),
             text(x, 133, "at some temperature, from any start", c["soft"], 14, "middle"),
             text(x - 40, 268, "SARSA converges in every problem", c["ink"], 16, "middle", 600),
             text(x - 40, 289, "at every temperature, from every start", c["soft"], 14, "middle")]
    save(f"threshold-{theme}.svg", 362, "The discount threshold against the number of actions", "", body, c)


for theme, colours in THEMES.items():
    ring(theme, colours)
    threshold(theme, colours)
