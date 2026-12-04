"""HTML report of a WHISCY prediction, with a Mol* view (MolViewSpec)."""

# The report refers to the files by relative names, so the directory can be
# served as is, e.g. with `python -m http.server -d <directory>`.

import json
import math
import os
import warnings
from html import escape
from string import Template

with warnings.catch_warnings():
    # molviewspec 1.8 passes a deprecated keyword to pydantic's Field.
    warnings.filterwarnings("ignore", "Using extra keyword arguments on `Field`")
    from molviewspec import (
        MVSJ,
        ComponentExpression,
        GlobalMetadata,
        States,
        create_builder,
    )

MOLSTAR_VERSION = "5.13.1"
# Ends of the score scale, light enough for black text on them.
BLUE, RED = (67, 147, 195), (214, 96, 77)

TEMPLATE = Template("""\
<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>WHISCY Report</title>
<script src="https://cdn.jsdelivr.net/npm/molstar@${molstar}/build/mvs-stories/mvs-stories.js"></script>
<link rel="stylesheet" type="text/css"
  href="https://cdn.jsdelivr.net/npm/molstar@${molstar}/build/mvs-stories/mvs-stories.css">
<style>
  body { margin: 0; font-family: sans-serif; }
  header, section { padding: 0 1rem; }
  .container { display: flex; height: 600px; }
  #viewer { flex: 2 1 0; min-width: 0; position: relative; }
  #controls { flex: 1 1 0; min-width: 300px; padding: 1rem;
              border-left: 1px solid #ccc; background: #f6f5f3; }
  table { border-collapse: collapse; margin: 0.5rem 0 1rem; }
  th, td { border: 1px solid #a0a0a0; padding: 4px 8px; text-align: right; }
  td.active { font-weight: bold; }
  pre { white-space: pre-wrap; }
  table.sortable th { cursor: pointer; }
  table.sortable th[data-dir=asc]::after { content: " ▲"; }
  table.sortable th[data-dir=desc]::after { content: " ▼"; }
  #file-hint { background: #fff3cd; padding: 0.5rem; }
  #cutoff-box { margin: 0.5rem 0; }
  #cutoff { vertical-align: middle; width: 16rem; max-width: 60%; }
  svg { max-width: 100%; height: auto; border: 1px solid #ddd; }
  svg .hit:hover { fill: rgba(0, 0, 0, 0.05); }
  svg circle.mark.on { stroke: ${red}; stroke-width: 2; }
  @media (max-width: 900px) {
    .container { flex-direction: column; height: auto; }
    #viewer { height: 50vh; }
    #controls { border-left: none; border-top: 1px solid #ccc; }
  }
</style>
</head>
<body>
<header>
<h2>WHISCY Report</h2>
<details><summary>Options</summary><ul>${options}</ul></details>
<p>Download: ${downloads}</p>
<p id="cutoff-box"><label for="cutoff">Score cutoff: </label>
<input type="range" id="cutoff" min="${cut_min}" max="${cut_max}" step="0.01"
  value="${cutoff}"> <b id="cut">${cutoff}</b><br>
<small>The cutoff selection, plot, table and viewer follow the slider; the
files to download are for a cutoff of ${cutoff}.</small></p>
<p id="file-hint" hidden>The browser does not let a page opened from disk load
the files of the viewer. Serve this directory with
<code>python -m http.server -d &lt;directory&gt;</code> and open
<a href="http://localhost:8000/report.html">http://localhost:8000/report.html</a>.</p>
</header>
<div class="container">
  <div id="viewer"><mvs-stories-viewer /></div>
  <div id="controls"><mvs-stories-snapshot-markdown /></div>
</div>
<section>
<h3>HADDOCK restraints</h3>
<p>Two selections of active residues: those with a WHISCY score above the
cutoff, and the best-scored residues. The passive residues are the surface
residues next to an active residue. The viewer above shows each selection
on the structure (click <b>Next</b>).</p>
${restraints}<h3>WHISCY scores along the sequence</h3>
<p>Residues with a score above the cutoff (dashed line) are ringed. Hover
over a residue for its score.</p>
${plot}<p>You should not trust WHISCY predictions blindly, but always try to relate
them to information that you already have. WHISCY works very well for proteins
with a single conserved protein binding site. It should not be used for
non-conserved interactions, such as antibody-antigens. If you know that your
protein has multiple binding sites, you should verify if a predicted site
could be the one you are interested in.</p>
<h3>WHISCY scores</h3>
<p><i>Click a column header to sort the table by that column; click again to
reverse the order.</i></p>
${table}</section>
<script id="whiscy-data" type="application/json">${data}</script>
<script>
// The cutoff slider re-derives the cutoff selection from the embedded data:
// active residues score >= cutoff, passive residues their surface neighbors.
const DATA = JSON.parse(document.getElementById('whiscy-data').textContent);
let state = null;  // state.mvsj, recolored for the cutoff selection
let shown = document.querySelector('.sel0-name').textContent;  // its name there

function selection(cut) {
  // Integer keys come out in ascending order, so active is sorted
  const active = Object.keys(DATA.neighbors).filter(n => DATA.scores[n] >= cut).map(Number);
  const passive = new Set();
  active.forEach(n => DATA.neighbors[n].forEach(p => passive.add(p)));
  active.forEach(n => passive.delete(n));
  return [active, [...passive].sort((a, b) => a - b)];
}

function update(cut) {
  const [active, passive] = selection(cut);
  const isActive = new Set(active), isPassive = new Set(passive);
  document.getElementById('cut').textContent = cut.toFixed(2);
  document.querySelectorAll('.sel0-name').forEach(e => {
    e.textContent = 'score \\u2265 ' + cut.toFixed(2);
  });
  document.getElementById('sel0-active-n').textContent = active.length;
  document.getElementById('sel0-active').textContent = active.join(',') || 'None';
  document.getElementById('sel0-passive-n').textContent = passive.length;
  document.getElementById('sel0-passive').textContent = passive.join(',') || 'None';
  document.querySelectorAll('tr[data-resi]').forEach(tr => {
    const n = Number(tr.dataset.resi);
    const kind = isActive.has(n) ? 'active' : isPassive.has(n) ? 'passive' : '';
    tr.cells[3].className = kind;
    tr.cells[3].textContent = kind;
  });
  const thr = document.getElementById('thr');
  const y = (thr.dataset.y0 - thr.dataset.slope * cut).toFixed(1);
  thr.setAttribute('y1', y);
  thr.setAttribute('y2', y);
  document.querySelectorAll('circle.mark').forEach(c => {
    c.classList.toggle('on', Number(c.dataset.score) >= cut);
  });
  return [active, passive];
}

// The first node of a Mol* state tree that passes test
function find(node, test) {
  if (test(node)) return node;
  for (const child of node.children || []) {
    const found = find(child, test);
    if (found) return found;
  }
  return null;
}

// Recolor the cutoff snapshot of the Mol* view and reload it
function updateViewer(cut) {
  if (!state) return;
  const [active, passive] = update(cut);
  const name = document.querySelector('.sel0-name').textContent;
  state.snapshots.forEach(s => {
    s.metadata.title = s.metadata.title.split(shown).join(name);
    s.metadata.description = s.metadata.description.split(shown).join(name);
  });
  shown = name;
  const snapshot = state.snapshots.find(s => s.metadata.key === 'haddock1');
  const color = c => find(snapshot.root, o => o.kind === 'color' && o.params.color === c);
  color('red').params.selector = active.map(n => ({ auth_seq_id: n }));
  color('green').params.selector = passive.map(n => ({ auth_seq_id: n }));
  snapshot.metadata.description = snapshot.metadata.description.replace(
    /^Active residues \\(\\d+\\) in red, passive residues \\(\\d+\\)/,
    'Active residues (' + active.length + ') in red, passive residues (' +
      passive.length + ')');
  mvsStories.loadFromData(JSON.stringify(state), { format: 'mvsj' });
}

const slider = document.getElementById('cutoff');
slider.addEventListener('input', () => update(parseFloat(slider.value)));
slider.addEventListener('change', () => updateViewer(parseFloat(slider.value)));

// Sort a table by a column on a click on its header, again to reverse.
document.querySelectorAll('table.sortable th').forEach(th => {
  th.title = 'Click to sort';
  th.addEventListener('click', () => {
    const table = th.closest('table');
    const col = th.cellIndex;
    const rows = [...table.rows].slice(1);
    const key = r => {
      const text = r.cells[col].textContent;
      const x = parseFloat(text);
      return isNaN(x) ? text : x;
    };
    const dir = th.dataset.dir === 'desc' ? 1 : -1;
    table.querySelectorAll('th').forEach(o => delete o.dataset.dir);
    th.dataset.dir = dir === 1 ? 'asc' : 'desc';
    rows.sort((a, b) => {
      const x = key(a), y = key(b);
      return dir * (x < y ? -1 : x > y ? 1 : 0);
    });
    rows.forEach(r => table.tBodies[0].appendChild(r));
  });
});
if (location.protocol === 'file:') {
  document.getElementById('file-hint').hidden = false;
} else {
  fetch('state.mvsj').then(r => r.json()).then(s => {
    state = s;
    mvsStories.loadFromData(JSON.stringify(state), { format: 'mvsj' });
  });
}
</script>
</body>
</html>
""")  # noqa: E501


def _shade(t, rgb):
    """Return the hex color at fraction t from white to rgb."""
    return "#{:02x}{:02x}{:02x}".format(*[round(255 + t * (c - 255)) for c in rgb])


def _score_color(score, smin, smax):
    """Blue (lowest score) to white (0) to red (highest score)."""
    if score >= 0:
        return _shade(score / smax if smax > 0 else 0, RED)
    return _shade(score / smin, BLUE)


def _snapshot(pdb, key, title, description, colors):
    """Return a Mol* snapshot of the surface, colored by (color, residues) pairs."""
    builder = create_builder()
    surface = (
        builder.download(url=pdb)
        .parse(format="pdb")
        .model_structure()
        .component()
        .focus()
        .representation(type="surface")
        .color(color="lightgrey")
    )
    for color, resis in colors:
        selector = [ComponentExpression(auth_seq_id=resi) for resi in resis]
        surface.color(color=color, selector=selector)
    return builder.get_snapshot(
        key=key,
        title=title,
        description=description,
        description_format="markdown",
    )


def _plot(scores, cutoff):
    """An inline-SVG plot of the scores along the sequence, with the cutoff."""
    # Range: whole 0.2 steps around the scores and the cutoff
    ymin = math.floor(min(*scores.values(), cutoff, 0) * 5) / 5
    ymax = math.ceil(max(*scores.values(), cutoff, 0) * 5) / 5
    resis = [int(res[1:]) for res in scores]
    first, last = min(resis), max(resis)
    left, right, top, bottom, plot_h = 40, 10, 10, 30, 180
    step = max(3, min(12, 1000 // max(last - first, 1)))
    width = left + right + step * max(last - first, 1)
    height = top + plot_h + bottom
    slope = plot_h / (ymax - ymin)

    def x(resi):
        return left + step * (resi - first)

    def y(v):
        return top + slope * (ymax - v)

    parts = [
        '<svg viewBox="0 0 {} {}" xmlns="http://www.w3.org/2000/svg" '
        'role="img">'.format(width, height)
    ]
    # y grid every 0.2, solid at 0
    for k in range(int(ymin * 5), int(ymax * 5) + 1):
        yv = y(k / 5)
        parts.append(
            '<line x1="{}" y1="{:.1f}" x2="{}" y2="{:.1f}" stroke="{}"/>'.format(
                left, yv, width - right, yv, "#888" if k == 0 else "#eee"
            )
        )
        parts.append(
            '<text x="{}" y="{:.1f}" text-anchor="end" font-size="10" '
            'fill="#666">{:g}</text>'.format(left - 5, yv + 3, k / 5)
        )
    # cutoff line, moved by the slider: y = y0 - slope * cutoff
    parts.append(
        '<line id="thr" x1="{}" y1="{:.1f}" x2="{}" y2="{:.1f}" data-y0="{}" '
        'data-slope="{}" stroke="#999" stroke-dasharray="4 3"/>'.format(
            left, y(cutoff), width - right, y(cutoff), y(0), slope
        )
    )
    # x axis: a label every 25 residue numbers
    for resi in range(-(-first // 25) * 25, last + 1, 25):
        parts.append(
            '<text x="{:.1f}" y="{}" text-anchor="middle" font-size="10" '
            'fill="#666">{}</text>'.format(x(resi), height - 12, resi)
        )
    # a marker per scored residue (ringed by the slider above the cutoff),
    # and a full-height band with the residue and score as tooltip
    for res, score in scores.items():
        resi = int(res[1:])
        parts.append(
            '<circle class="mark{}" data-score="{:.5f}" cx="{:.1f}" cy="{:.1f}" '
            'r="2.5" fill="#444"/>'.format(
                " on" if score >= cutoff else "", score, x(resi), y(score)
            )
        )
        parts.append(
            '<rect class="hit" x="{:.1f}" y="{}" width="{}" height="{}" '
            'fill="transparent"><title>{} {:.3f}</title></rect>'.format(
                x(resi) - step / 2, top, step, plot_h, res, score
            )
        )
    parts.append("</svg>")
    return "".join(parts)


def generate_report(pdb, files, scores, options, selections, *, cutoff, neighbors):
    """Write report.html and state.mvsj in the current directory; return its path."""
    # pdb is the structure shown, files the files to link to, scores a dict of
    # WHISCY scores per residue (e.g. {"V75": 0.16}), options the options
    # shown in the report and selections the HADDOCK residues, as
    # {name: (active residue numbers, passive residue numbers)}. The first
    # selection is the one by score cutoff, which the slider of the report
    # rebuilds from neighbors, the surface residue numbers next to each
    # residue number (e.g. {75: [74, 76]}).
    pdb = os.path.relpath(pdb)
    smin, smax = min(scores.values()), max(scores.values())
    colors = {res: _score_color(score, smin, smax) for res, score in scores.items()}
    names = list(selections)
    snapshots = [
        _snapshot(
            pdb,
            "scores",
            "WHISCY scores",
            "Surface residues colored by their WHISCY score, from blue "
            "({:.3f}) to white (0) to red ({:.3f}); residues without a score "
            "in grey.\n\nClick **Next** for the HADDOCK residues ({}): active "
            "in red, passive in green.".format(smin, smax, ", then ".join(names)),
            [(color, [int(res[1:])]) for res, color in colors.items()],
        )
    ]
    for n, (name, (active, passive)) in enumerate(selections.items(), 1):
        nav = "Click **Prev** for the {}".format(
            "WHISCY scores" if n == 1 else "HADDOCK residues ({})".format(names[n - 2])
        )
        if n < len(names):
            nav += ", **Next** for the HADDOCK residues ({})".format(names[n])
        snapshots.append(
            _snapshot(
                pdb,
                "haddock{}".format(n),
                "HADDOCK residues ({})".format(name),
                "Active residues ({:d}) in red, passive residues ({:d}) in "
                "green.\n\n{}.".format(len(active), len(passive), nav),
                [("red", active), ("green", passive)],
            )
        )
    state = MVSJ(
        data=States(
            snapshots=snapshots,
            metadata=GlobalMetadata(description="WHISCY prediction"),
        )
    )
    with open("state.mvsj", "w", encoding="utf-8") as f:
        f.write(state.dumps())

    # Ids sel<n>-... let the slider update the cutoff selection (sel0)
    restraints = "".join(
        "<h4>Active residues: <span class='sel{0}-name'>{1}</span></h4>"
        "<p><b>Active residues (<span id='sel{0}-active-n'>{2:d}</span>):</b></p>"
        "<pre id='sel{0}-active'>{3}</pre>"
        "<p><b>Passive residues (<span id='sel{0}-passive-n'>{4:d}</span>):</b></p>"
        "<pre id='sel{0}-passive'>{5}</pre>".format(
            n,
            escape(name),
            len(active),
            ",".join(map(str, active)) or "None",
            len(passive),
            ",".join(map(str, passive)) or "None",
        )
        for n, (name, (active, passive)) in enumerate(selections.items())
    )

    rows = [
        "<table class='sortable'><tr><th data-dir='asc'>Rank</th><th>Residue</th>"
        "<th>Score</th>"
        + "".join(
            "<th><span class='sel{}-name'>{}</span></th>".format(n, escape(name))
            for n, name in enumerate(names)
        )
        + "</tr>"
    ]
    ranked = sorted(scores.items(), key=lambda item: -item[1])
    for rank, (res, score) in enumerate(ranked, 1):
        resi = int(res[1:])
        kinds = [
            "active" if resi in active else "passive" if resi in passive else ""
            for active, passive in selections.values()
        ]
        rows.append(
            "<tr data-resi='{:d}'><td>{:d}</td><td>{}</td>"
            "<td style='background: {}'>{:.5f}</td>".format(
                resi, rank, res, colors[res], score
            )
            + "".join("<td class='{0}'>{0}</td>".format(kind) for kind in kinds)
            + "</tr>"
        )
    rows.append("</table>")

    html = TEMPLATE.substitute(
        molstar=MOLSTAR_VERSION,
        options="".join(
            "<li>{}: {}</li>".format(escape(k), escape(str(v)))
            for k, v in options.items()
        ),
        downloads=" ".join(
            '<a href="{0}">{0}</a>'.format(escape(os.path.relpath(f))) for f in files
        ),
        restraints=restraints,
        table="".join(rows),
        cutoff="{:.2f}".format(cutoff),
        cut_min="{:.2f}".format(math.floor(smin * 100) / 100),
        cut_max="{:.2f}".format(math.ceil(smax * 100) / 100),
        red=_shade(1, RED),
        plot=_plot(scores, cutoff),
        data=json.dumps(
            {
                "scores": {int(res[1:]): score for res, score in scores.items()},
                "neighbors": neighbors,
            }
        ),
    )
    with open("report.html", "w", encoding="utf-8") as f:
        f.write(html)
    return os.path.abspath("report.html")
