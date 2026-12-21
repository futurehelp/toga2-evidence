"""Self-contained, read-only HTML view of a TOGA2 evidence audit."""

from html import escape


# Order is shared by the legend, the stacked bars and the expanded counts.
_SEGMENTS = (
    ("aligned_known_bp", "Aligned to non-N", "#14756a"),
    ("aligned_N_bp", "Aligned to N", "#dfa32c"),
    ("empty_gap_cds_bp", "Gap with no query bases", "#b64e36"),
    ("masked_gap_cds_bp", "Gap containing Ns", "#795699"),
    ("other_gap_cds_bp", "Other chain gap", "#3378af"),
    ("outside_bp", "Outside chain", "#a6b2ba"),
)
_METRICS = (
    ("context", "Flank context"), ("reason", "Review code"),
    ("query", "Query sequence"), ("strand", "Query strand"), ("chain", "Chain ID"),
    ("left_bp", "Left CDS aligned (bp)"), ("target_bp", "Target CDS aligned (bp)"),
    ("right_bp", "Right CDS aligned (bp)"),
    ("left_known_bp", "Left non-N support (bp)"), ("right_known_bp", "Right non-N support (bp)"),
    ("query_N_bp", "Ns between flanks (bp)"), ("gaps_touching_cds", "Gaps overlapping CDS"),
    ("gap_ref_bp", "Reference gap span (bp)"), ("gap_query_bp", "Query gap span (bp)"),
    ("gap_N_bp", "Ns in gaps spanning CDS (bp)"),
    ("ref_minus_query_bp", "Reference minus query span (bp)"),
)
_REASONS = {
    "UNANCHORED": "Insufficient flank support",
    "ALIGNED_N": "CDS aligned to Ns",
    "MASKED_GAP": "Gap containing Ns",
    "EMPTY_GAP": "Gap with no query bases",
    "OTHER_GAP": "Other chain gap",
    "ALIGNED": "Aligned CDS",
    "MIXED": "Multiple evidence types",
    "NO_PROJECTION": "No projection",
    "UNSUPPORTED_PROJECTION": "Unsupported projection",
    "CHAIN_NOT_FOUND": "Chain unavailable",
}


def _text(value) -> str:
    if value is None:
        return "—"
    return f"{value:,}" if type(value) is int else escape(str(value))


def _bar(record: dict) -> str:
    counts = [record.get(key) for key, _, _ in _SEGMENTS]
    total = record["cds_bp"]
    if (type(total) is not int or total <= 0
            or any(type(n) is not int or n < 0 for n in counts) or sum(counts) != total):
        return '<span class="muted">Breakdown unavailable</span>'
    bars, labels = [], []
    for n, (_, label, color) in zip(counts, _SEGMENTS):
        if n:
            tip = f"{label} · {n:,} bp"
            labels.append(tip)
            bars.append(f'<span title="{tip}" style="flex:{n};background:{color}"></span>')
    return f'<span class="bar" role="img" aria-label="{", ".join(labels)}">{"".join(bars)}</span>'


def _row(record: dict) -> str:
    def field(key):
        return _text(record.get(key))

    def item(key, label):
        return f"<div><dt>{label}</dt><dd>{field(key)}</dd></div>"

    segments = "".join(item(key, label) for key, label, _ in _SEGMENTS)
    metrics = "".join(item(key, label) for key, label in _METRICS if key in record)
    reason = _text(_REASONS.get(record["reason"], record["reason"]))
    return f"""<details>
<summary>
  <span><b>{field('sample')}</b><small>{field('transcript')}</small></span>
  <span>{field('projection')}<small>Projection</small></span>
  <span>Transcript <code>{field('transcript_status')}</code>
    <small>Projection <code>{field('projection_status')}</code></small></span>
  <span>{reason}<small>{field('cds_bp')} bp CDS</small>{_bar(record)}</span>
</summary>
<div class="counts">
  <h3>Reference coding bases (bp)</h3><dl>{segments}</dl>
  <h3>Chain context</h3><dl>{metrics}</dl>
</div></details>"""


_STYLE = """
*{box-sizing:border-box}
body{margin:0;background:#f7f8f5;color:#142f35;font:1rem/1.5 system-ui,sans-serif;overflow-wrap:anywhere}
main{max-width:76rem;margin:auto;padding:clamp(1rem,4vw,3rem)}
header{border-top:4px solid #14756a;padding-top:1rem}
header,ul,.head,summary,dl{display:grid;gap:1rem}
header{grid-template-columns:1fr auto;align-items:end}
h1,h2,h3,p,ul,dl,dd{margin:0}
h1{font:normal clamp(2rem,5vw,3.5rem)/1.15 Georgia,serif;letter-spacing:-.04em}
header p,.head,h3{color:#12615a;text-transform:uppercase;letter-spacing:.09em;font-size:.75rem;font-weight:700}
small,.muted,dt,aside,p{color:#496169}
small,.bar{display:block;margin-top:.2rem}
aside{margin:1.2rem 0;padding:1rem 1.2rem;background:#e7efed;border-left:3px solid #14756a}
h2{font-size:1.25rem;margin:1.5rem 0 .4rem}
ul{list-style:none;grid-template-columns:repeat(auto-fit,minmax(11rem,1fr));gap:.5rem;padding:1rem 0}
li,dt,summary,article p,footer{font-size:.875rem}
i{display:inline-block;width:.75rem;height:.75rem;border-radius:2px;margin-right:.5rem}
.head,summary{grid-template-columns:1.1fr 1fr 1fr 1.6fr 1rem;padding:1rem;align-items:center}
.head{background:#163f45;color:white}
details{background:white;border-bottom:1px solid #d5dfdd}
summary{cursor:pointer;list-style:none}
summary::-webkit-details-marker{display:none}
summary::after{content:"+";font-size:1.3rem;color:#12615a}
[open] summary::after{content:"−"}
summary:hover,[open] summary{background:#edf4f1}
summary:focus-visible{outline:3px solid #14756a;outline-offset:-3px}
code,dd{font:bold .875rem/1.4 ui-monospace,monospace;color:#142f35}
.bar{display:flex;height:.6rem;border-radius:2px;overflow:hidden}
.counts{padding:0 1rem 1rem}
h3{padding:1rem 0 .5rem}
dl{grid-template-columns:repeat(auto-fit,minmax(10rem,1fr))}
footer{margin-top:1.5rem}
@media(max-width:48rem){
 header{grid-template-columns:1fr}.head{display:none}
 summary{grid-template-columns:1fr 1fr;align-items:start;position:relative;padding-right:2rem}
 summary::after{position:absolute;top:.6rem;right:.6rem}
 dl{grid-template-columns:1fr 1fr}
}
@media print{
 main{padding:0}body{background:white}summary,h2{break-after:avoid}details{break-inside:avoid}
 .bar,i,.head{print-color-adjust:exact;-webkit-print-color-adjust:exact}
 details::details-content{content-visibility:visible}
}
"""


def render(records: list[dict], *, synthetic=False, min_bp=30, fraction=0.5) -> str:
    """Show the original statuses alongside individual projections, including missing ones."""
    samples = len({r["sample"] for r in records})
    notice = ("Synthetic examples with illustrative labels. " if synthetic else
              "TOGA2 status codes appear unchanged. ")
    required = (f"Each flank needs non-N alignments covering at least {min_bp:,} coding bases "
                f"and {100 * fraction:g}% of its CDS.")
    legend = "".join(f'<li><i style="background:{color}"></i>{label}</li>' for _, label, color in _SEGMENTS)
    rows = "\n".join(_row(record) for record in records) or "<p>No records to review.</p>"
    return f"""<!doctype html>
<html lang="en"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>TOGA2 Evidence · Projection review</title><style>{_STYLE}</style></head>
<body><main>
<header><div><p>Independent extension · Offline report</p><h1>TOGA2 Evidence</h1></div>
<div>Samples <b>{samples:,}</b> &nbsp; Review rows <b>{len(records):,}</b></div></header>
<aside><b>{notice}</b>Alignment alone cannot establish gene function.
A gap with no query bases can reflect either a deletion or an assembly collapse.</aside>
<article><h2>How the coding sequence aligns</h2>
<p>Bars group reference coding bases (CDS) by evidence type, regardless of genomic position.
An N marks an unknown query base. A gap containing Ns may also contain known sequence.
The exact correspondence within a gap is unknown.</p>
<ul>{legend}</ul></article>
<h2>Projection review</h2>
<p>{required} Open a row for counts. A dash means the value was unavailable.</p>
<div class="head" aria-hidden="true"><span>Sample / transcript</span><span>Projection ID</span>
<span>TOGA2 status</span><span>Chain evidence</span></div>
{rows}
<footer><p>Each chain is reviewed separately. Multiple projections can describe the same transcript.
The report works offline and includes the input identifiers.</p></footer>
</main></body></html>"""
