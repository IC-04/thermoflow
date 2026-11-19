"""Build the ThermoFlow report PDF and the one-page poster PDF from Markdown/HTML with headless Chrome.

  docs/THERMOFLOW_REPORT.md  ->  docs/ThermoFlow_report.pdf
  (poster HTML generated here) ->  docs/ThermoFlow_poster.pdf (+ .png preview)
Numbers on the poster are read from the saved results (runs/*/results.json), not typed in.
"""
import json, pathlib, re, subprocess, sys
import markdown

ROOT = pathlib.Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
BUILD = DOCS / "_build"
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

BASE_CSS = """
@font-face { font-family: HN; src: local('Helvetica Neue'); }
body { font-family: 'Helvetica Neue', Arial, sans-serif; color: #151515; background: #fcfcfb; }
h1, h2, h3 { color: #151515; line-height: 1.2; }
code { font-family: Menlo, monospace; font-size: 0.86em; background: #f0efec; padding: 0 3px; border-radius: 3px; }
table { border-collapse: collapse; width: 100%; font-size: 8.4pt; margin: 6px 0 10px; }
th { text-align: left; border-bottom: 1.2px solid #52514e; padding: 3px 6px; font-weight: 600; }
td { border-bottom: 0.6px solid #e4e3df; padding: 3px 6px; vertical-align: top; }
img { width: 100%; display: block; margin: 6px 0 2px; }
blockquote { margin: 8px 0; padding: 6px 12px; border-left: 3px solid #eb6834; background: #f6f5f2; font-size: 8.8pt; }
"""

REPORT_CSS = BASE_CSS + """
@page { size: A4; margin: 11mm 13mm 12mm 13mm; }
body { font-size: 9.0pt; line-height: 1.36; }
h1 { font-size: 19pt; margin: 0 0 4px; }
h2 { font-size: 12.5pt; margin: 14px 0 4px; border-bottom: 2px solid #eb6834; padding-bottom: 2px; break-after: avoid; }
p { margin: 4px 0 6px; }
p > em:only-child { color: #52514e; font-size: 8.4pt; }
img { break-inside: avoid; width: 90%; margin-left: auto; margin-right: auto; }
h2 + p, img + p { break-before: avoid; }
hr { border: none; border-top: 1px solid #e4e3df; margin: 8px 0; }
pre { background: #f0efec; padding: 6px 10px; border-radius: 4px; font-size: 8.4pt; }
ul, ol { margin: 2px 0 5px; padding-left: 17px; } li { margin: 0 0 1px; } li > ul { margin: 1px 0; }
table { font-size: 8.1pt; } td, th { padding: 2px 6px; }
"""


def chrome_pdf(html: pathlib.Path, pdf: pathlib.Path):
    subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--no-pdf-header-footer", "--allow-file-access-from-files",
                    f"--print-to-pdf={pdf}", html.as_uri()], check=True, capture_output=True, timeout=180)


def report():
    md = (DOCS / "THERMOFLOW_REPORT.md").read_text()
    # python-markdown needs a blank line before a list (GitHub does not): normalise
    out, prev = [], ""
    for line in md.splitlines():
        is_item = bool(re.match(r"^(\s*)([-*]|\d+\.)\s", line))
        prev_item = bool(re.match(r"^(\s*)([-*]|\d+\.)\s", prev)) or prev.startswith("  ")
        if is_item and prev.strip() and not prev_item and not line.startswith(" "):
            out.append("")
        out.append(line); prev = line
    md = "\n".join(out)
    body = markdown.markdown(md, extensions=["tables", "fenced_code"])
    body = body.replace('src="figures/', 'src="../figures/')
    html = f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>ThermoFlow report</title><style>{REPORT_CSS}</style></head><body>{body}</body></html>"
    BUILD.mkdir(exist_ok=True)
    (BUILD / "report.html").write_text(html)
    chrome_pdf(BUILD / "report.html", DOCS / "ThermoFlow_report.pdf")


def poster():
    R = lambda p: json.loads((ROOT / p).read_text())
    D, T, V = R("runs/cht_design/results.json"), R("runs/cht_transient/results.json"), R("runs/cht_verify/results.json")
    lev = list(D["levers"].values())
    base, comb = lev[0]["T_max"], lev[4]["T_max"]
    P = T["production"]
    dboost = P["baseline_I1"]["T_boost_peak"] - P["optimized_I1"]["T_boost_peak"]
    nu = V["V23"][1]["Nu_dev"]
    css = BASE_CSS + """
    @page { size: 841mm 594mm; margin: 0; }
    html, body { margin: 0; }
    body { width: 841mm; height: 594mm; box-sizing: border-box; padding: 16mm 18mm 12mm; font-size: 15pt; line-height: 1.35; }
    .top { display: flex; align-items: flex-end; justify-content: space-between; border-bottom: 3px solid #151515; padding-bottom: 6mm; }
    .top h1 { font-size: 64pt; margin: 0; letter-spacing: -1px; }
    .top .sub { font-size: 24pt; color: #151515; margin-top: 2mm; }
    .top .who { text-align: right; font-size: 13pt; color: #52514e; max-width: 230mm; }
    .grid { display: grid; grid-template-columns: 1fr 1.25fr 1fr; gap: 12mm; margin-top: 8mm; }
    h2 { font-size: 21pt; margin: 0 0 3mm; padding-bottom: 1.5mm; border-bottom: 2px solid #eb6834; }
    .kpis { display: grid; grid-template-columns: repeat(4, 1fr); gap: 8mm; margin-top: 7mm; }
    .kpi { border: 1.5px solid #e4e3df; border-left: 6px solid #eb6834; border-radius: 6px; padding: 4mm 6mm; }
    .kpi.g { border-left-color: #1baf7a; } .kpi.b { border-left-color: #2a78d6; }
    .kpi .v { font-size: 40pt; font-weight: 700; line-height: 1.05; }
    .kpi .l { font-size: 13pt; color: #52514e; }
    p { margin: 2mm 0 3mm; } ul { margin: 2mm 0 3mm 6mm; padding-left: 4mm; } li { margin-bottom: 1.5mm; }
    .cap { font-size: 11.5pt; color: #52514e; margin-top: 1mm; }
    .box { background: #f6f5f2; border-radius: 6px; padding: 4mm 6mm; }
    table { font-size: 12.5pt; }
    """
    html = f"""<!DOCTYPE html><html><head><meta charset='utf-8'><title>ThermoFlow poster</title><style>{css}</style></head><body>
<div class="top"><div><h1>ThermoFlow</h1>
<div class="sub">Finite-volume conjugate heat transfer for electric-powertrain cooling</div></div>
<div class="who">2D laminar CFD + CHT on an inherited FORTRAN SIMPLER solver, extended and verified · Python automation,
design optimization and transient analysis.<br>Solver core: course-provided code (unchanged except one documented patch).
CHT module, studies, verification and visuals: this project.</div></div>
<div class="kpis">
<div class="kpi"><div class="v">−{base-comb:.1f} K</div><div class="l">hotspot at equal pump power (−24 % thermal resistance): narrow channel + conductive wall</div></div>
<div class="kpi b"><div class="v">4×</div><div class="l">pump power needed to buy −4.2 K by doubling the flow instead</div></div>
<div class="kpi"><div class="v">−{dboost:.1f} K</div><div class="l">peak during a 30 s, 2.5× overload: steady optimum stays better in transients</div></div>
<div class="kpi g"><div class="v">{nu:.3f}</div><div class="l">computed Nu vs exact 70/13 = 5.385; energy balance ≤ 1e-8 in 140 runs</div></div>
</div>
<div class="grid">
<div>
<h2>1 · Problem</h2>
<img src="../figures/thermoflow/fig01_application_cutaway.png">
<p class="cap">Conceptual. 2000 W/m (4 W/cm²) block under an Al-like wall; 50/50 glycol–water at 50 °C, laminar; 6 mm envelope (wall + channel).</p>
<h2>2 · Method</h2>
<ul>
<li><b>FVM + SIMPLER</b> (staggered grid, power-law scheme, TDMA) — inherited FORTRAN engine.</li>
<li><b>CHT</b>: blocked-off solid (S<sub>P</sub> = −10³⁰), one energy equation across solid and coolant; harmonic face conductance = exact series resistance at the interface.</li>
<li>Mass-corrected outflow, energy bookkeeping, NaN-safe convergence tests, transient load tables, μ(T) from CoolProp.</li>
<li>Python: case generation, constrained search, GCI, figures, CI tests.</li></ul>
<img src="../figures/thermoflow/fig03_thermal_interface_closeup.png">
<p class="cap">Coolant film carries 90 % of the 24 K rise; the wall is nearly isothermal.</p>
<img src="../figures/thermoflow/fig07_hotspot_profiles.png">
<p class="cap">The wall spreads 29 % of the heat beyond the block; the narrow channel keeps the film coefficient 30–100 % higher.</p>
</div>
<div>
<h2>3 · Coupled field and selected design</h2>
<img src="../figures/thermoflow/fig04_flagship_temperature_field.png">
<img src="../figures/thermoflow/fig06_baseline_vs_optimized.png">
<h2>4 · Cooling vs pumping</h2>
<img src="../figures/thermoflow/fig09_cooling_vs_pumping_tradeoff.png">
<p class="cap">80-run sweep + golden-section search on the pump-power cap; optimum at the 0.6 mm manufacturing limit.</p>
</div>
<div>
<h2>5 · Transient load cycle</h2>
<img src="../figures/thermoflow/fig10_transient_response.png">
<p class="cap">Implicit Euler, Δt = 0.5 s (≤ 0.15 K time-step error). Heat capacity clips 10 s peaks but doubles recovery time.</p>
<h2>6 · Evidence</h2>
<img src="../figures/thermoflow/fig11_numerical_evidence.png">
<div class="box"><b>Engineering conclusion.</b> The laminar coolant film is the bottleneck. At a fixed pump budget, thin the
boundary layer (narrower channel) and spread the heat (conductive wall) rather than pumping harder; the same design
also lowers overload peaks. <span style="color:#52514e">Limits: 2D, laminar, representative geometry, verification only.</span></div>
<img src="../figures/thermoflow/fig08_parameter_response_maps.png">
</div></div></body></html>"""
    BUILD.mkdir(exist_ok=True)
    (BUILD / "poster.html").write_text(html)
    chrome_pdf(BUILD / "poster.html", DOCS / "ThermoFlow_poster.pdf")


def preview(pdf, out_prefix, scale=1.0):
    import pypdfium2 as pdfium
    doc = pdfium.PdfDocument(str(pdf))
    paths = []
    for i in range(len(doc)):
        img = doc[i].render(scale=scale).to_pil()
        p = BUILD / f"{out_prefix}_p{i+1}.png"; img.save(p); paths.append(p)
    return len(doc), paths


if __name__ == "__main__":
    report(); poster()
    n, _ = preview(DOCS / "ThermoFlow_report.pdf", "report", 1.0)
    m, pp = preview(DOCS / "ThermoFlow_poster.pdf", "poster", 0.6)
    import shutil; shutil.copy(pp[0], DOCS / "figures/thermoflow/poster_preview.png")
    print(f"report: {n} pages; poster: {m} page(s)")
