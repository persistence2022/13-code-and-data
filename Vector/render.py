from argparse import ArgumentParser
from pathlib import Path
import re
import os
import pymupdf as pdf

base = Path(__file__).resolve().parent
cli = ArgumentParser()
cli.add_argument("--source", type=Path, default=base / "Vector_inputs")
cli.add_argument("--output", type=Path, default=base / "rendered")
cli.add_argument("--fonts", type=Path, default=Path(os.getenv("WINDIR", "C:/Windows")) / "Fonts")
args = cli.parse_args()
args.output.mkdir(exist_ok=True, parents=True)
faces = {k: args.fonts / f for k, f in (("Normal", "times.ttf"), ("Bold", "timesbd.ttf"))}
fonts = {k: pdf.Font(fontfile=str(f)) for k, f in faces.items()}
labels = {
    "Peak residual (N)": "Maximum residual norm (N)",
    "Across, third": "Across, third power",
    "Across, fifth": "Across, fifth power",
    "Within target": "At most 0.01%",
    "Above target": "Above 0.01%",
    "Available unique exact queries": "Equilibrium query budget",
    "Goal-aware stopping queries": "Goal-aware queries at stopping",
    "Residual stopping queries": "Residual-priority queries at stopping",
    "Mean stopping queries": "Mean queries at stopping",
    "Fixed material observation": "Fixed site index",
    "Exact query count": "Equilibrium queries",
    "Phase coupled": "Phase-coupled",
    "Initial maximum stress error (MPa)": "Maximum initial stress error (MPa)",
    "History states": "Distinct load states",
    "First strict migration amplitude": "Amplitude at first strict exchange",
    "Closed-point selection loss": "Loss at the closed-model site",
    "Extra rainflow cells / (384 contact cells)": "Extra rainflow cells per site and interval",
    "Certified relative demand width": "Relative peak demand width",
    "Realized material loss": "Realized site loss",
    "Exact query budget": "Equilibrium query budget",
    "Distinct contact masks in reference": "Distinct reference contact sets",
    "Fraction of 72 prescribed paths": "Cumulative fraction of paths",
    " / 35 kN mm": " / 35 kN·mm",
    " / 90 kN mm": " / 90 kN·mm",
    "Energy (N mm)": "Energy (N·mm)",
    "Bolt axial section force (kN)": "Bolt axial force (kN)",
    "Largest stress range / finest value": "Maximum range / finest mesh range",
    "Elements along the flange": "Elements along the strip",
    "Demand retained on finest mesh (%)": "Demand retained on 96 × 12 mesh (%)",
    "Acquired states (%)": "States queried (%)",
    "One-time measured setup (s)": "Setup time (s)",
    "Interior": "Off-centre",
    "Goal": "Goal-aware",
    "100.0000": "100.00",
    "92.1875": "92.19",
    "93.7500": "93.75",
    "94.5312": "94.53",
}


def process(source):
    key = source.stem.split("_")[-1]
    doc = pdf.open(source)
    page = doc[0]
    original = page.read_contents()
    chunks = list(re.finditer(rb"(?ms)^BT\n.*?^ET(?=\n|$)", original))
    traces = page.get_texttrace()
    if len(chunks) != len(traces):
        raise ValueError(source.name)
    replace_all = any(x[1] == "n/a" for x in page.get_fonts())
    edits = []
    pending = []
    for chunk, trace in zip(chunks, traces):
        text = "".join(chr(c[0]) for c in trace["chars"])
        tag = bool(re.fullmatch(r"\([a-d]\)", text))
        if not (replace_all or tag or text in labels):
            continue
        edits.append(chunk.span())
        value = labels.get(text, text)
        font = "Bold" if tag else "Normal"
        size = 10.5 if tag else round(trace["size"], 1)
        turn = 90 if trace["dir"][1] < -0.9 else 0
        x, y = trace["chars"][0][2]
        color = trace["color"]
        left, top, right, bottom = trace["bbox"]
        width = fonts[font].text_length(value, fontsize=size)
        if tag:
            color = (0, 0, 0)
            if replace_all:
                x = 43.3 if text in ("(a)", "(c)") else 282.5
            elif key != "09" or text in ("(c)", "(d)"):
                y -= 2.5
                if key in ("05", "S2") and text in ("(a)", "(b)"):
                    y += 1.7
                if key == "S1" and text in ("(c)", "(d)"):
                    y += 1.3
                if key == "10" and text != "(a)":
                    x -= 5
        elif value != text:
            if turn:
                y = (top + bottom + width)/2
            elif size >= 8.9:
                x = (left + right - width)/2
        if replace_all and text in ("Third power", "Fifth power", "Across, third", "Across, fifth",
                                     "Same side", "Within target", "Above target", "Interior", "Centre",
                                     "Node", "Peak", "Site 86", "Residuals", "Solves", "Other", "Calibration"):
            color = (0.1333,)*3
        pending.append((x, y, value, font, size, turn, color))
    for a, b in reversed(edits):
        original = original[:a]+original[b:]
    if replace_all:
        original = re.sub(rb"(?m)^/F[57] [\d.]+ Tf\n", b"", original)
        original = original.replace(b"0.6784 0.7098 0.7294 RG", b"0.9 0.9 0.9 RG")
        ref = int(doc.xref_get_key(page.xref, "Resources")[1].split()[0])
        doc.xref_set_key(ref, "Font", "<<>>")
    doc.update_stream(page.get_contents()[0], original)
    shape = page.new_shape()
    for x, y, value, font, size, turn, color in pending:
        shape.insert_text((x, y), value, fontsize=size, fontname="Text"+font, fontfile=str(faces[font]),
                          rotate=turn, color=color)
    shape.commit()
    doc.set_metadata({})
    doc.subset_fonts()
    number = {'02': '03', '03': '04', '05': '06', '06': '07', '07': '08', '09': '11', '10': '12'}.get(key, key)
    destination = args.output / ("Figure_"+number+".pdf")
    doc.save(destination, garbage=4, deflate=True)
    doc.close()
    with pdf.open(destination) as result:
        p = result[0]
        assert not p.get_images()
        assert all(f[1] != "n/a" for f in p.get_fonts())
        assert len(re.findall(r"\([a-d]\)", p.get_text())) == (3 if key in ("05","06") else 4)
        print(source.name, destination.name, len(traces), len(pending))


for file in sorted(args.source.glob("Figure_*.pdf")):
    process(file)
