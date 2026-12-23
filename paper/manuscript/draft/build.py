"""Assemble figures.tex from ../figures/output/*.pdf and ../figures/captions/*.md, then compile (latexmk)."""
import re
import subprocess
import unicodedata
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIG = HERE.parent / "figures"
NAMES = [f"fig{i}" for i in range(1, 8)] + [f"figS{i}" for i in range(1, 9)]
PAGES = {"figS5": ("figS5a", "figS5b")}  # one figure on two pages
SPECIAL = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "_": r"\_", "#": r"\#", "|": r"$|$", "^": r"\^{}",
           "≥": r"$\geq$", "≤": r"$\leq$", "±": r"$\pm$", "→": r"$\to$", "×": r"$\times$", "−": "$-$", "ρ": r"$\rho$",
           "ψ": r"$\psi$", "Δ": r"$\Delta$", "~": r"$\sim$", "<": r"$<$", ">": r"$>$", "≈": r"$\approx$",
           "²": r"$^2$", "χ": r"$\chi$", "σ": r"$\sigma$", "κ": r"$\kappa$", "τ": r"$\tau$"}


def tex(text):
    parts = re.split(r"(\$[^$]+\$)", text)  # keep maths as written
    return "".join(p if p.startswith("$") else "".join(SPECIAL.get(c, c) for c in p) for p in parts)


def caption(path):
    text = path.read_text().strip()
    title, _, body = text.partition("\n")
    title = re.sub(r"^Figure S?\d+[a-z]?[.:]?\s*", "", title.lstrip("# ").replace("**", "").strip())
    body = re.sub(r"\s*\((?:[AHVE]\d+[a-z]?(?:\.\d+)?|and|with|[,;/ ])+\)", "", body)  # internal test numbers stay in the md
    body = re.sub(r"\s*\[A\d+[^\]]*\]", "", body)
    number = r"A\d{2,3}[a-z]?(?: (?:P\d|E\d|B\d|part \d))?"
    body = re.sub(rf"[;,] {number}(?:(?:,| and) {number})*(?=[);:])", "", body)  # "(..., descriptive; A332)"
    body = re.sub(rf"; {number}; ", "; ", body)
    body = body.replace(" on A201 and A257 with", " on the two experiments with").replace("; the registered test is A317", "; an earlier registered test used exchanged labels")
    body = re.sub(r"\((?:[AH]\d+[a-z]?(?:\.\d+)?(?: part \d| [PB]\d)?[,;:]? ?)+", "(", body).replace("()", "")
    body = re.sub(r"\*\*(.+?)\*\*", r"BOLD<\1>", body.strip())
    body = tex(" ".join(line.strip().lstrip("-").strip() for line in body.splitlines() if line.strip()))
    body = re.sub(r"BOLD\$<\$(.+?)\$>\$", r"\\textbf{\1}", body)
    return rf"\textbf{{{tex(title)}}}", body


# accents stored as combining characters break pdflatex: a composed copy of the bibliography
raw = re.sub("\u0131(?=[\u0300-\u036f])", "i", (HERE.parent / "references.bib").read_text())
bib = "".join(c for c in unicodedata.normalize("NFC", raw) if unicodedata.category(c) != "Mn")
bib = "\n".join(line for line in bib.splitlines() if not re.match(r"\s*note\s*=", line, re.I))  # our verification notes
bib = "\n".join(line if re.match(r"\s*(url|doi)", line, re.I) else re.sub(r"(?<!\\)&", r"\\&", line) for line in bib.splitlines())
(HERE / "references.bib").write_text(bib)

out = []
for name in NAMES:
    pages, cap = PAGES.get(name, (name,)), FIG / "captions" / f"{name}.md"
    if not all((FIG / "output" / f"{p}.pdf").exists() for p in pages):
        print("missing", name)
        continue
    if name == "figS1":
        out.append("\\clearpage\n\\renewcommand{\\thefigure}{S\\arabic{figure}}\\setcounter{figure}{0}")
    title, body = caption(cap) if cap.exists() else ("[caption missing]", "")
    long = name.startswith("figS")  # supplementary legends are long: set as text after the figure
    for k, page in enumerate(pages):
        head = "\\ContinuedFloat\n" if k else ""
        text = title if long else f"{title} {body}"
        cap_tex = f"\\caption{{\\footnotesize {text}}}\n\\label{{{name}}}" if k == 0 else "\\caption{\\footnotesize Continued.}"
        out.append(f"\\begin{{figure}}[p]\n{head}\\centering\n\\includegraphics[width=\\textwidth,height={0.86 if long else 0.70}\\textheight,keepaspectratio]"
                   f"{{../figures/output/{page}.pdf}}\n{cap_tex}\n\\end{{figure}}\n\\clearpage")
    if long:
        out.append(f"{{\\footnotesize\\noindent\\textbf{{Legend of Figure~\\ref{{{name}}}.}} {body}\\par}}\n\\clearpage")
for stale in ("main.bbl", "main.aux"):  # a failed run leaves them behind, and latexmk would reuse them
    (HERE / stale).unlink(missing_ok=True)
(HERE / "figures.tex").write_text("\n".join(out) + "\n")
subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error", "main.tex"], cwd=HERE, check=False,
               stdout=subprocess.DEVNULL)
log = (HERE / "main.log").read_text(errors="ignore")
print("errors:", [line for line in log.splitlines() if line.startswith("!")][:5])
print("undefined:", sorted(set(re.findall(r"(?:Citation|Reference) `([^']+)' on page", log)))[:20])
