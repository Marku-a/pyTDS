"""Check every number with >=2 significant digits in atds_review.tex against REPORT.md (verbatim)."""
import re, sys, pathlib
here = pathlib.Path(__file__).resolve().parent
tex = (here / "atds_review.tex").read_text()
body = tex.split("\\begin{thebibliography}")[0]
body = re.sub(r"\\(label|ref|cite|includegraphics|texttt)\{[^}]*\}", " ", body)
body = re.sub(r"\[[0-9.]+cm\]|p\{[0-9.]+cm\}|width=[0-9.]+\\textwidth|\[margin=[0-9.]+cm\]|\{[0-9]+pt", " ", body)
report = (here.parent / "REPORT.md").read_text()
rep_nums = set(re.findall(r"\d+(?:\.\d+)?", report))
miss = {}
for m in re.finditer(r"(?<![\w.])\d+(?:\.\d+)?", body):
    n = m.group(0)
    sig = n.replace(".", "").lstrip("0")
    if len(sig) < 2:
        continue
    if n not in rep_nums:
        line = body.count("\n", 0, m.start()) + 1
        miss.setdefault(n, []).append(line)
for n, ls in sorted(miss.items(), key=lambda x: x[1][0]):
    print(n, "lines", ls[:6])
print("missing:", len(miss))
