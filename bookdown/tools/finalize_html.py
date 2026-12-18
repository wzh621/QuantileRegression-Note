"""Keep the generated Gitbook's MathJax and search dependencies local."""
from pathlib import Path
import shutil

book = Path(__file__).resolve().parents[1]
site = book / "_book"
shutil.copytree(book / "mathjax", site / "mathjax", dirs_exist_ok=True)
shutil.copytree(book / "vendor", site / "vendor", dirs_exist_ok=True)
shutil.copy2(book / "iteration-demo.js", site / "iteration-demo.js")
for file in site.glob("*.html"):
    html = file.read_text()
    html = html.replace('var src = "true";', 'var src = "mathjax/tex-chtml.js";')
    html = html.replace('https://cdn.jsdelivr.net/npm/fuse.js@6.4.6/dist/fuse.min.js',
                        'vendor/fuse.min.js')
    if '<script src="iteration-demo.js"' not in html:
        html = html.replace('</body>', '<script src="iteration-demo.js"></script>\n</body>')
    file.write_text(html)
print("Local TeX/AMS math and search assets ready.")
