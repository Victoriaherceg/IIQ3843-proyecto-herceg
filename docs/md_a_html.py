"""Convierte un .md con ecuaciones LaTeX ($...$ y $$...$$) en un .html que se ve bien en el navegador.

Uso:  python docs/md_a_html.py docs/cryoevap_explicado.md
Genera docs/cryoevap_explicado.html (Markdown con marked.js y ecuaciones con KaTeX; requiere internet
la primera vez para cargar las librerías). Para PDF: abrir el .html en el navegador → Imprimir → Guardar como PDF.
"""
import html
import pathlib
import sys

PLANTILLA = r"""<!doctype html>
<html lang="es">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITULO__</title>
<link rel="stylesheet" href="https://cdnjs.cloudflare.com/ajax/libs/KaTeX/0.16.9/katex.min.css">
<script src="https://cdnjs.cloudflare.com/ajax/libs/KaTeX/0.16.9/katex.min.js"></script>
<script src="https://cdn.jsdelivr.net/npm/marked@12.0.2/marked.min.js"></script>
<style>
  body { font-family: -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; line-height: 1.6;
         max-width: 860px; margin: 0 auto; padding: 24px 16px; color: #1f2328; background: #fff; }
  h1, h2, h3 { line-height: 1.25; } h2 { border-bottom: 1px solid #d0d7de; padding-bottom: .3em; margin-top: 2em; }
  code { background: #f3f4f6; padding: .1em .35em; border-radius: 4px; font-size: 90%; }
  pre { background: #f6f8fa; padding: 12px; border-radius: 6px; overflow-x: auto; }
  pre code { background: none; padding: 0; }
  table { border-collapse: collapse; display: block; overflow-x: auto; margin: 1em 0; }
  th, td { border: 1px solid #d0d7de; padding: 6px 12px; vertical-align: top; } th { background: #f6f8fa; }
  .katex-display { overflow-x: auto; overflow-y: hidden; padding: 4px 0; }
  hr { border: 0; border-top: 1px solid #d0d7de; margin: 2em 0; }
  @media print { body { max-width: none; } h2 { break-after: avoid; } table, pre, .katex-display { break-inside: avoid; } }
</style>
</head>
<body>
<article id="contenido">Cargando…</article>
<script id="fuente" type="text/plain">__MD__</script>
<script>
  // 1) Proteger las ecuaciones para que marked no altere \, _ ni *.
  const src = document.getElementById("fuente").textContent;
  const mates = [];
  const guardar = (tex, display) => { mates.push({tex, display}); return "@@MATE" + (mates.length - 1) + "@@"; };
  let md = src
    .replace(/\$\$([\s\S]+?)\$\$/g, (_, t) => guardar(t, true))
    .replace(/(^|[^\\$])\$([^\n$]+?)\$/g, (_, pre, t) => pre + guardar(t, false));
  // 2) Markdown → HTML.
  let out = marked.parse(md);
  // 3) Restaurar y dibujar las ecuaciones con KaTeX.
  out = out.replace(/@@MATE(\d+)@@/g, (_, i) => {
    const m = mates[+i];
    try { return katex.renderToString(m.tex, {displayMode: m.display, throwOnError: false}); }
    catch (e) { return m.tex; }
  });
  document.getElementById("contenido").innerHTML = out;
</script>
</body>
</html>
"""


def main(ruta_md):
    ruta = pathlib.Path(ruta_md)
    texto = ruta.read_text(encoding="utf-8")
    titulo = next((l.lstrip("# ").strip() for l in texto.splitlines() if l.startswith("# ")), ruta.stem)
    # Escapar solo lo necesario para que el texto viva dentro de <script type="text/plain">
    seguro = texto.replace("</script", "<\\/script")
    pagina = PLANTILLA.replace("__TITULO__", html.escape(titulo)).replace("__MD__", seguro)
    salida = ruta.with_suffix(".html")
    salida.write_text(pagina, encoding="utf-8")
    print(salida)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "docs/cryoevap_explicado.md")
