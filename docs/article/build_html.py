"""
Build pipeschrod_medium_article.html from pipeschrod_medium_article.md.

The HTML page is self-contained: figures are embedded as base64 PNGs and
equations are rendered with KaTeX.  The Markdown uses GitHub's maths syntax
(```math blocks and $`...`$ inline), which is converted for KaTeX here.  It uses the dark article theme in
article_style.css.

    pip install markdown pymdown-extensions
    python docs/article/build_html.py
"""

from __future__ import annotations

import base64
import html as _html
import os
import re

import markdown

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SRC = os.path.join(ROOT, "pipeschrod_medium_article.md")
DST = os.path.join(ROOT, "pipeschrod_medium_article.html")
KATEX = "https://cdnjs.cloudflare.com/ajax/libs/KaTeX/0.16.9"

EXTRA_CSS = """
    .art blockquote { border-left: 3px solid var(--blue); background: var(--bg2);
      padding: 14px 20px; margin: 0 0 28px; color: var(--muted); font-style: italic }
    .art blockquote p { margin: 0 }
    .art p code, .art li code, .art td code { font-family: var(--mono); font-size: .85em;
      background: var(--bg3); border: 1px solid var(--border); border-radius: 4px; padding: 1px 6px }
    .art ul, .art ol.list { margin: 0 0 26px 26px }
    .art li { margin-bottom: 8px }
    .art h4 { font-family: var(--sans); font-size: 1rem; margin: 28px 0 10px; color: var(--text) }
    .tablewrap { overflow-x: auto; margin: 0 0 28px }
    .rt { width: 100%; border-collapse: collapse; font-family: var(--sans); font-size: 14px }
    .arithmatex { overflow-x: auto; overflow-y: hidden }
    div.arithmatex { margin: 0 0 26px; padding: 12px 0 }
    .katex { color: var(--text); font-size: 1.05em }
    .byline { font-family: var(--sans); font-size: 13px; color: var(--muted) }
    .refs li { font-family: var(--sans); font-size: 14px; line-height: 1.6 }
    .art .rt th { text-transform: none; letter-spacing: 0 }
    .art .rt th .katex { color: inherit; font-size: 1em }
    .art sub { font-size: .7em }
"""


def slug(text: str) -> str:
    """GitHub-style heading anchor (matches the links in the Markdown)."""
    text = re.sub(r"<[^>]+>", "", text).strip().lower()
    text = re.sub(r"[^\w\- ]", "", text)
    return text.replace(" ", "-")


def github_math_to_tex(text: str) -> str:
    """
    Convert GitHub's maths syntax (```math blocks and $`...`$ inline) into
    the $$...$$ / $...$ delimiters that pymdownx.arithmatex and KaTeX use.
    """
    text = re.sub(r"```math\n(.*?)```",
                  lambda m: "$$\n" + m.group(1).strip() + "\n$$", text, flags=re.S)
    return re.sub(r"\$`(.+?)`\$", lambda m: "$" + m.group(1) + "$", text)


def embed_images(body: str) -> str:
    def repl(m):
        alt, src = m.group(1), m.group(2)
        with open(os.path.join(ROOT, src), "rb") as f:
            data = base64.b64encode(f.read()).decode()
        return (f'<div class="fig"><img src="data:image/png;base64,{data}" '
                f'alt="{alt}" loading="lazy"></div>')
    body = re.sub(r'<p><img alt="([^"]*)" src="([^"]+)" ?/?></p>', repl, body)
    # caption paragraph:  <p><em>Figure N. text</em></p>
    body = re.sub(r'<p><em>(Figure \d+\.)\s*(.*?)</em></p>',
                  r'<p class="fig-cap"><strong>\1</strong> \2</p>', body, flags=re.S)
    return body


def number_headings(body: str):
    toc = []

    def repl(m):
        inner = m.group(2)
        mm = re.match(r"(\d+)\.\s*(.*)", inner)
        if not mm:
            return f'<h2 id="{slug(inner)}">{inner}</h2>'
        num, title = mm.groups()
        hid = slug(inner)
        toc.append((hid, title))
        return f'<h2 id="{hid}"><span class="sn">{int(num):02d}</span>{title}</h2>'
    body = re.sub(r'<h2( id="[^"]*")?>(.*?)</h2>', repl, body)
    return body, toc


def build() -> None:
    md_text = open(SRC, encoding="utf-8").read()
    lines = md_text.splitlines()
    title = lines[0].lstrip("# ").strip()
    # subtitle = first paragraph, byline = second paragraph
    paras = [p for p in "\n".join(lines[1:]).split("\n\n") if p.strip()]
    subtitle, byline = paras[0].strip(), paras[1].strip()
    rest = md_text.split(byline, 1)[1]
    rest = re.sub(r"## Contents\n.*?(?=\n## )", "", rest, count=1, flags=re.S)
    rest = github_math_to_tex(rest)

    conv = markdown.Markdown(extensions=["tables", "fenced_code", "pymdownx.arithmatex"],
                             extension_configs={"pymdownx.arithmatex": {"generic": True}})
    body = conv.convert(rest)
    body, toc = number_headings(body)
    body = re.sub(r'<h3>(.*?)</h3>', lambda m: f'<h3 id="{slug(m.group(1))}">{m.group(1)}</h3>', body)
    body = body.replace("<table>", '<div class="tablewrap"><table class="rt">').replace("</table>", "</table></div>")
    body = re.sub(r'<h2 id="references">References</h2>\s*<ol>',
                  '<h2 id="references">References</h2>\n<ol class="list refs">', body)
    body = embed_images(body)
    body = body.replace("<hr />", '<hr class="rule">')

    sub_html = markdown.markdown(subtitle)[3:-4]
    by_html = markdown.markdown(byline)[3:-4]
    toc_html = "\n".join(f'          <li><a href="#{hid}">{t}</a></li>' for hid, t in toc)
    style = open(os.path.join(HERE, "article_style.css"), encoding="utf-8").read()

    page = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width,initial-scale=1.0" />
  <title>{_html.escape(title)} &mdash; PipeSchrod</title>
  <meta name="description" content="{_html.escape(re.sub(r'[*`]', '', subtitle))}" />
  <link rel="stylesheet" href="{KATEX}/katex.min.css" />
  <style>
{style}
{EXTRA_CSS}
  </style>
</head>
<body>
  <div class="progress-bar" id="pb"></div>
  <div class="hero">
    <div class="container">
      <div class="hero-tag">Quantum Physics &middot; Matrix Methods &middot; Python &middot; PipeSchrod v1.2</div>
      <h1>Solving the <span>Schr&ouml;dinger Equation</span><br>with Matrix Methods</h1>
      <p class="sub">{sub_html}</p>
      <div class="hero-meta byline">{by_html}</div>
    </div>
  </div>
  <div class="art">
    <div class="container">
      <nav class="toc">
        <h3>Contents</h3>
        <ol>
{toc_html}
        </ol>
      </nav>
{body}
    </div>
  </div>
  <footer>
    <div class="container">PipeSchrod &middot;
      <a href="https://github.com/Yasser03/PipeSchrod">github.com/Yasser03/PipeSchrod</a> &middot;
      generated from <code>pipeschrod_medium_article.md</code></div>
  </footer>
  <script defer src="{KATEX}/katex.min.js"></script>
  <script defer src="{KATEX}/contrib/auto-render.min.js"
    onload="renderMathInElement(document.body, {{delimiters: [{{left: '\\\\[', right: '\\\\]', display: true}}, {{left: '\\\\(', right: '\\\\)', display: false}}], throwOnError: false}});"></script>
  <script>window.addEventListener("scroll", () => {{ const e = document.getElementById("pb"), d = document.documentElement; e.style.transform = "scaleX(" + (d.scrollTop / (d.scrollHeight - d.clientHeight)) + ")" }});</script>
</body>
</html>
"""
    with open(DST, "w", encoding="utf-8") as f:
        f.write(page)
    print(f"wrote {DST} ({len(page) / 1e6:.2f} MB), {len(toc)} sections")


if __name__ == "__main__":
    build()
