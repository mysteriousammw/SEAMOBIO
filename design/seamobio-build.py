#!/usr/bin/env python3
"""Build the SEAMOBIO design canvas boards from shared CSS, shared header/footer and per-page bodies.
Usage: python3 build.py            (builds every page)
       python3 build.py Main Home  (builds only the named pages)
"""
import json, pathlib, sys

SRC = pathlib.Path(__file__).parent
OUT = SRC / 'build'   # output folder, created next to this script
OUT.mkdir(exist_ok=True)

FONTS = ('https://fonts.googleapis.com/css2?family=Bricolage+Grotesque:opsz,wght@12..96,500..700'
         '&family=Instrument+Sans:wght@400..600&family=JetBrains+Mono:wght@400..500&display=swap')

# file -> (title, description, preview width, preview height, nav key)
PAGES = {
    'Home': ('SEAMOBIO: online sequence analysis, alignment, phylogeny and variant calling',
             'Free online platform for biological sequence analysis. Upload sequences, select analyses such as multiple sequence alignment, maximum-likelihood phylogeny, variant calling and structure prediction, and receive a reproducible report by email.',
             1360, 2300, 'home'),
    'Main': ('Submit sequences for analysis | SEAMOBIO',
             'Upload nucleotide or protein sequences, select analyses and start a server-side job. Results are emailed as a single-use link.',
             1360, 3000, 'submit'),
    'Progress': ('Analysis in progress | SEAMOBIO',
                 'Step-by-step status and estimated time remaining for a SEAMOBIO job.',
                 1360, 980, 'none'),
    'Results': ('Results | SEAMOBIO',
                'Alignment, phylogenetic tree, variants and protein structure for a completed SEAMOBIO job.',
                1360, 3000, 'none'),
    'FindJob': ('Find a job | SEAMOBIO',
                'Request a new single-use results link for a SEAMOBIO job by its job ID.',
                1360, 1250, 'find'),
    'Tools': ('Tools and versions | SEAMOBIO',
              'Open-source tools, deployed versions and references behind each SEAMOBIO analysis.',
              1360, 1500, 'tools'),
    'Cite': ('How to cite SEAMOBIO | SEAMOBIO',
             'Citation for SEAMOBIO and references for the tools used in each analysis.',
             1360, 1700, 'cite'),
    'Help': ('Help and frequently asked questions | SEAMOBIO',
             'Answers about inputs, privacy, retention, links and reproducibility on SEAMOBIO.',
             1360, 1750, 'help'),
    'Email': ('Results email | SEAMOBIO',
              'The notification email that carries the single-use results link.',
              760, 1000, 'none'),
}

NAV = [('submit', 'Main', 'New analysis'), ('find', 'FindJob', 'Find a job'),
       ('tools', 'Tools', 'Tools and versions'), ('cite', 'Cite', 'How to cite'), ('help', 'Help', 'Help')]


def header(cur):
    links = '\n'.join(
        '<a href="%s.dc.html"%s>%s</a>' % (f, ' aria-current="page"' if k == cur else '', label)
        for k, f, label in NAV)
    return f'''<a class="skip" href="#main">Skip to main content</a>
<header class="site-header">
<a class="brand" href="Home.dc.html" aria-label="SEAMOBIO, home">
<span class="mark" aria-hidden="true"><i style="background: var(--a)"></i><i style="background: var(--c)"></i><i style="background: var(--g)"></i><i style="background: var(--t)"></i></span>
SEAMOBIO
</a>
<nav class="site-nav" aria-label="Main">
{links}
</nav>
</header>'''


FOOTER = '''<footer class="site-footer">
<span>SEAMOBIO: Sequence Analysis and Molecular Bioinformatics. Free for research use.</span>
<span class="links">
<a href="Help.dc.html">Privacy</a>
<a href="#">Source code</a>
<a href="Help.dc.html">Contact</a>
</span>
</footer>'''


def build(name):
    title, desc, w, h, cur = PAGES[name]
    body = (SRC / 'pages' / (name + '.html')).read_text()
    body = body.replace('@@HEADER@@', header(cur)).replace('@@FOOTER@@', FOOTER)
    script_path = SRC / 'pages' / (name + '.js')
    logic = script_path.read_text() if script_path.exists() else 'class Component extends DCLogic {\nrenderVals() {\nreturn {};\n}\n}'
    props = json.dumps({'$preview': {'width': w, 'height': h}}, separators=(',', ':'))
    css = (SRC / 'base.css').read_text()
    html = f'''<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<meta name="description" content="{desc}">
<script src="./support.js"></script>
</head>
<body>
<x-dc>
<helmet>
<link rel="stylesheet" href="{FONTS}">
<style>
{css}
</style>
</helmet>
<div class="sb">
{body}
</div>
</x-dc>
<script type="text/x-dc" data-dc-script data-props='{props}'>
{logic}
</script>
</body>
</html>
'''
    assert '{{{' not in html
    (OUT / (name + '.dc.html')).write_text(html)
    print('built', name + '.dc.html', len(html), 'bytes')


if __name__ == '__main__':
    names = sys.argv[1:] or [n for n in PAGES if (SRC / 'pages' / (n + '.html')).exists()]
    for n in names:
        build(n)
