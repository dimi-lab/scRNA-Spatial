#!/usr/bin/env python3
"""Create an offline HTML data browser and a checksum manifest. No network calls."""
from pathlib import Path
import csv
import hashlib
import html
import importlib.metadata
import json
import platform

ROOT=Path(__file__).resolve().parent
AS_OF='2026-12-06'


def read_csv(name):
    with (ROOT/'data'/name).open(encoding='utf-8') as f: return list(csv.DictReader(f))


def main():
    rows=read_csv('plot_data.csv')
    sources={r['source_id']:r for r in read_csv('sources.csv')}
    esc=html.escape
    body=[]
    cols=['id','label','reference_date','date_basis','count','qualifier','unit','category','count_definition','notes']
    for r in rows:
        cells=[]
        for c in cols:
            val=r[c]
            if c=='label' and not val: val='Unlabeled historical marker'
            if c=='reference_date' and not val: val=f'{float(r["year_decimal"]):.3f} (digitized)'
            if c=='count': val=f'{float(val):,.3f}'.rstrip('0').rstrip('.')
            cells.append('<td>'+esc(val)+'</td>')
        links=[]
        for sid in r['source_ids'].split(';'):
            s=sources[sid]
            links.append(f'<a href="{esc(s["url"],quote=True)}" title="{esc(s["citation"],quote=True)}">{esc(sid)}</a>')
        cells.append('<td>'+', '.join(links)+'</td>')
        body.append('<tr>'+''.join(cells)+'</tr>')
    refs=''.join(f'<li id="{esc(sid)}"><strong>{esc(sid)}</strong> {esc(s["citation"])} <a href="{esc(s["url"],quote=True)}">Source</a><br><small>{esc(s["evidence_note"])}</small></li>' for sid,s in sources.items())
    headers=''.join('<th>'+esc(c.replace('_',' '))+'</th>' for c in cols+['sources'])
    doc='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Single-cell transcriptomics, 2009-2026</title>
<style>body{font:16px/1.5 system-ui,sans-serif;margin:32px;max-width:1800px}h1{margin-bottom:0}figure{margin:25px 0}img{max-width:100%;height:auto}nav a{margin-right:20px}.note{border-left:4px solid;padding:10px 20px;margin:20px 0}.table-wrap{overflow:auto;max-height:70vh}table{border-collapse:collapse;font-size:13px;min-width:1700px}th,td{padding:10px;text-align:left;border-bottom:1px solid;vertical-align:top}input{font:inherit;padding:10px;width:500px;max-width:90%}li{margin:12px 0}summary{cursor:pointer;font-size:20px;font-weight:bold}</style>
<h1>Single-cell transcriptomics, 2009-2026</h1><p>Frozen evidence snapshot: 6 December 2026. Offline figures, source-linked data, and reproducible code.</p>
<nav><a href="README.md">Methods and limitations</a><a href="data/plot_data.csv">Plot data (CSV)</a><a href="data/sources.csv">Sources (CSV)</a><a href="make_figure.py">Plotting code</a><a href="manifest.json">Provenance</a></nav>
<div class="note"><strong>Counts are not interchangeable.</strong> Experimental circles represent individual studies. Model diamonds and the CellGemma star represent aggregated training data. CellGemma's &gt;564M headline includes single-cell and bulk profiles across training datasets; it is not one experiment, a pretraining-only total, or a verified unique-cell count. Historical points are digitized estimates, not original numerical data.</div>
<figure><img src="figures/single_cell_scaling_2026_overview_preview.png" alt="Overview timeline separating experimental studies and aggregated model-training corpora"><figcaption><a href="figures/single_cell_scaling_2026_overview.png">300-dpi PNG</a> | <a href="figures/single_cell_scaling_2026_overview.svg">Editable SVG</a> | <a href="figures/single_cell_scaling_2026_overview.pdf">Vector PDF</a></figcaption></figure>
<details><summary>Experimental-only companion</summary><figure><img src="figures/single_cell_scaling_2026_experimental_preview.png" alt="Experimental-only timeline with CellGemma as contextual annotation"><figcaption><a href="figures/single_cell_scaling_2026_experimental.png">300-dpi PNG</a> | <a href="figures/single_cell_scaling_2026_experimental.svg">SVG</a> | <a href="figures/single_cell_scaling_2026_experimental.pdf">PDF</a></figcaption></figure></details>
<details><summary>Historical digitization audit</summary><p>Centers overlaid on the 1792 x 862 working frame. The original native image is 2048 x 986; see calibration.json.</p><img src="figures/digitization_audit.png" alt="Historical marker centers overlaid on the original figure"></details>
<h2>Source-linked observations</h2><p>Search by method, year, category, count definition, or source ID. Exact numeric and date fields are retained in the CSV.</p><input id="query" type="search" placeholder="Search all observations" aria-label="Search observations"><p id="nrows"></p><div class="table-wrap"><table id="data"><thead><tr>HEADERS</tr></thead><tbody>BODY</tbody></table></div><h2>Source registry</h2><ol>REFS</ol>
<script>const q=document.getElementById('query');const rows=[...document.querySelectorAll('#data tbody tr')];function filter(){let n=0;for(const r of rows){const show=r.textContent.toLowerCase().includes(q.value.toLowerCase());r.hidden=!show;if(show)n++;}document.getElementById('nrows').textContent=n+' of '+rows.length+' observations shown';}q.addEventListener('input',filter);filter();</script></html>'''
    (ROOT/'index.html').write_text(doc.replace('HEADERS',headers).replace('BODY',''.join(body)).replace('REFS',refs),encoding='utf-8')
    hashes={}
    for p in sorted(ROOT.rglob('*')):
        if not p.is_file() or '__pycache__' in p.parts or p.name in ('manifest.json','test_results.txt'): continue
        hashes[p.relative_to(ROOT).as_posix()]=hashlib.sha256(p.read_bytes()).hexdigest()
    manifest={
      'artifact':'single_cell_scaling_2026','version':'1.0.0','as_of':AS_OF,
      'python_version':platform.python_version(),
      'dependencies':{name:importlib.metadata.version(name) for name in ['matplotlib','numpy','Pillow']},
      'observation_counts':{'all':66,'historical_digitized':52,'new_experimental':9,'model_corpora':5},
      'source_count':len(sources),'network_required_for_reproduction':False,
      'historical_basis':'User-supplied raster image; manual display-frame digitization, not original supplementary numerical data.',
      'cellgemma_scope':'Headline total across training datasets; includes single-cell and bulk profiles. Not one experiment or pretraining only.',
      'date_policy':'Cited version-specific publication/release dates, not a uniform earliest-public-availability timeline.',
      'source_retrieval_limitations':'Original supplementary spreadsheet unavailable. CellGemma PDF screenshots failed; only parsed text and official HTML used, no PDF table values.',
      'sha256':hashes}
    (ROOT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    print(f'Created offline report; manifest covers {len(hashes)} files and {len(sources)} sources.')

if __name__=='__main__': main()
