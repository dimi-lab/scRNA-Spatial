#!/usr/bin/env python3
"""Render the frozen, source-linked single-cell scaling dataset without network access.

The overview intentionally juxtaposes different count definitions using different
marker shapes. The experimental variant does not plot model corpora quantitatively.
No data are extrapolated, jittered, summed, or fitted to a growth curve.
"""
from __future__ import annotations

import argparse
import csv
import json
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import patches, transforms
from matplotlib.lines import Line2D
from matplotlib.path import Path as MplPath
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent
FIXED_TIME = datetime(2026, 12, 6, tzinfo=timezone.utc)
# Typography and output settings only; no custom color palette or style.
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 12,
    'svg.fonttype': 'none', 'svg.hashsalt': 'single_cell_scaling_2026_v1',
    'pdf.fonttype': 42, 'axes.unicode_minus': False,
})

# Label positions, not data. Kept separately so data edits never imply label edits.
LABELS = {
    'H01': ('Single-cell\nRNA-seq', 2009.15, 26, 'center'),
    'H03': ('STRT-seq', 2010.75, 550, 'center'),
    'H05': ('CEL-seq', 2012.05, 1800, 'center'),
    'H06': ('SMART-seq', 2011.90, 3.0, 'center'),
    'H12': ('SMART-seq2', 2014.05, 6, 'left'),
    'H13': ('Fluidigm C1', 2013.20, 680, 'center'),
    'H17': ('MARS-seq', 2013.35, 28000, 'center'),
    'H23': ('CytoSeq', 2014.62, 165000, 'center'),
    'H27': ('inDrop', 2015.30, 1650, 'center'),
    'H28': ('Drop-seq', 2015.28, 780000, 'center'),
    'H43': ('10x Genomics', 2016.25, 3400000, 'center'),
    'H48': ('SPLiT-seq', 2017.65, 920000, 'center'),
    'H49': ('sci-RNA-seq', 2017.75, 90000, 'center'),
    'H50': ('DroNc-seq', 2017.77, 13000, 'center'),
    'H51': ('Seq-Well', 2017.65, 1200, 'center'),
    'E01': ('Mouse Cell Atlas\n>400,000 cells', 2018.02, 10000000, 'center'),
    'E02': ('Mouse organogenesis\n2.06M cells', 2019.48, 45000000, 'center'),
    'E03': ('sci-Plex\n~650,000 cells', 2019.75, 75000, 'center'),
    'E04': ('Human fetal atlas\n4.06M profiles', 2020.90, 13500000, 'center'),
    'E05': ('Genome-scale Perturb-seq\n>2.5M cells', 2021.87, 260000, 'center'),
    'E06': ('Adult human brain\n3.37M nuclei', 2023.58, 180000, 'center'),
    'E07': ('Mouse prenatal atlas\n12.4M nuclei', 2023.02, 6500000, 'center'),
    'E08': ('PBMC cytokine atlas\n~10M cells', 2025.28, 1200000, 'center'),
    'E09': ('Tahoe-100M\n100.65M released profiles', 2026.37, 42000000, 'center'),
    'M01': ('Geneformer\n~30M', 2021.65, 180000000, 'center'),
    'M02': ('scGPT\n>33M', 2023.00, 75000000, 'center'),
    'M03': ('scFoundation\n>50M', 2024.00, 240000000, 'center'),
    'M04': ('C2S-Scale\n>57M', 2024.45, 1100000000, 'center'),
    'M05': ('CellGemma (DeepMind)\n>564M training profiles*\n1 December 2026', 2027.20, 1400000000, 'right'),
}


def load_data(path: Path) -> list[dict]:
    with path.open(encoding='utf-8', newline='') as handle:
        rows = list(csv.DictReader(handle))
    required = {'id', 'label', 'category', 'year_decimal', 'count', 'source_ids'}
    if not rows or not required <= set(rows[0]):
        raise ValueError(f'{path} is empty or missing required columns: {required}')
    seen = set()
    for row in rows:
        if row['id'] in seen:
            raise ValueError(f'Duplicate observation ID: {row["id"]}')
        seen.add(row['id'])
        row['year_decimal'] = float(row['year_decimal'])
        row['count'] = float(row['count'])
        if not np.isfinite(row['count']) or row['count'] <= 0:
            raise ValueError(f'Invalid count for {row["id"]}')
        if row['year_decimal'] > 2026 + 340/365:
            raise ValueError(f'Observation exceeds the 6 December 2026 snapshot: {row["id"]}')
    return rows


def draw_icon(fig, kind: int, x: float, y: float, w: float = .048, h: float = .054):
    """Simple vector schematics, not copied artwork or biological micrographs."""
    tr = transforms.Affine2D().scale(w, h).translate(x-w/2, y-h/2) + fig.transFigure
    def shape(patch):
        patch.set_transform(tr)
        patch.set_fill(False)
        patch.set_linewidth(1.25)
        fig.add_artist(patch)
    def line(xs, ys, **kw):
        fig.add_artist(Line2D(xs, ys, transform=tr, linewidth=1.25, **kw))
    def circ(cx, cy, radius=.09):
        shape(patches.Circle((cx, cy), radius))
    if kind == 0:
        shape(patches.Polygon([[.35,.84],[.70,.84],[.58,.08],[.46,.08]], closed=True))
        shape(patches.Ellipse((.525,.84), .35, .13))
        line([.65,.84,.98],[.90,1.05,1.05])
        line([.4,.64],[.58,.58])
    elif kind == 1:
        shape(patches.FancyBboxPatch((.08,.08), .84,.84, boxstyle='round,pad=0.03'))
        for xx in [.25,.5,.75]:
            for yy in [.25,.5,.75]: circ(xx,yy,.085)
    elif kind == 2:
        verts = [(.02,.5),(.28,.5),(.28,.88),(.72,.88),(.72,.50),(.98,.50),(.72,.50),(.72,.12),(.28,.12),(.28,.5)]
        shape(patches.PathPatch(MplPath(verts)))
        line([.02,.4,.4,.6,.6,.98],[.4,.4,.76,.76,.4,.4])
    elif kind == 3:
        shape(patches.Rectangle((.18,.15),.64,.79))
        shape(patches.Rectangle((.31,.50),.38,.26))
        for xx in [.36,.50,.64]: line([xx,xx],[.50,.33])
        shape(patches.Rectangle((.10,.04),.80,.10))
        for xx in [.3,.5,.7]: circ(xx,.22,.055)
    elif kind == 4:
        line([.0,1],[.12,.12]); line([.0,1],[.88,.88])
        circ(.50,.50,.30); circ(.57,.53,.055)
        shape(patches.Arc((0,.5),.35,.65, theta1=270, theta2=90))
    elif kind == 5:
        for xx in [.06,.37,.68]:
            for yy in [.06,.37,.68]: shape(patches.Rectangle((xx,yy),.26,.26))
        circ(.50,.50,.095); circ(.53,.53,.025)
    elif kind == 6:
        for cx,cy in [(.30,.36),(.64,.37),(.48,.70)]:
            circ(cx,cy,.24)
            for dx,dy in [(-.08,-.06),(.08,-.04),(0,.09)]:
                for k in range(3): line([cx+dx+k*.025]*2,[cy+dy-.035,cy+dy+.035])
    elif kind == 7:
        for off in [.13,.065,0]:
            shape(patches.Rectangle((.09+off,.10+off),.70,.62))
        for xx in [.23,.43,.63]:
            for yy in [.27,.48]: circ(xx,yy,.055)
    else:
        layers = [[(.14,yy) for yy in [.2,.5,.8]],[(.5,yy) for yy in [.1,.35,.65,.9]],[(.86,yy) for yy in [.3,.7]]]
        for a,b in zip(layers,layers[1:]):
            for u in a:
                for v in b: line([u[0],v[0]],[u[1],v[1]],alpha=.35)
        for layer in layers:
            for xx,yy in layer: circ(xx,yy,.055)


def technology_header(fig):
    fig.text(.028,.893,'a',fontsize=19,fontweight='bold')
    fig.text(.060,.896,'Experimental technologies and computational reuse',fontsize=13,fontweight='bold')
    names = ['Manual','Multiplexing','Integrated fluidic\ncircuits','Liquid-handling\nrobotics','Nanodroplets','Picowells','In situ\nbarcoding','Large-scale atlases\nand screens','Foundation\nmodels']
    refs = ['Tang et al. 2009','Islam et al. 2011','Brennecke et al. 2013','Jaitin et al. 2014','Klein / Macosko 2015','Bose et al. 2015','Cao / Rosenberg 2017','Selected studies\n2018-2026','Selected models\n2023-2026']
    for i,(x,n,r) in enumerate(zip(np.linspace(.09,.927,9),names,refs)):
        fig.text(x,.866,n,ha='center',va='top',fontsize=11.5,linespacing=1.15)
        draw_icon(fig,i,float(x),.803)
        fig.text(x,.765,r,ha='center',va='top',fontsize=10.2,linespacing=1.2)
    fig.add_artist(Line2D([.06,.970],[.727,.727],transform=fig.transFigure,linewidth=.7,alpha=.25))


def add_points(ax, rows, category, marker, size, label, **kwargs):
    rr = [r for r in rows if r['category'] == category]
    if not rr: return None
    return ax.scatter([r['year_decimal'] for r in rr], [r['count'] for r in rr],
                      marker=marker,s=size,label=label,zorder=4,**kwargs)


def render(rows: list[dict], out: Path, variant: str, dpi: int):
    overview = variant == 'overview'
    fig = plt.figure(figsize=(24,13.5),layout=None)
    fig.text(.060,.961,'Single-cell transcriptomics, 2009-2026',fontsize=27,fontweight='bold',va='top')
    subtitle = ('Experimental study scale and aggregated model-training corpora' if overview else
                'Experimental study scale; model-training corpora shown only as context')
    fig.text(.060,.924,subtitle,fontsize=15)
    fig.text(.970,.925,'Evidence snapshot: 6 December 2026',fontsize=11,ha='right')
    technology_header(fig)
    fig.text(.028,.695,'b',fontsize=19,fontweight='bold')
    fig.text(.060,.698,'Selected milestones on a logarithmic scale',fontsize=13,fontweight='bold')
    ax = fig.add_axes([.075,.195,.895,.450])
    ax.set_yscale('log')
    ax.set_xlim(2008.75,2027.50)
    ax.set_ylim(.48,3.5e9)
    ax.set_xticks(range(2009,2027))
    yticks = [10**i for i in range(10)]
    ax.set_yticks(yticks, ['1','10','100','1,000','10,000','100,000','1M','10M','100M','1B'])
    ax.minorticks_off()
    ax.tick_params(axis='both',labelsize=11,length=5,pad=7)
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',which='major',alpha=.17,linewidth=.6)
    ax.set_axisbelow(True)
    ax.set_xlabel('Publication or model-release year (version-specific; see data)',fontsize=13,labelpad=14)
    ylabel = 'Reported profiles per study or training corpus' if overview else 'Single cells / nuclei profiled in an experimental study'
    ax.set_ylabel(ylabel,fontsize=13,labelpad=12)
    history = [r for r in rows if r['category'] == 'historical_digitized']
    # Line2D fillstyle='none' retains visible default-cycle marker outlines;
    # scatter(facecolors='none') without an edge color can render invisibly.
    ax.plot([r['year_decimal'] for r in history], [r['count'] for r in history],
            linestyle='None', marker='o', markersize=6.3, fillstyle='none',
            markeredgewidth=1.1, alpha=.70, zorder=4,
            label='2009-2017 studies (digitized)')
    study = add_points(ax,rows,'experimental_study','o',83,
                      '2018-2026 experimental studies',linewidths=.8)
    if overview:
        add_points(ax,rows,'model_pretraining_corpus','D',84,
                   'Aggregated model-pretraining corpora',linewidths=.8)
        add_points(ax,rows,'model_training_total_mixed','*',280,
                   'CellGemma: total training profiles*',linewidths=.8)
    handles,labels = ax.get_legend_handles_labels()
    fig.legend(handles,labels,loc='center left',bbox_to_anchor=(.066,.668),
               ncol=4 if overview else 2,frameon=False,fontsize=10.8,
               handletextpad=.65,columnspacing=2.0)
    annotations = []
    for row in rows:
        key = row['id']
        if key not in LABELS or (not overview and key.startswith('M')): continue
        text,x,y,ha = LABELS[key]
        if not overview:
            overrides = {'E02':(2019.48,35000000),'E07':(2023.65,65000000),'E09':(2026.50,520000000)}
            if key in overrides: x,y = overrides[key]
        anno = ax.annotate(text,xy=(row['year_decimal'],row['count']),xytext=(x,y),
                           textcoords='data',ha=ha,va='center',fontsize=11 if not key.startswith('M') else 11.3,
                           fontweight='bold' if key == 'M05' else 'normal',linespacing=1.17,
                           arrowprops={'arrowstyle':'-','linewidth':.70,'alpha':.65,'shrinkA':4,'shrinkB':5},
                           zorder=6)
        annotations.append((key,anno))
    # Low-density lower-right region carries the essential scope distinction.
    ax.text(2019.55,3500,'HOW TO READ THE COUNTS',fontsize=11,fontweight='bold',va='top')
    note = ('Circles describe individual experimental studies.\n'
            'Diamonds and the star describe reuse of aggregated datasets,\n'
            'not the number of cells newly measured in one experiment.\n\n'
            '*CellGemma: >564M reported training profiles across datasets;\n'
            'the methods include single-cell and bulk transcriptomic profiles.\n'
            'This is not a pretraining-only or verified unique-cell total.') if overview else (
            'Only experimental studies contribute quantitative points here.\n'
            'CellGemma (Google DeepMind; 1 December 2026) reports\n'
            '>564M training profiles across aggregated datasets.\n'
            'Its methods include single-cell and bulk transcriptomic profiles.\n'
            'That corpus is not a single experiment and is not plotted on this axis.')
    ax.text(2019.55,1400,note,fontsize=11.2,va='top',linespacing=1.5)
    fig.text(.075,.108,
             'Historical circles are approximate reconstructions of the supplied 2009-2017 figure; newer points are primary-source additions. No growth curve or extrapolation is fitted.',
             fontsize=10.5)
    fig.text(.075,.083,
             'Counts retain reported qualifiers (> or ~). M = million; B = billion. Corpora can overlap with each other and with experimental datasets; counts must not be summed.',
             fontsize=10.5)
    fig.text(.075,.058,
             'Tahoe-100M was public in 2025 and is positioned at its 2026 journal publication. Historical basis: Svensson et al., Nature Protocols (2018), doi:10.1038/nprot.2017.149.',
             fontsize=10.5)
    fig.text(.075,.033,
             'Reproducibility: data/plot_data.csv + data/sources.csv + make_figure.py. Selected milestones, not an exhaustive survey. Schematic icons are redrawn programmatically.',
             fontsize=10.5)
    # Text-only bounding boxes support a deterministic overlap audit.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    bboxes=[]
    for key,a in annotations:
        bb=matplotlib.text.Text.get_window_extent(a,renderer)
        bboxes.append((key,bb))
    overlaps=[]
    for i,(ka,ba) in enumerate(bboxes):
        for kb,bb in bboxes[i+1:]:
            if ba.overlaps(bb): overlaps.append([ka,kb])
    report={'variant':variant,'annotation_text_overlaps':overlaps,
            'data_points':len(rows) if overview else sum(r['category'] in ('historical_digitized','experimental_study') for r in rows),
            'size_inches':list(fig.get_size_inches()),'dpi':dpi}
    (out/f'{variant}_render_qc.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    stem=out/f'single_cell_scaling_2026_{variant}'
    fig.savefig(stem.with_suffix('.png'),dpi=dpi,metadata={'Software':'Matplotlib; make_figure.py; frozen 2026-12-06 data'})
    fig.savefig(stem.with_suffix('.svg'),metadata={'Date':FIXED_TIME.isoformat(),'Creator':'make_figure.py','Description':subtitle})
    fig.savefig(stem.with_suffix('.pdf'),metadata={'CreationDate':FIXED_TIME,'ModDate':FIXED_TIME,'Creator':'make_figure.py','Title':'Single-cell transcriptomics, 2009-2026'})
    fig.savefig(out/f'{stem.name}_preview.png',dpi=100)
    plt.close(fig)
    print(f'{variant}: {report["data_points"]} points; text-label overlaps: {overlaps}')


def digitization_audit(out: Path):
    img=Image.open(ROOT/'source/original_figure.webp')
    calibration=json.loads((ROOT/'data/calibration.json').read_text())
    img=img.resize((calibration['image_width'],calibration['image_height']), Image.Resampling.LANCZOS)
    with (ROOT/'data/historical_pixels.csv').open(encoding='utf-8') as f:
        data=list(csv.DictReader(f))
    fig=plt.figure(figsize=(17.92,8.62))
    ax=fig.add_axes([0,0,1,1]); ax.imshow(img); ax.set_axis_off()
    x=[float(r['pixel_x']) for r in data]; y=[float(r['pixel_y']) for r in data]
    ax.scatter(x,y,marker='+',s=55,linewidths=1.3)
    # Detailed IDs are in the CSV. Labeling all 52 would obscure overlapping rings.
    for r in data:
        if r['label']:
            ax.annotate(r['id'],(float(r['pixel_x']),float(r['pixel_y'])),xytext=(-9,11),
                        textcoords='offset points',fontsize=8,fontweight='bold')
    fig.savefig(out/'digitization_audit.png',dpi=160)
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,default=ROOT/'data/plot_data.csv')
    p.add_argument('--outdir',type=Path,default=ROOT/'figures')
    p.add_argument('--variant',choices=['overview','experimental','all'],default='all')
    p.add_argument('--dpi',type=int,default=300)
    args=p.parse_args()
    if args.dpi < 72 or args.dpi > 1200: p.error('--dpi must be between 72 and 1200')
    args.outdir.mkdir(parents=True,exist_ok=True)
    rows=load_data(args.data)
    for v in (['overview','experimental'] if args.variant=='all' else [args.variant]):
        render(rows,args.outdir,v,args.dpi)
    digitization_audit(args.outdir)

if __name__=='__main__': main()
