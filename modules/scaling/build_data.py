#!/usr/bin/env python3
"""Regenerate plot_data.csv from frozen historical pixel centers and curated records.
No network access is performed. Historical coordinates are estimates, not exact
study sample sizes. All later records retain their original count qualifiers.
"""
from __future__ import annotations
import csv
import json
from datetime import date
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
AS_OF = '2026-12-06'

# Tick positions measured in the 1792 x 862 displayed working frame.
# The supplied native image is 2048 x 986; all ticks and centers share the
# same working frame, so calibration is internally consistent.
CALIBRATION = {
    'image_width': 1792, 'image_height': 862,
    'original_image_width': 2048, 'original_image_height': 986,
    'coordinate_frame': '1792 x 862 display-sized working frame; resize original to this frame before overlaying pixels',
    'x_tick_pixels': [267.5, 425.5, 583.0, 740.5, 898.0, 1055.5, 1213.0, 1370.5, 1528.0],
    'x_tick_years': list(range(2009, 2018)),
    'y_tick_pixels': [738.0, 684.5, 631.5, 578.0, 525.0, 472.0, 418.5],
    'y_tick_log10_counts': list(range(7)),
    'estimated_center_uncertainty_pixels': 2.5,
    'uncertainty_meaning': 'Illustrative digitization uncertainty only; not statistical confidence intervals.',
    'method': 'Manual visual selection of visible marker centers; least-squares affine calibration in year and log10(count). No OCR.'
}

# Each tuple is (id, center_x, center_y, label). No identity is invented for
# unlabeled circles. Partially overlapping circles remain separate records.
HISTORICAL = [
 ('H01',316,738,'Single-cell RNA-seq'),
 ('H02',474,656,''),
 ('H03',632,634,'STRT-seq'),
 ('H04',646,665,''),
 ('H05',831,632,'CEL-seq'),
 ('H06',830,680,'SMART-seq'),
 ('H07',858,699,''),
 ('H08',935,636,''),
 ('H09',935,684,''),
 ('H10',960,672,''),
 ('H11',974,626,''),
 ('H12',1027,640,'SMART-seq2'),
 ('H13',1029,634,'Fluidigm C1'),
 ('H14',1040,673,''),
 ('H15',1041,678,''),
 ('H16',1053,634,''),
 ('H17',1066,545,'MARS-seq'),
 ('H18',1066,615,''),
 ('H19',1106,598,''),
 ('H20',1119,563,''),
 ('H21',1121,586,''),
 ('H22',1198,597,''),
 ('H23',1225,513,'CytoSeq'),
 ('H24',1250,550,''),
 ('H25',1252,594,''),
 ('H26',1264,600,''),
 ('H27',1264,525,'inDrop'),
 ('H28',1263,486,'Drop-seq'),
 ('H29',1330,580,''),
 ('H30',1342,525,''),
 ('H31',1395,564,''),
 ('H32',1409,540,''),
 ('H33',1435,550,''),
 ('H34',1436,539,''),
 ('H35',1447,563,''),
 ('H36',1476,558,''),
 ('H37',1475,570,''),
 ('H38',1487,552,''),
 ('H39',1487,535,''),
 ('H40',1488,520,''),
 ('H41',1513,485,''),
 ('H42',1515,474,''),
 ('H43',1514,453,'10x Genomics'),
 ('H44',1528,448,''),
 ('H45',1528,535,''),
 ('H46',1528,570,''),
 ('H47',1541,542,''),
 ('H48',1542,467,'SPLiT-seq'),
 ('H49',1542,491,'sci-RNA-seq'),
 ('H50',1553,497,'DroNc-seq'),
 ('H51',1554,555,'Seq-Well'),
 ('H52',1553,570,''),
]

# Curated observations: count is the plotted number, with a separate qualifier.
# Dates refer to the cited version, NOT necessarily the earliest disclosure.
CURATED = [
 dict(id='E01', label='Mouse Cell Atlas', authors='Han et al.', reference_date='2018-02-22', date_basis='journal issue date', count=400000, qualifier='greater_than', unit='single cells', category='experimental_study', count_definition='Reported cells analyzed across major mouse organs; headline lower bound.', technology='Microwell-seq', source_ids='S01', notes='The source reports more than 400,000; 400,000 is plotted as the reported threshold, not an exact count.'),
 dict(id='E02', label='Mouse organogenesis', authors='Cao et al.', reference_date='2019-02-20', date_basis='journal online publication', count=2058652, qualifier='exact_reported', unit='single-cell transcriptomes', category='experimental_study', count_definition='Transcriptomes subjected to downstream Louvain clustering and t-SNE after filtering.', technology='sci-RNA-seq3', source_ids='S02', notes='The paper also reports 2,072,011 initial profiles; the plotted count is the downstream analysis set.'),
 dict(id='E03', label='sci-Plex', authors='Srivatsan et al.', reference_date='2020-01-03', date_basis='journal issue date', count=650000, qualifier='approximately', unit='single-cell transcriptomes', category='experimental_study', count_definition='Reported chemical-screen transcriptomes across approximately 5,000 independent samples.', technology='sci-Plex', source_ids='S03', notes='Journal online publication was in December 2019; this figure uses the cited 2020 issue date.'),
 dict(id='E04', label='Human fetal atlas', authors='Cao et al.', reference_date='2020-11-13', date_basis='journal publication', count=4062980, qualifier='exact_reported', unit='single-cell / single-nucleus profiles', category='experimental_study', count_definition='Human gene-expression profiles retained after filtering, from 112 fetal tissue samples.', technology='sci-RNA-seq3', source_ids='S04', notes='The study collected 121 samples initially; count and sample denominator refer to the retained set.'),
 dict(id='E05', label='Genome-scale Perturb-seq', authors='Replogle et al.', reference_date='2022-06-09', date_basis='journal online publication', count=2500000, qualifier='greater_than', unit='human cells', category='experimental_study', count_definition='Cells profiled across genome-scale CRISPR-interference screens.', technology='Perturb-seq', source_ids='S05', notes='The source reports greater than 2.5 million; the plotted value is a threshold, not an exact total.'),
 dict(id='E06', label='Adult human brain', authors='Siletti et al.', reference_date='2023-10-13', date_basis='journal issue date', count=3369219, qualifier='exact_reported', unit='single nuclei', category='experimental_study', count_definition='Complete transcriptomic dataset size reported in the authors\' accompanying code repository.', technology='10x single-nucleus RNA-seq', source_ids='S06;S06b', notes='Count from the author repository; publication date from the journal record.'),
 dict(id='E07', label='Mouse prenatal atlas', authors='Qiu et al.', reference_date='2024-02-14', date_basis='journal online publication', count=12400000, qualifier='rounded_reported', unit='single nuclei', category='experimental_study', count_definition='Reported nuclei profiled from 83 precisely staged embryos.', technology='Optimized combinatorial indexing', source_ids='S07', notes='A preprint appeared in 2023. Only the 2024 journal version is plotted; the same dataset is not counted twice.'),
 dict(id='E08', label='PBMC cytokine atlas', authors='Parse / Seelig collaboration', reference_date='2025-12', date_basis='preprint month; midpoint used for plotting', count=10000000, qualifier='approximately', unit='single-cell profiles', category='experimental_study', count_definition='Approximately 10 million blood immune-cell profiles across donors and cytokine treatments.', technology='Combinatorial barcoding', source_ids='S08;S08b', notes='Month-level date only. December midpoint is a plotting convention, not an asserted publication day. Source describes nearly 10 million cells; no exact count is claimed.'),
 dict(id='E09', label='Tahoe-100M', authors='Zhang et al.', reference_date='2026-09-17', date_basis='journal issue date', count=100648790, qualifier='exact_reported', unit='single-cell profiles', category='experimental_study', count_definition='Released experimental atlas cell count in the Arc Institute repository.', technology='Mosaic pooling + combinatorial barcoding', source_ids='S09;S09b', notes='Dataset and preprint were public in 2025; this point uses the 2026 Cell publication. It is not newly generated in 2026, and is plotted only once. The released-repository count is distinct from the 95.6 million cells passing the final journal paper filters; the latter is not the plotted denominator.', earlier_release='2025-02'),
 dict(id='M01', label='Geneformer', authors='Theodoris et al.', reference_date='2023-05-31', date_basis='journal online publication', count=30000000, qualifier='approximately', unit='single-cell transcriptomes', category='model_pretraining_corpus', count_definition='Original Geneformer pretraining corpus, aggregated from multiple studies.', technology='Transformer pretraining', source_ids='S10', notes='Original 2023 version only, not a later Geneformer update. Corpus size is not a single experimental study; corpus overlap is not deduplicated across models.'),
 dict(id='M02', label='scGPT', authors='Cui et al.', reference_date='2024-02-26', date_basis='journal online publication', count=33000000, qualifier='greater_than', unit='single-cell profiles', category='model_pretraining_corpus', count_definition='Reported pretraining repository spanning more than 33 million cells.', technology='Generative pretrained transformer', source_ids='S11', notes='Reported threshold, not exact count. A 2023 preprint preceded the cited 2024 journal version.'),
 dict(id='M03', label='scFoundation', authors='Hao et al.', reference_date='2024-06-06', date_basis='journal online publication', count=50000000, qualifier='greater_than', unit='human single-cell transcriptomic profiles', category='model_pretraining_corpus', count_definition='Reported pretraining corpus containing more than 50 million human profiles.', technology='Large-scale transcriptomic pretraining', source_ids='S12', notes='Cell/profile count, not the model\'s 100 million parameters. Earlier preprint and code releases are not plotted as additional datasets.'),
 dict(id='M04', label='C2S-Scale', authors='van Dijk lab and collaborators', reference_date='2025-04-17', date_basis='author-reported preprint/model release', count=57000000, qualifier='greater_than', unit='human and mouse single-cell profiles', category='model_pretraining_corpus', count_definition='Author-reported training corpus from CELLxGENE and the Human Cell Atlas.', technology='Cell2Sentence / Pythia and Gemma family', source_ids='S13;S13b', notes='More than 57 million cells as stated by the authors; not generated cell sentences, model parameters, or tokens.'),
 dict(id='M05', label='CellGemma', authors='Google DeepMind and collaborators', reference_date='2026-12-01', date_basis='official model/report release', count=564000000, qualifier='greater_than_headline', unit='reported transcriptomic training profiles', category='model_training_total_mixed', count_definition='Authors\' headline aggregate scale across the CellGemma training datasets; NOT a single experiment and NOT a pretraining-only count.', technology='Gene-native Gemma / perturbation prediction', source_ids='S14;S14b;S14c', notes='The abstract/blog say more than 564 million cell profiles/states. Methods M.2.1 specifies a combined collection of single-cell and bulk profiles. Retain this as a headline training-scale quantity, not a verified count of unique single cells or independent observations. No cross-corpus deduplication is claimed.'),
]

SOURCES = [
 ('S00','Svensson, Vento-Tormo and Teichmann (2018), Figure 1 / user-supplied image','https://www.nature.com/articles/nprot.2017.149','10.1038/nprot.2017.149','User-supplied image is the numerical basis for reconstructed 2009-2017 points. Supplementary spreadsheet could not be retrieved.'),
 ('S01','Han et al. Mapping the Mouse Cell Atlas by Microwell-Seq. Cell (2018).','https://www.sciencedirect.com/science/article/pii/S0092867418301168','10.1016/j.cell.2018.02.001','Abstract reports >400,000 cells.'),
 ('S02','Cao et al. The single-cell transcriptional landscape of mammalian organogenesis. Nature (2019).','https://pmc.ncbi.nlm.nih.gov/articles/PMC6434952/','10.1038/s41586-019-0969-x','Results report 2,058,652 transcriptomes for clustering.'),
 ('S03','Srivatsan et al. Massively multiplex chemical transcriptomics at single-cell resolution. Science (2020).','https://pmc.ncbi.nlm.nih.gov/articles/PMC7289078/','10.1126/science.aax6234','Abstract reports approximately 650,000 transcriptomes; January 2020 issue.'),
 ('S04','Cao et al. A human cell atlas of fetal gene expression. Science (2020).','https://pmc.ncbi.nlm.nih.gov/articles/PMC7780123/','10.1126/science.aba7721','Results report 4,062,980 retained human profiles.'),
 ('S05','Replogle et al. Mapping information-rich genotype-phenotype landscapes with genome-scale Perturb-seq. Cell (2022).','https://pmc.ncbi.nlm.nih.gov/articles/PMC9380471/','10.1016/j.cell.2022.05.013','Summary reports >2.5 million human cells; online June 9, 2022.'),
 ('S06','Siletti et al. Transcriptomic diversity of cell types across the adult human brain. Science (2023).','https://pubmed.ncbi.nlm.nih.gov/37824663/','10.1126/science.add7046','Journal record gives October 13, 2023.'),
 ('S06b','Siletti et al. Author code/data repository.','https://github.com/linnarsson-lab/adult-human-brain','','Authors report 3,369,219 cells in the complete dataset; study uses single nuclei.'),
 ('S07','Qiu et al. A single-cell time-lapse of mouse prenatal development from gastrula to birth. Nature (2024).','https://www.nature.com/articles/s41586-024-07069-w','10.1038/s41586-024-07069-w','Abstract reports 12.4 million nuclei; online February 14, 2024.'),
 ('S08','A single-cell cytokine dictionary of human peripheral blood. bioRxiv (2025).','https://www.biorxiv.org/content/10.64898/2025.12.12.693897v1','10.64898/2025.12.12.693897','December 2025 preprint; use month-level precision.'),
 ('S08b','BIIE. A Comprehensive Human Cytokine Dictionary (December 19, 2025).','https://immune.engineering/newsroom/news/first-publication-from-the-seelig-group-at-biie','','Investigators describe nearly 10 million cells from 12 donors and 90 cytokines.'),
 ('S09','Zhang et al. Tahoe-100M: Mapping drug-induced molecular phenotypes at single-cell resolution. Cell (2026).','https://www.sciencedirect.com/science/article/pii/S0092867426010081','10.1016/j.cell.2026.08.035','September 17, 2026 journal issue; earlier 2025 release noted separately. Final paper data availability describes 95.6M cells passing full filters, distinct from the plotted released-repository count.'),
 ('S09b','Arc Institute. Tahoe-100M dataset README.','https://github.com/ArcInstitute/arc-virtual-cell-atlas/blob/main/tahoe-100M/README.md','','Repository reports a cell count of 100,648,790.'),
 ('S10','Theodoris et al. Transfer learning enables predictions in network biology. Nature (2023).','https://www.nature.com/articles/s41586-023-06139-9','10.1038/s41586-023-06139-9','Abstract reports approximately 30 million pretraining transcriptomes; online May 31, 2023.'),
 ('S11','Cui et al. scGPT: toward building a foundation model for single-cell multi-omics using generative AI. Nature Methods (2024).','https://www.nature.com/articles/s41592-024-02201-0','10.1038/s41592-024-02201-0','Abstract reports >33 million cells; online February 26, 2024.'),
 ('S12','Hao et al. Large-scale foundation model on single-cell transcriptomics. Nature Methods (2024).','https://doi.org/10.1038/s41592-024-02305-7','10.1038/s41592-024-02305-7','Abstract reports >50 million profiles; online June 6, 2024.'),
 ('S13','Cell2Sentence / C2S-Scale author repository.','https://github.com/vandijklab/cell2sentence','10.1101/2025.04.14.648850','Authors date the C2S-Scale preprint release April 17, 2025 and describe >57 million training cells.'),
 ('S13b','C2S-Scale-Pythia-1b-pt author model card.','https://huggingface.co/vandijklab/C2S-Scale-Pythia-1b-pt','','Model card reports training on over 57 million human and mouse cells.'),
 ('S14','Google DeepMind. CellGemma launch announcement (December 1, 2026).','https://blog.google/innovation-and-ai/models-and-research/google-deepmind/cellgemma/','','Official announcement provides release date and >564 million cell-state headline.'),
 ('S14b','Wang et al. Predicting Transcriptional Responses to Diverse Perturbations with CellGemma (2026).','https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf','','Abstract and Methods M.2.1 distinguish headline scale and combined single-cell/bulk datasets. Parsed text inspected; PDF screenshot request failed. No table values extracted.'),
 ('S14c','Google DeepMind. CellGemma model card.','https://gemma.ai/models/cellgemma/model-card/','','Training-data section explicitly includes bulk LINCS L1000 alongside single-cell corpora and screens.'),
]

def decimal_year(value: str) -> tuple[float, str]:
    """Respect stated date precision. Month-only values use the calendar midpoint."""
    if len(value) == 7:
        year, month = map(int, value.split('-'))
        start = date(year, month, 1)
        end = date(year + (month == 12), month % 12 + 1, 1)
        day_of_year = (start - date(year, 1, 1)).days + (end - start).days / 2
        return year + day_of_year / (date(year+1,1,1)-date(year,1,1)).days, 'month'
    d = date.fromisoformat(value)
    return d.year + (d-date(d.year,1,1)).days / (date(d.year+1,1,1)-date(d.year,1,1)).days, 'day'


def build() -> list[dict]:
    data_dir = ROOT / 'data'
    data_dir.mkdir(exist_ok=True)
    xfit = np.polyfit(CALIBRATION['x_tick_pixels'], CALIBRATION['x_tick_years'], 1)
    yfit = np.polyfit(CALIBRATION['y_tick_pixels'], CALIBRATION['y_tick_log10_counts'], 1)
    CALIBRATION['pixel_to_year_coefficients'] = xfit.tolist()
    CALIBRATION['pixel_to_log10_count_coefficients'] = yfit.tolist()
    rows = []
    for rid, x, y, label in HISTORICAL:
        count = float(10 ** np.polyval(yfit,y))
        rows.append(dict(id=rid,label=label,authors='As labeled in supplied figure' if label else '',reference_date='',date_basis='source-figure x coordinate',date_precision='digitized',year_decimal=float(np.polyval(xfit,x)),count=count,qualifier='digitized_approximation',unit='source figure: single cells in study',category='historical_digitized',count_definition='Reconstructed marker height in supplied image; not a verified exact study total.',technology=label,source_ids='S00',source_type='user_supplied_image',pixel_x=x,pixel_y=y,count_digitization_lower=float(10**np.polyval(yfit,y+2.5)),count_digitization_upper=float(10**np.polyval(yfit,y-2.5)),notes='Approximate center; original source labels preserved. Unlabeled markers are not assigned study identities.',earlier_release='',accessed=AS_OF))
    for record in CURATED:
        row = record.copy()
        row['year_decimal'], row['date_precision'] = decimal_year(row['reference_date'])
        row.update(source_type='primary_report_or_author_resource',pixel_x='',pixel_y='',count_digitization_lower='',count_digitization_upper='',accessed=AS_OF)
        row.setdefault('earlier_release','')
        rows.append(row)
    fields=list(rows[0])
    with (data_dir/'plot_data.csv').open('w',newline='',encoding='utf-8') as fh:
        w=csv.DictWriter(fh,fieldnames=fields);w.writeheader();w.writerows(rows)
    with (data_dir/'historical_pixels.csv').open('w',newline='',encoding='utf-8') as fh:
        w=csv.writer(fh);w.writerow(['id','pixel_x','pixel_y','label']);w.writerows(HISTORICAL)
    (data_dir/'calibration.json').write_text(json.dumps(CALIBRATION,indent=2)+'\n',encoding='utf-8')
    (data_dir/'curated_records.json').write_text(json.dumps(CURATED,indent=2)+'\n',encoding='utf-8')
    with (data_dir/'sources.csv').open('w',newline='',encoding='utf-8') as fh:
        w=csv.writer(fh);w.writerow(['source_id','citation','url','doi','evidence_note','accessed']);w.writerows([[*s,AS_OF] for s in SOURCES])
    print(f'Wrote {len(rows)} observations: {len(HISTORICAL)} digitized, {len(CURATED)} curated.')
    return rows

if __name__=='__main__':
    build()
