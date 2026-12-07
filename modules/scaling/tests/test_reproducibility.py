"""Deterministic regression checks; these are not independent scientific validation."""
import csv
import hashlib
import json
import math
import sys
import unittest
from datetime import date
from pathlib import Path
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from build_data import AS_OF, CALIBRATION, CURATED, HISTORICAL, decimal_year


def read_csv(name):
    with (ROOT/'data'/name).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))


class DataTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows=read_csv('plot_data.csv')
        cls.by_id={r['id']:r for r in cls.rows}
        cls.sources={r['source_id']:r for r in read_csv('sources.csv')}

    def test_row_counts_and_unique_ids(self):
        self.assertEqual(len(self.rows),66)
        self.assertEqual(len(self.by_id),66)
        self.assertEqual(sum(r['category']=='historical_digitized' for r in self.rows),52)
        self.assertEqual(sum(r['category']=='experimental_study' for r in self.rows),9)

    def test_positive_counts_and_asof(self):
        cutoff,_=decimal_year(AS_OF)
        for r in self.rows:
            self.assertGreater(float(r['count']),0)
            self.assertTrue(math.isfinite(float(r['count'])))
            self.assertLessEqual(float(r['year_decimal']),cutoff)

    def test_every_source_resolves(self):
        for r in self.rows:
            for sid in r['source_ids'].split(';'):
                self.assertIn(sid,self.sources)
                self.assertTrue(self.sources[sid]['url'].startswith('https://'))

    def test_digitized_coordinates_recompute(self):
        cal=json.loads((ROOT/'data/calibration.json').read_text())
        for rid,x,y,label in HISTORICAL:
            r=self.by_id[rid]
            self.assertAlmostEqual(float(r['year_decimal']),np.polyval(cal['pixel_to_year_coefficients'],x),places=8)
            expected=10**np.polyval(cal['pixel_to_log10_count_coefficients'],y)
            self.assertAlmostEqual(float(r['count'])/expected,1.0,places=10)
            self.assertLess(float(r['count_digitization_lower']),float(r['count']))
            self.assertGreater(float(r['count_digitization_upper']),float(r['count']))

    def test_original_and_working_frame_dimensions(self):
        cal=json.loads((ROOT/'data/calibration.json').read_text())
        with Image.open(ROOT/'source/original_figure.webp') as im:
            self.assertEqual(im.size,(cal['original_image_width'],cal['original_image_height']))
        self.assertEqual((cal['image_width'],cal['image_height']),(1792,862))

    def test_cellgemma_is_not_a_single_study_or_pretraining_only(self):
        r=self.by_id['M05']
        self.assertEqual(r['category'],'model_training_total_mixed')
        self.assertEqual(float(r['count']),564000000)
        self.assertEqual(r['qualifier'],'greater_than_headline')
        self.assertEqual(r['reference_date'],'2026-12-01')
        self.assertIn('bulk',r['notes'])

    def test_tahoe_is_not_duplicated(self):
        matches=[r for r in self.rows if 'Tahoe' in r['label']]
        self.assertEqual(len(matches),1)
        self.assertEqual(matches[0]['earlier_release'],'2025-02')
        self.assertIn('95.6 million',matches[0]['notes'])

    def test_date_precision_is_preserved(self):
        self.assertEqual(self.by_id['E08']['date_precision'],'month')
        self.assertEqual(self.by_id['M01']['reference_date'],'2023-05-31')
        for r in self.rows:
            if r['category']!='historical_digitized':
                yr,precision=decimal_year(r['reference_date'])
                self.assertAlmostEqual(float(r['year_decimal']),yr,places=9)
                self.assertEqual(r['date_precision'],precision)

    def test_rendered_variants_and_no_text_overlap(self):
        for variant,n in [('overview',66),('experimental',61)]:
            p=ROOT/'figures'/f'single_cell_scaling_2026_{variant}'
            with Image.open(p.with_suffix('.png')) as im:
                self.assertEqual(im.size,(7200,4050))
            self.assertTrue(p.with_suffix('.pdf').read_bytes().startswith(b'%PDF'))
            svg=p.with_suffix('.svg').read_text()
            self.assertIn('<text',svg)
            self.assertIn('CellGemma',svg)
            qc=json.loads((ROOT/'figures'/f'{variant}_render_qc.json').read_text())
            self.assertEqual(qc['data_points'],n)
            self.assertEqual(qc['annotation_text_overlaps'],[])

    def test_manifest_hashes(self):
        manifest=ROOT/'manifest.json'
        if not manifest.exists(): self.skipTest('Run build_report.py to create manifest first')
        data=json.loads(manifest.read_text())
        for rel,expected in data['sha256'].items():
            actual=hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()
            self.assertEqual(actual,expected,msg=rel)

if __name__=='__main__': unittest.main()
