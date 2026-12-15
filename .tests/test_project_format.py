"""The parser used by project.smk runs before defaults can coerce keys."""
from pathlib import Path
import runpy
import tempfile
import unittest

from configmaker.project_format import read_project, write_samples

ROOT = Path(__file__).resolve().parents[1]
sample_info = runpy.run_path(str(ROOT / 'scripts/create_sampleinfo.py'))['sample_info']
fragment_integer = runpy.run_path(str(ROOT / 'rnaseq/rules/quant/fragment.py'))['fragment_integer']


class ProjectFormat(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.sheet = Path(workspace.name) / 'samples.tsv'
        self.config = {
            'project_format': 1, 'read_geometry': [75],
            'samples': {sid: {'read_sets': [{'reads': {'R1': {'path': sid + '.fq.gz'}}}]}
                        for sid in ('1', '001')},
        }
        self.sheet.write_text('Sample_ID\tNote\tFlowcell_ID\tSrc_Sample_ID\tBatch\n'
                              '001\t"α ""quoted""\tvalue"\tA\tone\t010\n1\t\tB\tone\ttrue\n')

    def test_standalone_unknown_origin_and_annotation_projection(self):
        rows = read_project(self.config, self.sheet)
        self.assertEqual(list(rows), ['001', '1'])
        write_samples(self.sheet, sample_info(rows))
        self.assertEqual(self.sheet.read_text(), 'Sample_ID\tNote\tSrc_Sample_ID\tBatch\n'
                         '001\t"α ""quoted""\tvalue"\tone\t010\n1\t\tone\ttrue\n')

    def test_invalid_table(self):
        for text in ('', 'Name\n001\n', 'Sample_ID\tSample_ID\n001\t001\n',
                     'Sample_ID\n001\n001\n', 'Sample_ID\n \n', 'Sample_ID\n1\n',
                     'Sample_ID\n1\ttoo many\n', 'Sample_ID\n"unclosed\n'):
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.sheet.write_text(text)
                read_project(self.config, self.sheet)

    def test_versions_and_keys(self):
        for value in (True, 1.0, '1', None, 2):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, 'project_format'):
                read_project(dict(self.config, project_format=value), self.sheet)
        samples = self.config['samples']
        samples[1] = samples.pop('1')
        with self.assertRaisesRegex(ValueError, 'Quote numeric'):
            read_project(self.config, self.sheet)

    def test_malformed_read_sets(self):
        sample = self.config['samples']['001']
        for reads in ([], {}, [{'reads': {}}], [{'reads': {'R1': {'path': '../outside'}}}],
                      [{'reads': {'R1': {'path': '1.fq.gz'}}}]):
            with self.subTest(reads=reads), self.assertRaisesRegex(ValueError, '001'):
                sample['read_sets'] = reads
                read_project(self.config, self.sheet)

    def test_fragment_conversion_at_use_only(self):
        for field in ('Fragment_Length', 'Fragment_SD'):
            for value, expected in (('200', 200), ('', 180), ('20.0', 20)):
                self.assertEqual(fragment_integer({'Sample_ID': '001', field: value}, field, 180), expected)
            row = {'Sample_ID': '001', field: '<5'}
            with self.assertRaisesRegex(ValueError, '001.*' + field + '.*<5'):
                fragment_integer(row, field, 180)
            self.assertEqual(row[field], '<5')
