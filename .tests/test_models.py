"""common/models.smk (docs/models.md): models from the configuration and a models file, model_defaults, the arguments a
rule passes to its engine, and a standard target that does not depend on any of it. Snakemake dry runs."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import yaml

ROOT = Path(__file__).resolve().parents[1]
SNAKEFILE = '''configfile: "config.yaml"
include: {models!r}

rule standard:
    output: "standard.txt"
    shell: "touch {{output}}"

rule de:
    output: "de/{{model}}.tsv"
    params: args=lambda wildcards: model_args(wildcards.model)
    shell: "engine {{params.args:q}} --output {{output}}"

rule analysis_all:
    input: lambda wildcards: expand("de/{{model}}.tsv", model=get_models())
'''
DEFAULTS = {'condition': 'Sample_Group', 'method': 'limma-voom', 'normalization': 'tmmwsp', 'alpha': 0.05}


class Models(unittest.TestCase):
    def run_snakemake(self, target, config, models_file=None):
        tmp = tempfile.TemporaryDirectory(prefix='models-')
        self.addCleanup(tmp.cleanup)
        work = Path(tmp.name)
        (work / 'Snakefile').write_text(SNAKEFILE.format(models=str(ROOT / 'common' / 'models.smk')))
        (work / 'config.yaml').write_text(yaml.safe_dump(config))
        if models_file is not None:
            (work / 'models.yaml').write_text(models_file)
        env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
        env.update(TMPDIR=str(work), XDG_CACHE_HOME=str(work / '.cache'))
        run = subprocess.run([str(Path(sys.executable).with_name('snakemake')), '-n', '-p', '--cores', '1', target],
                             cwd=work, env=env, capture_output=True, text=True, timeout=120)
        return run.returncode, run.stdout + run.stderr

    def commands(self, output):
        prefix = 'Shell command: '
        return sorted(line.strip()[len(prefix):] for line in output.splitlines() if line.strip().startswith(prefix + 'engine '))

    def test_models_from_the_configuration_and_the_file_over_the_defaults(self):
        config = {'model_defaults': DEFAULTS, 'models_file': 'models.yaml',
                  'models': {'treated_vs_control': {'ref_level': 'control', 'block': 'subject'}}}
        models = ('dose:\n'
                  '  condition: dose\n'
                  '  ref_level: "0"\n'
                  '  contrasts: ["(low + high)/2 - control", "high - low"]\n'
                  '  covariates: [batch, sex]\n'
                  '  formula: ~ batch + sex + dose\n'
                  "  subset: tissue == 'liver'\n"
                  '  exclude: []\n'
                  '  alpha: null\n'
                  '  robust: true\n')
        code, output = self.run_snakemake('analysis_all', config, models)
        self.assertEqual(code, 0, output)
        self.maxDiff = None
        self.assertEqual(self.commands(output), sorted([
            "engine --condition=dose '--contrasts=(low + high)/2 - control,high - low' --covariates=batch,sex "
            "'--formula=~ batch + sex + dose' --method=limma-voom --normalization=tmmwsp --ref_level=0 --robust=true "
            "'--subset=tissue == '\"'\"'liver'\"'\"'' --output de/dose.tsv",
            "engine --alpha=0.05 --block=subject --condition=Sample_Group --method=limma-voom --normalization=tmmwsp "
            "--ref_level=control --output de/treated_vs_control.tsv"]))

    def test_the_standard_target_does_not_read_the_models(self):
        for config, models in (({'models_file': 'missing.yaml'}, None),
                               ({'models_file': 'models.yaml', 'models': {'a': {'ref_level': 'x'}}}, 'a:\n  ref_level: y\n'),
                               ({'models': ['a'], 'model_defaults': 'tmm'}, None)):
            code, output = self.run_snakemake('standard', config, models)
            self.assertEqual(code, 0, output)
            self.assertIn('touch standard.txt', output)

    def test_errors_name_the_model_and_the_source(self):
        cases = [
            ({'models_file': 'missing.yaml'}, None, 'models_file: missing.yaml does not exist'),
            ({'models_file': 'models.yaml', 'models': {'a': {'ref_level': 'x'}, 'b': {}}}, 'a:\n  ref_level: y\nb: {}\nc: {}\n',
             'models a, b defined both in models: of the configuration and in models.yaml (models_file): keep one'),
            ({'models_file': 'models.yaml'}, '- a\n', 'models_file: models.yaml must map model names to models, not list'),
            ({'models': ['a']}, None, 'models: must map model names to models, not list'),
            ({'models': {'a/b': {}}}, None, "model name 'a/b': start with a letter or digit"),
            ({'models': {'a': 'treated'}}, None, 'model a: a model maps keys to values, not str'),
            ({'models': {'a': {'filter': {'min_count': 10}}}}, None, 'model a: filter is a mapping; model keys are flat'),
            ({'models': {'a': {'contrasts': ['b - a', None]}}}, None, 'model a: contrasts must be a list of values, not of None'),
            ({'models': {'a': {'exclude': ['S1,S2']}}}, None, "model a: exclude: 'S1,S2' holds a comma"),
            ({'models': {'a': {'ref level': 'x'}}}, None, "model a: key 'ref level': start with a letter"),
            ({'models': {'a': {}}, 'model_defaults': ['tmm']}, None, 'model_defaults: must map keys to values, not list'),
        ]
        for config, models, message in cases:
            code, output = self.run_snakemake('analysis_all', config, models)
            self.assertNotEqual(code, 0, message)
            self.assertIn(message, output)
        code, output = self.run_snakemake('de/b.tsv', {'models': {'a': {}}})
        self.assertNotEqual(code, 0, output)
        self.assertIn('no model b (models: a)', output)

    def test_the_smallrna_defaults(self):
        with open(ROOT / 'smallrna' / 'smallrna.config') as fh:
            defaults = yaml.safe_load(fh)['model_defaults']
        self.assertEqual(defaults, {'condition': 'Sample_Group', 'method': 'limma-voom', 'normalization': 'tmmwsp',
                                    'filter': 'filterByExpr', 'alpha': 0.05, 'adjust': 'BH'})


if __name__ == '__main__':
    unittest.main()
