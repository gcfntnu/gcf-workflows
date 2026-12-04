"""common/models.smk (docs/models.md): models from the configuration and a models file, an analysis's defaults file, the
arguments a rule passes to its engine, reruns, and a standard target that does not depend on any of it. Snakemake 9.7.1
runs of a small Snakefile."""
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
    params: args=lambda wildcards: model_args(wildcards.model, "defaults.yaml", reserved=["output"])
    shell: "echo engine {{params.args:q}} --output {{output}} > {{output}}"

rule de_all:
    input: lambda wildcards: expand("de/{{model}}.tsv", model=get_models())
'''
DEFAULTS = 'condition: Sample_Group\nmethod: limma-voom\nnormalization: tmmwsp\nalpha: 0.05\n'


class Models(unittest.TestCase):
    def workdir(self, config, models_file=None, defaults=DEFAULTS):
        tmp = tempfile.TemporaryDirectory(prefix='models-')
        self.addCleanup(tmp.cleanup)
        work = Path(tmp.name)
        (work / 'Snakefile').write_text(SNAKEFILE.format(models=str(ROOT / 'common' / 'models.smk')))
        (work / 'config.yaml').write_text(yaml.safe_dump(config))
        if models_file is not None:
            (work / 'models.yaml').write_text(models_file)
        if defaults is not None:
            (work / 'defaults.yaml').write_text(defaults)
        return work

    def snakemake(self, work, target, dry=True):
        env = {k: v for k, v in os.environ.items() if not k.startswith('GCF_')}
        env.update(TMPDIR=str(work), XDG_CACHE_HOME=str(work / '.cache'))
        command = [str(Path(sys.executable).with_name('snakemake')), '-p', '--cores', '1', target] + (['-n'] if dry else [])
        run = subprocess.run(command, cwd=work, env=env, capture_output=True, text=True, timeout=120)
        return run.returncode, run.stdout + run.stderr

    def run_snakemake(self, target, config, models_file=None, defaults=DEFAULTS):
        return self.snakemake(self.workdir(config, models_file, defaults), target)

    def commands(self, output):
        prefix = 'Shell command: echo '
        return sorted(line.strip()[len(prefix):] for line in output.splitlines() if line.strip().startswith(prefix + 'engine '))

    def test_models_from_the_configuration_and_the_file_over_the_defaults(self):
        config = {'models_file': 'models.yaml', 'models': {'treated_vs_control': {'ref_level': 'control', 'block': 'subject'}}}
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
        code, output = self.run_snakemake('de_all', config, models)
        self.assertEqual(code, 0, output)
        self.maxDiff = None
        self.assertEqual(self.commands(output), sorted([
            "engine --condition=dose '--contrasts=(low + high)/2 - control,high - low' --covariates=batch,sex "
            "'--formula=~ batch + sex + dose' --method=limma-voom --normalization=tmmwsp --ref_level=0 --robust=true "
            "'--subset=tissue == '\"'\"'liver'\"'\"'' --output de/dose.tsv > de/dose.tsv",
            "engine --alpha=0.05 --block=subject --condition=Sample_Group --method=limma-voom --normalization=tmmwsp "
            "--ref_level=control --output de/treated_vs_control.tsv > de/treated_vs_control.tsv"]))

    def test_the_standard_target_does_not_read_the_models(self):
        for config, models, defaults in (({'models_file': 'missing.yaml'}, None, None),
                                         ({'models_file': 'models.yaml', 'models': {'a': {'ref_level': 'x'}}}, 'a:\n  ref_level: y\n', '[tmm]\n'),
                                         ({'models': ['a'], 'models_file': ['b']}, None, DEFAULTS)):
            code, output = self.run_snakemake('standard', config, models, defaults)
            self.assertEqual(code, 0, output)
            self.assertIn('touch standard.txt', output)

    def test_a_changed_model_reruns_and_a_reordered_one_does_not(self):
        work = self.workdir({'models_file': 'models.yaml'}, 'a:\n  ref_level: control\n  block: subject\n')
        code, output = self.snakemake(work, 'de_all', dry=False)
        self.assertEqual(code, 0, output)
        (work / 'models.yaml').write_text('a:\n  block: subject\n  ref_level: control\n')
        code, output = self.snakemake(work, 'de_all')
        self.assertIn('Nothing to be done', output)
        (work / 'models.yaml').write_text('a:\n  block: subject\n  ref_level: control\n  alpha: 0.01\n')
        code, output = self.snakemake(work, 'de_all')
        self.assertIn('rule de:', output)
        self.assertIn('Params have changed since last execution', output)

    def test_yaml_merge_keys_with_explicit_overrides(self):
        models = 'base: &base\n  ref_level: control\n  block: subject\npaired:\n  <<: *base\n  block: pair\n'
        code, output = self.run_snakemake('de/paired.tsv', {'models_file': 'models.yaml'}, models)
        self.assertEqual(code, 0, output)
        self.assertEqual(self.commands(output), ['engine --alpha=0.05 --block=pair --condition=Sample_Group --method=limma-voom '
                                                 '--normalization=tmmwsp --ref_level=control --output de/paired.tsv > de/paired.tsv'])
        code, output = self.run_snakemake('de_all', {'models_file': 'models.yaml'}, models + '  block: twice\n')
        self.assertNotEqual(code, 0, output)
        self.assertIn("models.yaml: line 7: 'block' is defined twice", output)

    def test_errors_name_the_model_and_the_source(self):
        cases = [
            ({'models_file': 'missing.yaml'}, None, DEFAULTS, 'models_file: missing.yaml: No such file or directory'),
            ({'models_file': ['b']}, None, DEFAULTS, "models_file must be a file name, not ['b']"),
            ({'models_file': 'models.yaml', 'models': {'a': {'ref_level': 'x'}, 'b': {}}}, 'a:\n  ref_level: y\nb: {}\nc: {}\n', DEFAULTS,
             'models a, b defined both in models: of the configuration and in models.yaml (models_file): keep one'),
            ({'models_file': 'models.yaml'}, 'a:\n  ref_level: x\nb: {}\na:\n  ref_level: y\n', DEFAULTS, "models.yaml: line 4: 'a' is defined twice"),
            ({'models_file': 'models.yaml'}, '- a\n', DEFAULTS, 'models_file: models.yaml must be a mapping, not list'),
            ({'models_file': 'models.yaml'}, '1:\n  ref_level: x\n', DEFAULTS, 'model name 1 is read as int: quote it'),
            ({'models_file': 'models.yaml'}, 'no:\n  ref_level: x\n', DEFAULTS, 'model name False is read as bool: quote it'),
            ({'models': ['a']}, None, DEFAULTS, 'models: must map model names to models, not list'),
            ({'models': {'a/b': {}}}, None, DEFAULTS, "model name 'a/b': start with a letter or digit"),
            ({'models': {'a\n': {}}}, None, DEFAULTS, "model name 'a\\n': start with a letter or digit"),
            ({'models': {'a': 'treated'}}, None, DEFAULTS, 'model a: a model maps keys to values, not str'),
            ({'models': {'a': {'filter': {'min_count': 10}}}}, None, DEFAULTS, 'model a: filter is a mapping; model keys are flat'),
            ({'models': {'a': {'contrasts': ['b - a', None]}}}, None, DEFAULTS, 'model a: contrasts must be a list of values, not of None'),
            ({'models': {'a': {'exclude': ['S1,S2']}}}, None, DEFAULTS, "model a: exclude: 'S1,S2' holds a comma"),
            ({'models': {'a': {'ref level': 'x'}}}, None, DEFAULTS, "model a: key 'ref level': start with a letter"),
            ({'models': {'a': {'output': '/elsewhere/a.tsv'}}}, None, DEFAULTS, 'model a: output is set by the rule itself, not by a model'),
            ({'models_file': 'models.yaml'}, 'a:\n  formula: >\n    ~ batch +\n    dose\n', DEFAULTS,
             "model a: formula: '~ batch + dose\\n' holds a line break or another control character; write it on one line"),
            ({'models': {'a': {}}}, None, '[tmm]\n', 'the analysis defaults: defaults.yaml must be a mapping, not list'),
            ({'models': {'a': {}}}, None, None, 'the analysis defaults: defaults.yaml: No such file or directory'),
            ({'models_file': 'models.yaml'}, '[]\n', DEFAULTS, 'models_file: models.yaml must be a mapping, not list'),
            ({'models': {'a': {}}}, None, 'false\n', 'the analysis defaults: defaults.yaml must be a mapping, not bool'),
            ({'models': []}, None, DEFAULTS, 'models: must map model names to models, not list'),
            ({'models_file': 'models.yaml'}, 'a:\n  exclude: !!set {S1: null}\n', DEFAULTS, "model a: exclude: YAML reads {'S1'} as a set"),
            ({'models_file': 'models.yaml'}, 'a:\n  ref_level: 2026-01-31\n', DEFAULTS,
             'model a: ref_level: YAML reads datetime.date(2026, 1, 31) as a date; give text (quoted if need be)'),
            ({'models_file': 'models.yaml'}, 'a:\n  formula: "~ batch\\u2028+ dose"\n', DEFAULTS,
             'holds a line break or another control character'),
            ({'models_file': 'models.yaml'}, 'a:\n  exclude: ["S1\\x85"]\n', DEFAULTS, 'holds a line break or another control character'),
        ]
        for config, models, defaults, message in cases:
            code, output = self.run_snakemake('de_all', config, models, defaults)
            self.assertNotEqual(code, 0, message)
            self.assertIn(message, output)
        work = self.workdir({'models_file': 'models'})
        (work / 'models').mkdir()
        code, output = self.snakemake(work, 'de_all')
        self.assertNotEqual(code, 0, output)
        self.assertIn('models_file: models: Is a directory', output)
        code, output = self.run_snakemake('de/b.tsv', {'models': {'a': {}}})
        self.assertNotEqual(code, 0, output)
        self.assertIn('no model b (models: a)', output)


if __name__ == '__main__':
    unittest.main()
