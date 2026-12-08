#-*- mode:snakemake -*-
"""Differential isomiR usage on a benchmark evaluation (#567; usage.py): the DE analysis's usage model (#566) on each
row's object and composition, with the analysis entry's scripts and images (docker.config), not the entry itself.
Per row (each official route the evaluation scores, and `truth`), in benchmark/usage/<row>/: groups.tsv, the samples'
Sample_Group in the object (usage_groups.py, `scanpy` image), which evaluate --usage checks against samples.tsv, with
row.md5 (usage_groups.py, the object, groups.tsv and a route's export/mir_features.tsv, whose accessions evaluate maps
the parents by; the row's fits take it as an input, so a new table runs them again). Per row and composition (isomir,
canonical), in benchmark/usage/<row>/<composition>/:
- the representation: representation.py on the route's object (quant/<route>/<route>.h5mu) in the `scanpy` image; for
  the truth, usage_truth.py writes the truth object and both representations from truth/classes.tsv;
- de.R --type=usage with the model `benchmark.py evaluate` wrote (benchmark/usage/model.tsv), in the `r-analysis`
  image: components.tsv, parents.tsv, volcano.pdf and record.json.
Per row, in benchmark/usage/<row>/abundance/ (#697): de.R --type=isomir, the isomiR abundance model, on the row's
`isomir` representation, with the same model fields but its own type: results.tsv, volcano.pdf and record.json.
Each step then writes an MD5 record (md5sum's format) of the code it ran and the files it wrote, which `evaluate
--usage` checks with de.R's record.json against the current inputs, objects and code.

Run in the evaluated project after `benchmark.py evaluate` has written benchmark/usage/, with the same container
settings as the project's `quant_all` (the repository must be visible in the containers):

    snakemake -s <repo>/smallrna/benchmark/usage.smk -d <project> --use-apptainer --cores 4

then score the results with `benchmark.py evaluate --project <project> --usage` (with --de when the project's DE is
scored too: each evaluate writes metrics.tsv anew).
"""
from pathlib import Path
import sys

import yaml
from snakemake.exceptions import WorkflowError

HERE = Path(str(workflow.current_basedir))
sys.path.insert(0, str(HERE))
import usage as usage_step  # noqa: E402

IMAGES = yaml.safe_load((HERE.parents[1] / 'docker.config').read_text())['docker']
USAGE = 'benchmark/' + usage_step.FOLDER
for name in (usage_step.MODEL, usage_step.ROWS, usage_step.CLASSES):
    if not Path(USAGE, name).is_file():
        raise WorkflowError('{} not found in {}: run `benchmark.py evaluate` in the project first; for a dataset with synthetic.usage '
                            'it writes the inputs of the usage step'.format(Path(USAGE, name), Path.cwd()))
try:
    MODEL_FIELDS = usage_step.read_fields(Path(USAGE, usage_step.MODEL).read_text())
    ROW_TABLE = usage_step.read_fields(Path(USAGE, usage_step.ROWS).read_text(), usage_step.ROW_COLUMNS)
    OBJECTS = {row: obj for row, obj, _ in ROW_TABLE}
    FEATURES = {row: features for row, _, features in ROW_TABLE}
except ValueError as error:
    raise WorkflowError('{}: {}; run `benchmark.py evaluate` again'.format(USAGE, error))
# the routes' objects carry the samples' groups from the project's sample table, which prepare writes for a usage
# declaration (#567); a project prepared before it has none, and de.R would stop on every route
TABLE = Path('pep', 'sample_table.csv')
if not TABLE.is_file() or usage_step.GROUP_COLUMN not in TABLE.read_text().splitlines()[0].split(','):
    raise WorkflowError('{} has no column {}: the routes\' objects have no groups to test; prepare the project again from its '
                        'declaration'.format(Path.cwd() / TABLE, usage_step.GROUP_COLUMN))
ROUTES = [row for row in OBJECTS if row != usage_step.TRUTH]
ROWS = '|'.join(OBJECTS)
CODE = [str(p) for p in usage_step.REPRESENTATION_FILES]
ENGINE = [str(p) for p in usage_step.ENGINE_FILES]


rule all:  # every output of every job: Snakemake does not rerun a job for a missing output nobody requests
    input:
        expand(USAGE + '/{row}/{composition}/{name}', row=list(OBJECTS), composition=usage_step.COMPOSITIONS,
               name=usage_step.OUTPUTS + ('volcano.pdf', usage_step.RESULTS_RECORD, usage_step.REPRESENTATION_RECORD)),
        expand(USAGE + '/{row}/{name}', row=list(OBJECTS), name=(usage_step.GROUPS, usage_step.ROW_RECORD)),
        expand(USAGE + '/{row}/{fit}/{name}', row=list(OBJECTS), fit=usage_step.ABUNDANCE,
               name=usage_step.ABUNDANCE_OUTPUTS + ('volcano.pdf', usage_step.RESULTS_RECORD)),
        [USAGE + '/' + usage_step.TRUTH_RECORD] if usage_step.TRUTH in OBJECTS else []


rule benchmark_usage_groups:
    input:
        object = lambda wildcards: OBJECTS[wildcards.row],
        features = lambda wildcards: [FEATURES[wildcards.row]] if FEATURES[wildcards.row] else [],
        script = str(usage_step.GROUPS_SCRIPT)  # an edit writes the groups again
    output:
        groups = USAGE + '/{row}/' + usage_step.GROUPS,
        record = USAGE + '/{row}/' + usage_step.ROW_RECORD
    params:
        script = str(usage_step.GROUPS_SCRIPT)
    threads: 1
    resources:
        mem_mb = 4000
    log:
        USAGE + '/{row}/groups.log'
    wildcard_constraints:
        row = ROWS
    container:
        'docker://' + IMAGES['scanpy']
    shell:
        'python {params.script:q} --object={input.object:q} --output={output.groups:q} > {log:q} 2>&1 '
        '&& md5sum {params.script:q} {input.object:q} {output.groups:q} {input.features:q} > {output.record:q}'


rule benchmark_usage_representation:
    input:
        object = lambda wildcards: OBJECTS[wildcards.route],
        code = CODE  # representation.py and the modules it imports: an edit builds the representation again
    output:
        representation = USAGE + '/{route}/{composition}/' + usage_step.REPRESENTATION,
        record = USAGE + '/{route}/{composition}/' + usage_step.REPRESENTATION_RECORD
    params:
        script = CODE[0]
    threads: 1
    resources:
        mem_mb = 4000
    log:
        USAGE + '/{route}/{composition}/representation.log'
    wildcard_constraints:
        route = '|'.join(ROUTES) or '^$',
        composition = '|'.join(usage_step.COMPOSITIONS)
    container:
        'docker://' + IMAGES['scanpy']
    shell:
        'python {params.script:q} --object={input.object:q} --composition={wildcards.composition:q} --output={output.representation:q} > {log:q} 2>&1 '
        '&& md5sum {input.code:q} {output.representation:q} > {output.record:q}'


rule benchmark_usage_truth:
    input:
        classes = USAGE + '/' + usage_step.CLASSES,
        script = str(usage_step.TRUTH_SCRIPT)  # an edit builds the truth again
    output:
        object = USAGE + '/' + usage_step.TRUTH_OBJECT,
        isomir = USAGE + '/truth/isomir/' + usage_step.REPRESENTATION,
        canonical = USAGE + '/truth/canonical/' + usage_step.REPRESENTATION,
        record = USAGE + '/' + usage_step.TRUTH_RECORD,
        isomir_record = USAGE + '/truth/isomir/' + usage_step.REPRESENTATION_RECORD,
        canonical_record = USAGE + '/truth/canonical/' + usage_step.REPRESENTATION_RECORD
    params:
        script = str(usage_step.TRUTH_SCRIPT)
    threads: 1
    resources:
        mem_mb = 4000
    log:
        USAGE + '/truth/truth.log'
    container:
        'docker://' + IMAGES['scanpy']
    shell:
        'python {params.script:q} --classes={input.classes:q} --object={output.object:q} --isomir={output.isomir:q} '
        '--canonical={output.canonical:q} --record={output.record:q} > {log:q} 2>&1 '
        '&& md5sum {params.script:q} {output.isomir:q} > {output.isomir_record:q} '
        '&& md5sum {params.script:q} {output.canonical:q} > {output.canonical_record:q}'


rule benchmark_usage:
    input:
        object = lambda wildcards: OBJECTS[wildcards.row],
        representation = USAGE + '/{row}/{composition}/' + usage_step.REPRESENTATION,
        model = USAGE + '/' + usage_step.MODEL,
        row = USAGE + '/{row}/' + usage_step.ROW_RECORD,  # the row's groups and accession table: a new one runs its fits again
        engine = ENGINE  # de.R, the adapter and the reader it sources: an edit runs the fits again
    output:
        components = USAGE + '/{row}/{composition}/components.tsv',
        parents = USAGE + '/{row}/{composition}/parents.tsv',
        volcano = USAGE + '/{row}/{composition}/volcano.pdf',
        record = USAGE + '/{row}/{composition}/record.json',
        results = USAGE + '/{row}/{composition}/' + usage_step.RESULTS_RECORD
    params:
        script = ENGINE[0],
        args = ['--{}={}'.format(key, value) for key, value in MODEL_FIELDS]
    threads: 1
    resources:
        mem_mb = 2000
    log:
        USAGE + '/{row}/{composition}/usage.log'
    wildcard_constraints:
        row = ROWS,
        composition = '|'.join(usage_step.COMPOSITIONS)
    container:
        'docker://' + IMAGES['r-analysis']
    shell:
        'Rscript {params.script:q} --name={wildcards.row:q}_{wildcards.composition:q} --object={input.object:q} '
        '--representation={input.representation:q} --composition={wildcards.composition:q} '
        '--results={output.components:q} --parents={output.parents:q} --volcano={output.volcano:q} --record={output.record:q} '
        '{params.args:q} > {log:q} 2>&1 '
        '&& md5sum {output.components:q} {output.parents:q} {output.record:q} > {output.results:q}'


rule benchmark_usage_abundance:  # #697: the isomiR abundance model on the row's isomir representation
    input:
        object = lambda wildcards: OBJECTS[wildcards.row],
        representation = USAGE + '/{row}/' + usage_step.ABUNDANCE_SOURCE + '/' + usage_step.REPRESENTATION,
        model = USAGE + '/' + usage_step.MODEL,
        row = USAGE + '/{row}/' + usage_step.ROW_RECORD,  # the row's groups and accession table: a new one runs it again
        engine = ENGINE  # de.R, the adapter and the reader it sources: an edit runs it again
    output:
        results = USAGE + '/{row}/' + usage_step.ABUNDANCE + '/results.tsv',
        volcano = USAGE + '/{row}/' + usage_step.ABUNDANCE + '/volcano.pdf',
        record = USAGE + '/{row}/' + usage_step.ABUNDANCE + '/record.json',
        md5 = USAGE + '/{row}/' + usage_step.ABUNDANCE + '/' + usage_step.RESULTS_RECORD
    params:
        script = ENGINE[0],
        args = ['--{}={}'.format(key, usage_step.ABUNDANCE_TYPE if key == 'type' else value) for key, value in MODEL_FIELDS]
    threads: 1
    resources:
        mem_mb = 2000
    log:
        USAGE + '/{row}/' + usage_step.ABUNDANCE + '/abundance.log'
    wildcard_constraints:
        row = ROWS
    container:
        'docker://' + IMAGES['r-analysis']
    shell:
        'Rscript {params.script:q} --name={wildcards.row:q}_' + usage_step.ABUNDANCE + ' --object={input.object:q} '
        '--representation={input.representation:q} '
        '--results={output.results:q} --volcano={output.volcano:q} --record={output.record:q} '
        '{params.args:q} > {log:q} 2>&1 '
        '&& md5sum {output.results:q} {output.record:q} > {output.md5:q}'
