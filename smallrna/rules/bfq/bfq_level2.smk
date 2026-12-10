import glob
import shlex

import yaml

# Delivery takes one quantification route (#555). quant.method may list both routes, so that quant_all runs them side
# by side, but a delivery holds one route's tables: with more than one route listed (or one the workflow lacks) bfq_all
# and multiqc_report stop when they are planned (the input of bfq_route), not at load, so quant_all still runs.
BFQ_ROUTE = QUANT_SELECTED[0] if len(QUANT_SELECTED) == 1 and QUANT_SELECTED[0] in QUANT_METHODS else None
# What a route delivers that the other does not, so what an earlier delivery of the other route leaves in bfq/
BFQ_ROUTE_ONLY = {'unitas': [join(BFQ_INTERIM, 'exprs', name) for name in ('unitas.h5mu', 'trf_counts.tsv', 'trf_fragment_counts.tsv',
                                                                           'trf_fragment_absolute.tsv', 'isomirs.mirtop.gff')]
                            + [join(BFQ_INTERIM, 'logs', 'unitas')],
                  'biocore': [join(BFQ_INTERIM, 'exprs', name) for name in ('biocore.h5mu', 'isomir_loci.tsv')]}
# Delivered before and retired: bfq_level2_exprs removes these links of an earlier delivery itself; a retired file that
# is not a link stops delivery (bfq_leftovers). Retired by #555 and #696, and the spike-in custom content by #667
# (gcf_smallrna shows the spike-in columns now), which an earlier run wrote as a file.
BFQ_RETIRED = [join(BFQ_INTERIM, 'exprs', 'annotations.tsv'), join(BFQ_INTERIM, 'exprs', 'isotrf_counts.tsv'),
               join(BFQ_INTERIM, 'exprs', 'mirna_low_complexity.tsv'),
               join(BFQ_INTERIM, 'figs', 'unitas_misc_rna_mqc.yaml'), join(BFQ_INTERIM, 'figs', 'spikein_mqc.yaml')]
# The tables exported from the route's object (<route>_export outputs, #560, #555): every route's, then the route's own
BFQ_TABLES = ('mir_counts', 'mir_features', 'isomir_counts', 'isomir_anno', 'class_counts', 'ncrna_counts', 'ncrna_features',
              'misc_rna_families')
# The matures' genome loci (#556) with a miRBase reference: always for biocore 2.0, for UNITAS with a miRBase dump.
BFQ_ROUTE_TABLES = {'unitas': ('trf_counts', 'trf_fragment_counts', 'trf_fragment_absolute') + tuple(UNITAS_EXPORT_LOCI),
                    'biocore': ('isomir_loci', 'mirna_loci')}
# and with spike-ins, the reads per spike-in (#574)
BFQ_SPIKEIN_TABLES = ('spikein_counts',) if SPIKEIN_ACTIVE else ()

if BFQ_ROUTE is None:
    def bfq_one_route(wildcards):
        quant_all(wildcards)  # a route the workflow lacks stops as it does for quant_all
        raise ValueError('delivery takes the tables of one quantification route, but quant.method is {!r}: list only the route '
                         'to deliver ({}); quant_all runs several routes side by side'.format(
                             config['quant']['method'], ' or '.join(QUANT_METHODS)))

    rule bfq_route:
        input:
            bfq_one_route
        output:
            join(BFQ_INTERIM, '.route')
        shell:
            'touch {output:q}'
else:
    BFQ_EXPORT = getattr(rules, BFQ_ROUTE + '_export').output
    BFQ_MUDATA = getattr(rules, BFQ_ROUTE + '_mudata').output[0]
    # name: what is delivered, as <route>_export names it; with the object and the route's counting settings (#417)
    BFQ_DELIVERED = {name: getattr(BFQ_EXPORT, name) for name in BFQ_TABLES + BFQ_ROUTE_TABLES[BFQ_ROUTE] + BFQ_SPIKEIN_TABLES}
    BFQ_DELIVERED.update(mudata=BFQ_MUDATA, settings=join(QUANT_INTERIM, BFQ_ROUTE, 'settings.tsv'))

    def bfq_leftovers(wildcards):
        """Nothing; stops when bfq/ holds what another route delivers, from a delivery before quant.method changed, the
        matures' genome loci or the mirtop copy of an earlier miRBase delivery when this one has neither (MirGeneDB, #556,
        #549), the genome alignment of a run before #670, or a retired file that is not a link (BFQ_RETIRED), before the
        job removes the retired links (#641 review). Checked when delivery is planned, so quant_all still runs."""
        left = [path for route, paths in BFQ_ROUTE_ONLY.items() if route != BFQ_ROUTE for path in paths if os.path.lexists(path)]
        if left:
            raise ValueError('quant.method delivers {}, but bfq/ holds an earlier delivery of another route, which would be '
                             'delivered with it: {}; delete those, or select that route again'.format(BFQ_ROUTE, ', '.join(left)))
        # Small RNA no longer aligns to the genome (#670). Delivery copies bfq/ whole, and the report reads bfq/logs, so an
        # earlier run's BAM and STAR log would be delivered and reported with this one.
        aligned = [path for path in [join(BFQ_INTERIM, 'align')] + sorted(glob.glob(join(glob.escape(BFQ_INTERIM), 'logs', '*', '*.Log.final.out')))
                   if os.path.lexists(path)]
        if aligned:
            raise ValueError('small RNA no longer aligns to the genome or delivers a BAM (#670), but bfq/ holds the alignment of '
                             'an earlier run, which would be delivered and reported with this one: {}; delete those'.format(
                                 ', '.join(aligned)))
        loci = join(BFQ_INTERIM, 'exprs', 'mirna_loci.tsv')
        if 'mirna_loci' not in BFQ_DELIVERED and os.path.lexists(loci):
            raise ValueError('a MirGeneDB delivery has no genome loci of the matures, but bfq/ holds those of an earlier miRBase '
                             'run, which would be delivered with it: {}; delete it, or select miRBase again'.format(loci))
        # A project switched to MirGeneDB after a miRBase run: the earlier run's mirtop copy would be delivered with the
        # MirGeneDB results. Stop rather than delete delivery files silently (as for spike-ins).
        mirtop = join(BFQ_INTERIM, 'exprs', 'isomirs.mirtop.gff')
        if BFQ_ROUTE == 'unitas' and UNITAS_MIRNA_DB != 'mirbase' and os.path.lexists(mirtop):
            raise ValueError('db.unitas.mirna_db is mirgenedb, but the mirtop copy of an earlier miRBase run remains and would be '
                             'delivered: {}; delete it, or select miRBase again'.format(mirtop))
        kept = [path for path in BFQ_RETIRED if os.path.lexists(path) and not os.path.islink(path)]
        if kept:
            raise ValueError('bfq/ holds retired files that delivery no longer writes (#555, #667, #696), which are not links it can '
                             'remove: {}; move them out of bfq/'.format(', '.join(kept)))
        return []

    # The report's figures read the miRNA counts of the route's MuData object (mod['mirna'], #549).
    rule bfq_level2_pca:
        input:
            BFQ_MUDATA
        output:
            join(BFQ_INTERIM, 'figs', 'pca_mqc.yaml')
        params:
            script = src_gcf('scripts/plotpca.py')
        container:
            'docker://' + config['docker']['scanpy']
        shell:
            'python {params.script} '
            '--recipe smallrna '
            '--input {input} '
            '--output {output} '

    rule bfq_level2_mirna_high:
        input:
            exprs = BFQ_MUDATA
        params:
            script = src_gcf('scripts/plot_highly_expressed.py')
        container:
            'docker://' + config['docker']['scanpy']
        output:
            join(BFQ_INTERIM, 'figs', 'gene_high_mqc.yaml')
        shell:
            'python {params.script} '
            '{input.exprs} '
            '--output {output} '

    # The route's tables exported from its MuData object and the object itself (#549, #560, #555), with spike-ins their
    # reads per spike-in (#574), and its settings (#417), linked into exprs/. The links of retired tables (BFQ_RETIRED)
    # are removed; another route's files (BFQ_ROUTE_ONLY) and a retired file that is not a link stop the job when it is
    # planned (bfq_leftovers).
    rule bfq_level2_exprs:
        input:
            leftovers = bfq_leftovers,
            **BFQ_DELIVERED
        output:
            **{name: join(BFQ_INTERIM, 'exprs', os.path.basename(path)) for name, path in BFQ_DELIVERED.items()}
        params:
            retired = BFQ_RETIRED
        run:
            for path in params.retired:
                if os.path.islink(path):
                    os.remove(path)
                    print('bfq_level2_exprs: removed {}, which is no longer delivered (#555, #667, #696)'.format(path))
            for name in BFQ_DELIVERED:
                shell('ln -srf {} {}'.format(shlex.quote(getattr(input, name)), shlex.quote(getattr(output, name))))

    # Report the effective image references, including site overrides and digest pins.
    route_tools = {'unitas': {'UNITAS': 'unitas'},
                   'biocore': {'Bowtie 2': 'smallrna_bowtie2', 'featureCounts': 'smallrna_subread'}}
    route_name = {'unitas': 'UNITAS', 'biocore': 'biocore 2.0'}[BFQ_ROUTE]
    report_tools = dict(route_tools[BFQ_ROUTE], miRTrace='mirtrace')

    rule bfq_level2_report_versions:
        output:
            join(BFQ_INTERIM, 'logs', 'smallrna_mqc_versions.yml')
        params:
            versions = yaml.safe_dump({route_name + ' (configured images)': {
                tool: config['docker'][image] for tool, image in report_tools.items()}})
        shell:
            'printf %s {params.versions:q} > {output:q}'

    # The report logs written by the route's export (#664), next to each sample's trim report in logs/, where the
    # report's gcf_smallrna module finds them by name (*.smallrna.json). Both routes write the same names, so another
    # route's logs are replaced.
    rule bfq_level2_report_logs:
        input:
            BFQ_EXPORT.report_logs
        output:
            expand(join(BFQ_INTERIM, 'logs', '{sample}', '{sample}.smallrna.json'), sample=SAMPLES)
        run:
            for src, dst in zip(input, output):
                shell('ln -srf {src:q} {dst:q}')

if BFQ_ROUTE == 'unitas':
    rule bfq_level2_unitas:
        input:
            expand(rules.unitas.output.html, sample=SAMPLES)
        output:
            outdir = directory(join(BFQ_INTERIM, 'logs', 'unitas'))
        run:
            for html_result in input:
                sample_name = os.path.basename(os.path.dirname(html_result))
                unitas_output_dir = os.path.abspath(os.path.dirname(html_result))
                bfq_dir = os.path.join(output.outdir, sample_name)
                os.makedirs(os.path.dirname(bfq_dir), exist_ok=True)
                os.symlink(os.path.relpath(unitas_output_dir, os.path.dirname(bfq_dir)), bfq_dir)

rule bfq_level2_mirtrace:
    input:
        rules.qc_mirtrace.output.results,
        rules.qc_mirtrace.output.report,
        rules.qc_mirtrace.output.length,
        rules.qc_mirtrace.output.contamination,
        rules.qc_mirtrace.output.complexity
    output:
        join(BFQ_INTERIM, 'logs', 'mirtrace', 'mirtrace-results.json'),
        join(BFQ_INTERIM, 'logs', 'mirtrace', 'mirtrace-report.html'),
        join(BFQ_INTERIM, 'logs', 'mirtrace', 'mirtrace-stats-length.tsv'),
        join(BFQ_INTERIM, 'logs', 'mirtrace', 'mirtrace-stats-contamination_basic.tsv'),
        join(BFQ_INTERIM, 'logs', 'mirtrace', 'mirtrace-stats-mirna-complexity.tsv')
    run:
        for src, dst in zip(input, output):
            shell('ln -srf {src} {dst}')

BFQ_LEVEL2_ALL = [rules.bfq_level2_mirtrace.output]
if BFQ_ROUTE is None:
    BFQ_LEVEL2_ALL.append(rules.bfq_route.output)
else:
    # The PCA section is always rewritten; with too few samples or miRNAs for two components it is a short note.
    BFQ_LEVEL2_ALL += [join(BFQ_INTERIM, 'figs', 'pca_mqc.yaml'), join(BFQ_INTERIM, 'figs', 'gene_high_mqc.yaml'),
                       rules.bfq_level2_exprs.output, rules.bfq_level2_report_logs.output, rules.bfq_level2_report_versions.output]
if BFQ_ROUTE == 'unitas':
    BFQ_LEVEL2_ALL.append(rules.bfq_level2_unitas.output)
BFQ_ALL.extend(BFQ_LEVEL2_ALL)

# The mirtop copy of UNITAS's mirGFF3 (a miRBase dump only), for mirtop and isomiRs (#549)
if BFQ_ROUTE == 'unitas' and UNITAS_MIRNA_DB == 'mirbase':
    rule bfq_level2_mirtop:
        input:
            rules.unitas_mirtop.output
        output:
            join(BFQ_INTERIM, 'exprs', 'isomirs.mirtop.gff')
        shell:
            'ln -srf {input:q} {output:q}'

    BFQ_ALL.extend(rules.bfq_level2_mirtop.output)
