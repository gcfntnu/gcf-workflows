import sys
import os
import re
import glob
from html import escape
import argparse
import pandas as pd
import yaml
import json
import subprocess

from matplotlib import cm, colors


QC_PLACEMENT = {
    'External_ID': 0,
    'Sample_Biosource': 10,
    'Sample_Group': 20,
    'Customer_Comment': 30,
    'Fragment_Length': 35,
    '260/230': 40,
    '260/280': 50,
    'Concentration': 50,
    'RIN': 60
}

def get_software_versions(args):
    versions = {}
    git = ["git", "-C", os.fspath(args.repo_dir)]
    try:
        commit = subprocess.run(git + ["rev-parse", "--verify", "HEAD^{commit}"],
                                check=True, capture_output=True, text=True).stdout.strip()
        head = subprocess.run(git + ["symbolic-ref", "--quiet", "HEAD"], capture_output=True, text=True)
        if head.returncode == 1:  # Detached HEAD: use the commit as the tree reference.
            ref = commit
        else:
            head.check_returncode()
            ref = head.stdout.strip().removeprefix("refs/heads/")
    except OSError as error:
        raise RuntimeError(f"Cannot run Git for workflow repository {args.repo_dir!r}: {error}") from error
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"Cannot resolve Git revision for workflow repository {args.repo_dir!r}: {error.stderr.strip()}") from error
    versions["Analysis pipeline"] = "github.com/gcfntnu/gcf-workflows/tree/{} commit {}".format(ref, commit)
    software = '\n'.join(f"{key}: {val}" for key, val in versions.items())
    return software


def str_read_geometry(read_geometry):
    if len(read_geometry) == 1:
        rg_str = 'Single end - read length (R1): {}'.format(read_geometry[0])
    else:
        rg_str = 'Paired end - forward read length (R1): {}, reverse read length (R2): {}'.format(read_geometry[0], read_geometry[1])
    return rg_str


def create_mqc_config(args):
    project = yaml.safe_load(args.project_config)
    mqc_conf = yaml.load(args.config_template, Loader=yaml.Loader)
    project_id = project.get('project_id', args.project_id)
    title = project_id[0] if isinstance(project_id, list) else project_id
    mqc_conf['title'] = title
    rg = project.get("read_geometry", args.read_geometry)
    # normalize to list of ints/strings
    if isinstance(rg, str):
        # e.g. "151,151" → ["151","151"]
        rg = [x.strip() for x in rg.split(",")]
    elif not isinstance(rg, (list, tuple)):
        rg = [rg]
    
    header_text = args.header_template.read()
    mqc_conf['intro_text'] = header_text.format(pname=escape(title), analysis=mqc_conf.get('intro_text', ''))
    software = get_software_versions(args)
    format_software = '<br/>'.join(["<strong>Software versions</strong>"] + software.split("\n"))
    mqc_conf['intro_text'] = '<br/><br/>'.join([mqc_conf['intro_text'],format_software])

    # ommit {'Contact E-mail': contact},
    report_header = [
        {'Sequencing Platform': project.get('machine', args.machine)},
        {'Read Geometry': str_read_geometry(rg)},
        {'Organism': project.get('organism', args.organism).replace('_', ' ').title()},
        {'Lib prep kit': project.get('libprepkit') or args.libkit or 'none'},
        {'Workflow': project.get('workflow', args.workflow)}
    ]
    blockers = project.get('blockers')
    displayed = (', '.join(blockers) or 'none') if isinstance(blockers, list) else getattr(args, 'blockers', None)
    if displayed:
        report_header.insert(4, {'Small RNA blockers': displayed})

    mqc_conf['report_header_info'] = report_header

    mqc_conf['gcf_fastqc_single_end'] = len(rg) == 1
    if len(rg) == 1:
        mqc_conf['extra_fn_clean_exts'].append('_R1')

    # TSV identifiers and labels are literal text, including leading zeros and "NA".
    s_df = pd.read_csv(args.sample_info, sep='\t', dtype=str, keep_default_na=False)

    if 'Sample_ID' not in s_df.columns:
        raise ValueError(
            f"Sample info {args.sample_info.name!r} is missing required column 'Sample_ID'"
        )

    if s_df['Sample_ID'].str.strip().eq('').any():
        raise ValueError("Sample info contains blank Sample_ID values")

    if s_df['Sample_ID'].duplicated().any():
        duplicates = (
            s_df.loc[s_df['Sample_ID'].duplicated(), 'Sample_ID']
            .astype(str)
            .unique()
            .tolist()[:10]
        )
        raise ValueError(
            f"Sample info contains duplicate Sample_ID values: {duplicates}"
        )

    s_df = s_df.set_index('Sample_ID')

    
    drop = list(set(['Flowcell_Name', 'Project_ID', 'R1', 'R2', 'subsample_name', 'sample_name', 'Flowcell_ID', 'Lane', 'lane', 'run_number', 'I1', 'I1_md5sum', 'R1_md5sum', 'R2_md5sum', 'I2', 'I2_md5sum']).intersection(s_df.columns))
    if 'Organism' in s_df.columns and len(set(s_df['Organism'])) == 1:
        drop.append('Organism')
    s_df = s_df.drop(drop, axis=1)

    s_df = s_df.replace('', pd.NA)
    desc = project.get('descriptors', {})
    na_vals = ['nan', 'NAN', 'na', 'NA', 'n/a', 'N/A', 'None', 'none', '<na>', '<NA>']
    for col in s_df.columns:
        if col != 'External_ID' and desc.get(col, {}).get('dtype') == 'numerical':
            values = s_df[col].replace(na_vals, pd.NA)
            numeric = pd.to_numeric(values, errors='coerce').round(2)
            # Keep annotations such as "<1" instead of silently discarding them.
            s_df[col] = numeric.astype(object).where(numeric.notna(), values)
    s_df.dropna(how='all', axis=1, inplace=True)
    s_df = s_df.fillna('')

    COL_SCALE = {
        'RIN': 'RdYlGn',
        '260/230': 'BuGn',
        '260/280': 'BuGn',
        'Concentration': 'BuGn'
    }
    

    def _get_colors(df, col_name, scale='pairs'):
        if col_name not in df.columns:
            return None
        col = df[col_name]
        levels = col.astype('category').cat.categories

        if scale == 'pairs':
            cols = list(map(colors.to_hex, cm.tab20.colors))[1:15:2]
        else:
            if len(levels) <= 10:
                cols = list(map(colors.to_hex, cm.tab10.colors))
            else:
                cols = list(map(colors.to_hex, cm.tab20.colors))

        return {k: cols[i] for i, k in enumerate(levels)}


    BGCOLS = {}
    for col_name in s_df.columns:
        if col_name in ['Sample_Group']:
            BGCOLS[col_name] = _get_colors(s_df, col_name, scale='mqc')
        elif col_name in ['Sample_Biosource']:
            BGCOLS[col_name] = _get_colors(s_df, col_name, scale='pairs')
        else:
            pass

    if s_df.shape[-1] > 0: # only if any extra cols exists
        pconfig = {}
        #pconfig['title'] = 'GCF'
        for col in list(s_df.columns.values):
            pconfig[col] = {'format': '{}', 'namespace': 'gcf'}
            if col not in desc.keys():
                continue
            if 'max' in desc[col]:
                pconfig[col]['max'] = desc[col]['max']
            if 'min' in desc[col]:
                pconfig[col]['min'] = desc[col]['min']
            if 'placement' in desc[col]:
                pconfig[col]['placement'] = desc[col]['placement']
            if 'display_name' in desc[col]:
                pconfig[col]['title'] = desc[col]['display_name']
            if 'description' in desc[col]:
                pconfig[col]['description'] = desc[col]['description']
            if 'suffix' in desc[col]:
                pconfig[col]['suffix'] = ' ' + desc[col]['suffix']
            if col in COL_SCALE:
                pconfig[col]['scale'] = COL_SCALE[col]
            if col in BGCOLS:
                pconfig[col]['bgcols'] = BGCOLS[col]

        general_statistics = {
            'plot_type': 'generalstats',
            'pconfig': [pconfig],
            'data': s_df.to_dict(orient='index')
        }
        custom_data = {'general_statistics': general_statistics}
        mqc_conf['custom_data'] = custom_data

    return mqc_conf


if __name__ == '__main__':
    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("-p", "--project-id", help="GCF project ID", required=True)
    parser.add_argument("-o", "--output", default=".multiqc_config.yaml", help="Output config file", type=argparse.FileType('w'), required=True)
    parser.add_argument("-S", "--sample-info", type=argparse.FileType('r'), help="Sample info in tsv format", required=True)
    parser.add_argument("--organism",  help="Organism (if applicable to all samples). Overrides value from samplesheet.", default='N/A')
    parser.add_argument("--libkit",  help="Library preparation kit name (if applicable for all samples). Overrides value from samplesheet; none when the project has no kit.", default='none')
    parser.add_argument("--workflow",  help="Snakemake workflow.", default='default')    
    parser.add_argument("--blockers", help="Small RNA blockers used in library preparation (NEXTflex v4), or none; omitted for kits without them.", default=None)
    parser.add_argument("--machine",  help="Sequencer model.", default='')
    parser.add_argument("--read-geometry",  help="Read geometry.", default=[75])
    parser.add_argument("--repo-dir",  help="Path to git repo of workflow.", required=True)
    parser.add_argument("--header-template",  help="Path to multiqc header template.", type=argparse.FileType('r'), required=True)
    parser.add_argument("--config-template",  help="Path to multiqc config template.", type=argparse.FileType('r'), required=True)
    parser.add_argument("--project-config", help="Path to the project config.yaml", type=argparse.FileType('r'), required=True)

    args = parser.parse_args()

    mqc_conf = create_mqc_config(args)
    yaml.dump(mqc_conf, args.output)


