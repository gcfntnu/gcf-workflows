"""Select sample annotations without guessing their types or dropping empty cells."""

TECHNICAL = {
    'Flowcell_ID', 'Flowcell_Name', 'flowcell_id', 'Lane', 'lane', 'run', 'run_number',
    'R1', 'R2', 'I1', 'I2', 'R1_md5sum', 'R2_md5sum', 'I1_md5sum', 'I2_md5sum',
    'paired_end', 'read_sets', 'reads', 'md5', 'path',
}


def sample_info(rows):
    return {sid: {key: value for key, value in row.items() if key not in TECHNICAL} for sid, row in rows.items()}
