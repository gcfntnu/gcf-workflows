"""A rule's shell command as its Snakefile writes it, for tests that run it: the adjacent single-quoted fragments of its
`shell:` joined, then {input.x}, {params.y:q}, {output} filled as Snakemake fills them (a list joined by spaces; `:q`
quotes each non-empty item, and leaves an empty value empty, as Snakemake does)."""
import re
import shlex


def shell_template(smk, rule):
    """The rule's shell command as written: its adjacent quoted fragments joined, commented-out fragments left out."""
    text = smk.read_text()
    block = re.search(rf'^rule {rule}:\n(.*?)(?=^rule |\Z)', text, re.S | re.M).group(1)
    shell = block[block.index('    shell:\n') + len('    shell:\n'):]
    fragments = []
    for line in shell.splitlines():
        line = line.strip()
        if not line:
            break
        if line.startswith('#'):
            continue
        fragments.append(re.fullmatch(r"'([^']*)'", line).group(1))
    return ''.join(fragments)


def render(template, values):
    """`template` with its {name.attr[:q]} fields filled from `values` ({'input': {...}, 'output': ..., ...})."""
    def fill(match):
        value = values
        for part in match.group(1).split('.'):
            value = value[part]
        items = value if isinstance(value, (list, tuple)) else [value]
        return ' '.join(shlex.quote(str(i)) if match.group(2) and str(i) else str(i) for i in items)
    return re.sub(r'\{([A-Za-z_][\w.]*)(:q)?\}', fill, template)


def rule_argv(smk, rule, values):
    return shlex.split(render(shell_template(smk, rule), values))
