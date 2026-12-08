"""The columns and status values of de.R's usage tables (#566), read from de.R's source so that this runs without R:
components.tsv (--results of --type=usage) and parents.tsv (--parents). The small-RNA benchmark scores them (#567,
smallrna/benchmark/usage.py; its test_production_agreement.py checks what it reads against the lists here), so a
change to them must change this test, and the benchmark with it."""
from pathlib import Path
import re

ENGINE = Path(__file__).resolve().parents[1] / 'scripts' / 'de.R'
PARENT_COLUMNS = ('contrast', 'parent', 'status', 'components_tested', 'P.Value', 'adj.P.Val', 'significant', 'top_component', 'top_logFC')
COMPONENT_COLUMNS = ('contrast', 'component', 'parent', 'logFC', 'AveExpr', 't', 'P.Value')
TESTED = 'tested'
STATUSES = {TESTED, 'not testable: one component kept', 'not testable: no component kept', 'not tested: fewer than two components to fit'}


def frames(source, table):
    """The column names of each data frame de.R assigns to `table` (`table <- data.frame(...)` or, in a list,
    `table = data.frame(...)`): the top-level arguments' names, check.names left out."""
    found = []
    for match in re.finditer(r'\b{} (?:<-|=) data\.frame\('.format(table), source):
        depth, part, parts = 0, '', []
        for char in source[match.end():]:
            if char == ')' and depth == 0:
                break
            depth += {'(': 1, '[': 1, ')': -1, ']': -1}.get(char, 0)
            if char == ',' and depth == 0:
                parts.append(part)
                part = ''
            else:
                part += char
        parts.append(part)
        found.append(tuple(n for n in (p.split('=', 1)[0].strip() for p in parts) if n != 'check.names'))
    return found


def test_the_usage_tables_have_the_columns_the_benchmark_reads():
    source = ENGINE.read_text()
    # the tables of a fit, and those of a model without tests (every parent with its status, no statistics)
    assert frames(source, 'parents') == [PARENT_COLUMNS] * 2
    assert frames(source, 'components') == [COMPONENT_COLUMNS] * 2
    # tab-separated, unquoted, without row names: what the benchmark parses
    assert "if (usage) write.table(parents_table, args$parents, sep = '\\t', quote = FALSE, row.names = FALSE)" in source
    assert "write.table(results, args$results, sep = '\\t', quote = FALSE, row.names = FALSE)" in source


def test_a_parents_status_is_one_the_benchmark_knows():
    source = ENGINE.read_text()
    written = {s for line in source.splitlines() if re.match(r'\s*status(\[[^]]*\])? <- ', line) for s in re.findall(r"'([^']*)'", line)}
    assert written == STATUSES
    # a parent's call is its adjusted p-value below the model's alpha, only for a tested parent; NA otherwise
    assert 'significant = unname(adjusted[at] < alpha)' in source and 'significant = NA,' in source
