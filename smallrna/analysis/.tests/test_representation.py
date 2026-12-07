"""The representation step of the DE analysis (#566): smallrna/analysis/scripts/representation.py on the synthetic UNITAS
object of smallrna/.tests/test_smallrna_mudata.py, written to .h5mu. The file must hold what the builder gives in
memory, and the parts the engine reads (de_object.R's de_representation; test_de_usage.py writes its representations
in the same form). Needs mudata; skipped without it."""
import hashlib
from pathlib import Path
import subprocess
import sys

import pytest

mudata = pytest.importorskip('mudata')
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / 'smallrna' / 'analysis' / 'scripts' / 'representation.py'
sys.path.insert(0, str(ROOT / 'smallrna' / '.tests'))
from test_smallrna_mudata import build_object, inputs  # noqa: E402
from unitas_fixture import SCRIPTS  # noqa: E402

sys.path.insert(0, str(SCRIPTS))
import smallrna_representations as rep  # noqa: E402
from smallrna_mudata import _dense  # noqa: E402

BUILDERS = {'isomir': rep.isomir_usage, 'canonical': rep.canonical_usage}
NAMES = {'isomir': 'isomir_usage', 'canonical': 'canonical_usage'}


@pytest.fixture(scope='module')
def written(tmp_path_factory):
    base = tmp_path_factory.mktemp('representation')
    path = base / 'unitas.h5mu'
    build_object(inputs(base / 'object')).write(path)
    return path


def run(*args):
    result = subprocess.run([sys.executable, str(SCRIPT)] + [str(a) for a in args], capture_output=True, text=True, timeout=300)
    return result.returncode, result.stderr


@pytest.mark.parametrize('composition', ['isomir', 'canonical'])
def test_the_file_holds_the_builders_representation_of_the_objects_default_layer_and_its_source(written, tmp_path, composition):
    output = tmp_path / 'out' / f'{composition}.h5mu'
    code, err = run(f'--object={written}', f'--composition={composition}', f'--output={output}')
    assert code == 0, err
    mdata = mudata.read_h5mu(written)
    layer = mdata.uns['mirna_default_layer']
    expected, result = BUILDERS[composition](mdata, layer), mudata.read_h5mu(output)
    for name in ('components', 'parents'):
        np.testing.assert_array_equal(_dense(result.mod[name].X), _dense(expected.mod[name].X))
        pd.testing.assert_frame_equal(result.mod[name].var.astype(str), expected.mod[name].var.astype(str))
        assert list(result.mod[name].obs_names) == list(mdata.obs_names)
    assert result.uns['source'] == {'md5': hashlib.md5(written.read_bytes()).hexdigest(), 'layer': layer}
    assert result.uns['representation'] == NAMES[composition] and result.uns['universe']['layer'] == layer
    # what de_representation reads
    assert list(result.mod) == ['components', 'parents'] and {'parent', 'component'} <= set(result.mod['components'].var.columns)
    assert set(result.mod['components'].var['parent'].astype(str)) <= set(result.mod['parents'].var_names)


@pytest.mark.parametrize('args, message', [
    (['--composition=seed'], "argument --composition: invalid choice: 'seed'"),
    (['--comp=canonical'], 'unrecognized arguments: --comp=canonical'),  # no prefixes
    (['--composition=isomir', '--object=missing.h5mu'], 'representation.py: missing.h5mu: no such file'),
])
def test_the_arguments_are_checked(written, tmp_path, args, message):
    given = {a.split('=')[0] for a in args}
    defaults = [a for a in (f'--object={written}', '--composition=isomir', f'--output={tmp_path}/r.h5mu') if a.split('=')[0] not in given]
    code, err = run(*(defaults + args))
    assert code != 0 and message in err, err
    assert not (tmp_path / 'r.h5mu').exists()


@pytest.mark.parametrize('alias', ['itself', 'a link to it', 'its name through a linked folder', 'a hard link'])
def test_an_output_that_is_the_object_stops_before_anything_is_written(written, tmp_path, alias):
    """The output would replace the object with its representation, whatever name it has."""
    obj = tmp_path / 'data' / 'unitas.h5mu'
    obj.parent.mkdir()
    obj.write_bytes(written.read_bytes())
    before = hashlib.md5(obj.read_bytes()).hexdigest()
    if alias == 'itself':
        output = obj
    elif alias == 'a link to it':
        output = tmp_path / 'r.h5mu'
        output.symlink_to(obj)
    elif alias == 'its name through a linked folder':
        (tmp_path / 'linked').symlink_to(obj.parent, target_is_directory=True)
        output = tmp_path / 'linked' / 'unitas.h5mu'
    else:
        output = tmp_path / 'r.h5mu'
        output.hardlink_to(obj)
    code, err = run(f'--object={obj}', '--composition=isomir', f'--output={output}')
    assert code != 0 and f'representation.py: --output={output} is the object {obj}: name another file' in err, err
    assert hashlib.md5(obj.read_bytes()).hexdigest() == before
