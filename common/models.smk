#-*- mode: snakemake -*-
"""Statistical models (docs/models.md): helpers for analysis entry files (<workflow>/analysis/<name>.smk). Functions
only, no rules.

Production never includes this file. An analysis reads `models:`, `models_file:` and its own defaults file only when
its input or params functions run, so a wrong model stops that analysis and nothing else. The engine a rule runs checks
the values; these functions only gather the models and turn one into arguments.
"""
import os
import re
from collections.abc import Mapping
from os.path import join

import yaml

MODEL_NAME = re.compile(r'[A-Za-z0-9][A-Za-z0-9_.-]*')
MODEL_KEY = re.compile(r'[A-Za-z][A-Za-z0-9_]*')
CONTROL = re.compile('[\x00-\x1f\x7f-\x9f\u2028\u2029]')  # C0 and C1 controls, Unicode line and paragraph separators


class _UniqueKeyLoader(yaml.SafeLoader):
    """A safe loader that stops on a key repeated in one mapping (PyYAML keeps the last one silently)."""


def _unique_mapping(loader, node, deep=False):
    seen = set()
    for key_node, _ in node.value:
        if key_node.tag == 'tag:yaml.org,2002:merge':  # `<<: *anchor`: SafeLoader merges it, and explicit keys win
            continue
        key = loader.construct_object(key_node, deep=deep)
        if key in seen:
            raise ValueError('{}: line {}: {!r} is defined twice'.format(loader.name, key_node.start_mark.line + 1, key))
        seen.add(key)
    return yaml.SafeLoader.construct_mapping(loader, node, deep)


_UniqueKeyLoader.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, _unique_mapping)


def read_mapping(path, what):
    """A YAML file that must hold a mapping (an empty file: {}); `what` names it in messages."""
    if not isinstance(path, str) or not path:
        raise ValueError('{} must be a file name, not {!r}'.format(what, path))
    try:
        with open(path) as fh:
            value = yaml.load(fh, Loader=_UniqueKeyLoader)
    except OSError as error:
        raise ValueError('{}: {}: {}'.format(what, path, error.strerror)) from None
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise ValueError('{}: {} must be a mapping, not {}'.format(what, path, type(value).__name__))
    return value


def get_models():
    """{name: model} from `models:` in the configuration and from the file `models_file:` names; a name in both is an
    error. The file maps model names to models, as `models:` does."""
    models = config.get('models')
    if models is None:
        models = {}
    if not isinstance(models, Mapping):
        raise ValueError('models: must map model names to models, not {}'.format(type(models).__name__))
    path = config.get('models_file')
    if path is not None:
        from_file = read_mapping(path, 'models_file')
        both = sorted(set(models) & set(from_file), key=str)
        if both:
            raise ValueError('model{} {} defined both in models: of the configuration and in {} (models_file): keep one'.format(
                's' if len(both) > 1 else '', ', '.join(map(str, both)), path))
        models = {**models, **from_file}
    for name, model in models.items():
        if not isinstance(name, str):
            raise ValueError('model name {!r} is read as {}: quote it'.format(name, type(name).__name__))
        if not MODEL_NAME.fullmatch(name):
            raise ValueError('model name {!r}: start with a letter or digit, and use only letters, digits, _, . and -'.format(name))
        if not isinstance(model, Mapping):
            raise ValueError('model {}: a model maps keys to values, not {}'.format(name, type(model).__name__))
    return models


def model_text(name, key, value):
    if not isinstance(value, (str, bool, int, float)):
        raise ValueError('model {}: {}: YAML reads {!r} as a {}; give text (quoted if need be), a number, true/false or a list of these'.format(
            name, key, value, type(value).__name__))
    text = ('true' if value else 'false') if isinstance(value, bool) else str(value)
    if CONTROL.search(text):
        raise ValueError('model {}: {}: {!r} holds a line break or another control character; write it on one line'.format(name, key, text))
    return text


def model_args(name, defaults, reserved=(), skip=()):
    """The model `name` over the analysis's defaults file `defaults`, as arguments `--<key>=<value>` in key order, for
    `{params.args:q}`. `reserved` lists the rule's own flags (such as counts, output), which a model may not set; `skip`
    the keys of other analyses sharing `models:`, left out (any other key reaches the engine, which stops on it).
    A list is one comma-separated value; a null or an empty list leaves the argument out; true/false stay true/false."""
    models = get_models()
    if name not in models:
        raise ValueError('no model {} (models: {})'.format(name, ', '.join(map(str, models)) or 'none'))
    merged = {**read_mapping(defaults, 'the analysis defaults'), **models[name]}
    args = []
    for key in sorted(merged, key=str):
        value = merged[key]
        if not isinstance(key, str) or not MODEL_KEY.fullmatch(key):
            raise ValueError('model {}: key {!r}: start with a letter, and use only letters, digits and _'.format(name, key))
        if key in reserved:
            raise ValueError('model {}: {} is set by the rule itself, not by a model'.format(name, key))
        if key in skip or value is None or (isinstance(value, list) and not value):
            continue
        if isinstance(value, Mapping):
            raise ValueError('model {}: {} is a mapping; model keys are flat (docs/models.md)'.format(name, key))
        if isinstance(value, list):
            items = []
            for item in value:
                if item is None or isinstance(item, (Mapping, list)):
                    raise ValueError('model {}: {} must be a list of values, not of {!r}'.format(name, key, item))
                text = model_text(name, key, item)
                if ',' in text:
                    raise ValueError('model {}: {}: {!r} holds a comma, which separates the values of a list'.format(name, key, item))
                items.append(text)
            args.append('--{}={}'.format(key, ','.join(items)))
        else:
            args.append('--{}={}'.format(key, model_text(name, key, value)))
    return args


def analysis_first(here, last, section, key):
    """config[section][key] in production's order (docs/configuration.md): the configuration, the GCF_SECRET file,
    main.config and `last`; `here` is the entry file's folder, <workflow>/analysis."""
    paths = ([os.environ['GCF_SECRET']] if os.environ.get('GCF_SECRET') else []) + [join(here, '..', '..', 'main.config'), last]
    layers = [config] + [yaml.safe_load(open(path)) or {} for path in paths]
    return next(layer[section][key] for layer in layers if key in (layer.get(section) or {}))


def analysis_io(here, workflow_name, name):
    """The input object and the output folder of the analysis `name`, literal paths: `<name>_object`, by default the
    delivered file of quant.method (<interim>/<workflow>/bfq/exprs/<quant.method>.h5mu), and `<name>_dir`, by default
    <interim>/<workflow>/analysis/<name>."""
    interim = config.get('interim_dir') or os.environ.get('GCF_INTERIM', 'data/tmp')
    if name + '_object' not in config:
        route = str(analysis_first(here, join(here, '..', workflow_name + '.config'), 'quant', 'method')).strip()
        if not route or ',' in route:
            raise ValueError('quant.method is {!r}: the analysis reads the file of one quantification; name it with {}_object'.format(route, name))
    defaults = {'_object': None if name + '_object' in config else join(interim, workflow_name, 'bfq', 'exprs', route + '.h5mu'),
                '_dir': join(interim, workflow_name, 'analysis', name)}
    paths = [config.get(name + key, default) for key, default in defaults.items()]
    for key, value in zip(defaults, paths):
        if not isinstance(value, str) or not value or '{' in value or '}' in value:
            raise ValueError('{}{}: give a literal file or folder name, not {!r}'.format(name, key, value))
    return paths


def analysis_quant(here, workflow_name, name):
    """`<name>_quant`, a literal folder holding one quantification folder per sample (<folder>/<Sample_ID>), for analyses
    that read the quantifier's own files beside the object; by default <interim>/<workflow>/quant/<quant.method>."""
    key = name + '_quant'
    if key in config:
        path = config[key]
    else:
        route = str(analysis_first(here, join(here, '..', workflow_name + '.config'), 'quant', 'method')).strip()
        if not route or ',' in route:
            raise ValueError('quant.method is {!r}: the analysis reads the folders of one quantification; name them with {}'.format(route, key))
        path = join(config.get('interim_dir') or os.environ.get('GCF_INTERIM', 'data/tmp'), workflow_name, 'quant', route)
    if not isinstance(path, str) or not path or '{' in path or '}' in path:
        raise ValueError('{}: give a literal folder name, not {!r}'.format(key, path))
    return path
