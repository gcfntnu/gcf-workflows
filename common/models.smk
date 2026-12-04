#-*- mode: snakemake -*-
"""Statistical models (docs/models.md): helpers for the rules of Level 3 analyses. Functions only, no rules.

The standard pipeline never calls them. They read `models:`, `models_file:` and `model_defaults:` only when an analysis
rule's input or params function runs, so a wrong model or a missing models file stops that analysis and nothing else.
The engine a rule runs checks the values; these functions only gather the models and turn one into arguments.
"""
import re
from collections.abc import Mapping

import yaml

MODEL_NAME = re.compile(r'^[A-Za-z0-9][A-Za-z0-9_.-]*$')
MODEL_KEY = re.compile(r'^[A-Za-z][A-Za-z0-9_]*$')


def get_models():
    """{name: model} from `models:` in the configuration and from the file `models_file:` names; a name in both is an
    error. The file maps model names to models, as `models:` does."""
    models = config.get('models') or {}
    if not isinstance(models, Mapping):
        raise ValueError('models: must map model names to models, not {}'.format(type(models).__name__))
    path = config.get('models_file')
    if path:
        try:
            with open(path) as fh:
                from_file = yaml.safe_load(fh) or {}
        except FileNotFoundError:
            raise ValueError('models_file: {} does not exist'.format(path)) from None
        if not isinstance(from_file, Mapping):
            raise ValueError('models_file: {} must map model names to models, not {}'.format(path, type(from_file).__name__))
        both = sorted(set(models) & set(from_file), key=str)
        if both:
            raise ValueError('model{} {} defined both in models: of the configuration and in {} (models_file): keep one'.format(
                's' if len(both) > 1 else '', ', '.join(map(str, both)), path))
        models = {**models, **from_file}
    for name, model in models.items():
        if not isinstance(name, str) or not MODEL_NAME.match(name):
            raise ValueError('model name {!r}: start with a letter or digit, and use only letters, digits, _, . and -'.format(name))
        if not isinstance(model, Mapping):
            raise ValueError('model {}: a model maps keys to values, not {}'.format(name, type(model).__name__))
    return models


def model_text(value):
    return ('true' if value else 'false') if isinstance(value, bool) else str(value)


def model_args(name):
    """The model `name` over `model_defaults:` as arguments `--<key>=<value>`, in key order, for `{params.args:q}`.
    A list is one comma-separated value; a null or an empty list leaves the argument out; true/false stay true/false."""
    models = get_models()
    if name not in models:
        raise ValueError('no model {} (models: {})'.format(name, ', '.join(map(str, models)) or 'none'))
    defaults = config.get('model_defaults') or {}
    if not isinstance(defaults, Mapping):
        raise ValueError('model_defaults: must map keys to values, not {}'.format(type(defaults).__name__))
    merged = {**defaults, **models[name]}
    args = []
    for key in sorted(merged, key=str):
        value = merged[key]
        if not isinstance(key, str) or not MODEL_KEY.match(key):
            raise ValueError('model {}: key {!r}: start with a letter, and use only letters, digits and _'.format(name, key))
        if value is None or (isinstance(value, list) and not value):
            continue
        if isinstance(value, Mapping):
            raise ValueError('model {}: {} is a mapping; model keys are flat (docs/models.md)'.format(name, key))
        if isinstance(value, list):
            items = []
            for item in value:
                if item is None or isinstance(item, (Mapping, list)):
                    raise ValueError('model {}: {} must be a list of values, not of {!r}'.format(name, key, item))
                if ',' in model_text(item):
                    raise ValueError('model {}: {}: {!r} holds a comma, which separates the values of a list'.format(name, key, item))
                items.append(model_text(item))
            value = ','.join(items)
        args.append('--{}={}'.format(key, model_text(value)))
    return args
