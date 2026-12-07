#!/usr/bin/env python
"""Write an analytical representation of a route's MuData object for the DE engine's isomir and usage models (#566;
smallrna/docs/analytical-representations.md, smallrna/docs/differential-expression.md): isomir_usage
(--composition=isomir) or canonical_usage (--composition=canonical) of smallrna_representations.py, on the object's
default layer (uns['mirna_default_layer'], the rule the miRNA model's X counts). The representation's uns['source']
records the object's MD5 and that layer, which the engine checks against the object it reads.

    representation.py --object=exprs/unitas.h5mu --composition=isomir --output=representations/isomir.h5mu

Needs anndata, mudata, numpy, pandas and scipy (the `scanpy` image).
"""
import argparse
import hashlib
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'rules', 'quant', 'scripts'))
import mudata  # noqa: E402

import smallrna_representations as rep  # noqa: E402

BUILDERS = {'isomir': rep.isomir_usage, 'canonical': rep.canonical_usage}


def md5(path):
    digest = hashlib.md5()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0], allow_abbrev=False)
    parser.add_argument('--object', required=True, help="a route's MuData object (exprs/<route>.h5mu)")
    parser.add_argument('--composition', required=True, choices=sorted(BUILDERS), help='isomir: isomir_usage; canonical: canonical_usage')
    parser.add_argument('--output', required=True, help='the representation (.h5mu)')
    args = parser.parse_args(argv)
    if not os.path.isfile(args.object):
        sys.exit('representation.py: {}: no such file'.format(args.object))
    # the output would replace the object: the same path, or another name of the same file (a link)
    if os.path.realpath(args.output) == os.path.realpath(args.object) or (
            os.path.exists(args.output) and os.path.samefile(args.output, args.object)):
        sys.exit('representation.py: --output={} is the object {}: name another file'.format(args.output, args.object))
    # read once, by content: written only if the object is still the one read
    source = md5(args.object)
    mdata = mudata.read_h5mu(args.object)
    layer = mdata.uns.get('mirna_default_layer')
    if not isinstance(layer, str):
        sys.exit("representation.py: {}: uns['mirna_default_layer'] names no layer rule ({!r})".format(args.object, layer))
    try:
        result = BUILDERS[args.composition](mdata, layer)
    except rep.RepresentationError as error:
        sys.exit('representation.py: {}: {}'.format(args.object, error))
    if md5(args.object) != source:
        sys.exit('representation.py: {}: the object changed while it was read; nothing written'.format(args.object))
    result.uns['source'] = {'md5': source, 'layer': layer}
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    result.write(args.output)


if __name__ == '__main__':
    main()
