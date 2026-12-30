"""The ``>>>`` examples in the README and the user guide must run and print what they show.

Each file is run with :py:func:`doctest.testfile`, the same way docstring examples are
checked, so the documentation cannot drift from what the code does.
"""

import doctest
import os
import re
import sys
import warnings

import pytest

import bamnostic

pytestmark = pytest.mark.basic

REPOSITORY = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCUMENTS = [
    'README.md',
    os.path.join('docs', 'source', 'quickstart.rst'),
    os.path.join('docs', 'source', 'example_data.rst'),
]
_UNICODE_PREFIX = re.compile(r"(\W|^)[uU]([rR]?['\"])", re.UNICODE)
_LONG_SUFFIX = re.compile(r'\b(\d+)L\b')


class _PortableOutputChecker(doctest.OutputChecker):
    """Accept Python 2's ``u'...'`` strings and ``0L`` longs where the documents show ``'...'`` and ``0``.

    The first is what pytest's ``ALLOW_UNICODE`` doctest option does for docstrings.
    """

    def check_output(self, want, got, optionflags):
        if sys.version_info[0] == 2:
            got = _LONG_SUFFIX.sub(r'\1', _UNICODE_PREFIX.sub(r'\1\2', got))
        return doctest.OutputChecker.check_output(self, want, got, optionflags)


@pytest.mark.parametrize('document', DOCUMENTS)
def test_document_examples(document):
    path = os.path.join(REPOSITORY, document)
    if not os.path.isfile(path):
        pytest.skip('{} is not part of this distribution'.format(document))
    with open(path, 'rb') as handle:
        text = handle.read().decode('utf-8').replace('\r\n', '\n')
    parser = doctest.DocTestParser()
    test = parser.get_doctest(
        text, {'bamnostic': bamnostic}, document, path, 0
    )
    runner = doctest.DocTestRunner(
        checker=_PortableOutputChecker(),
        optionflags=doctest.NORMALIZE_WHITESPACE | doctest.ELLIPSIS,
    )
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        runner.run(test)
    failures, attempted = runner.summarize(verbose=False)
    assert attempted > 0, '{} has no examples'.format(document)
    assert (
        failures == 0
    ), '{} of {} examples in {} failed (details above)'.format(
        failures, attempted, document
    )
