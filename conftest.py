"""pytest settings for the whole repository, including the docstring examples.

The test suite's own fixtures and markers live in ``tests/conftest.py``; this file only
makes the docstring examples (``bamnostic/*.py``) give the same result on every Python.
"""

import doctest
import re
import sys

if sys.version_info[0] == 2:
    # On Python 2 an integer that passed through 64-bit arithmetic may be a ``long``, which
    # prints with a trailing ``L`` (``-1L``). Which values become ``long`` depends on the
    # platform: Windows has a 32-bit C ``long``, so far more do there than on Linux or
    # macOS. Strip the suffix from what an example printed, so examples can show integers
    # the way Python 3 prints them and pass everywhere. (tests/test_documentation.py does
    # the same for the README and user guide.)
    _LONG_LITERAL = re.compile(r'(?<![\w.])(-?\d+)L\b')
    _check_output = doctest.OutputChecker.check_output

    def _check_output_ignoring_long(self, want, got, optionflags):
        return _check_output(
            self, want, _LONG_LITERAL.sub(r'\1', got), optionflags
        )

    doctest.OutputChecker.check_output = _check_output_ignoring_long
