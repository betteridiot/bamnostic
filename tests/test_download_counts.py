"""The download-badge script (.github/scripts/download_counts.py), with the network replaced."""

import datetime
import io
import json
import os
import sys

import pytest

pytestmark = [
    pytest.mark.basic,
    pytest.mark.skipif(
        sys.version_info < (3, 6),
        reason='the badge script runs on Python 3 in CI',
    ),
]

SCRIPT = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    '.github',
    'scripts',
    'download_counts.py',
)


@pytest.fixture
def counts():
    if not os.path.isfile(SCRIPT):
        pytest.skip('the badge script is not part of this distribution')
    import importlib.util

    spec = importlib.util.spec_from_file_location('download_counts', SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class FakeResponse(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *exc_info):
        self.close()


def fake_opener(documents, seen):
    import urllib.error

    def opener(request, timeout):
        seen.append((request.full_url, dict(request.header_items())))
        if request.full_url not in documents:
            raise urllib.error.HTTPError(
                request.full_url, 404, 'Not Found', {}, None
            )
        return FakeResponse(
            json.dumps(documents[request.full_url]).encode('utf-8')
        )

    return opener


def test_totals_from_every_source(counts):
    documents = {
        'https://api.pepy.tech/api/v2/projects/bamnostic': {
            'id': 'bamnostic',
            'total_downloads': 41000,
        },
        'https://api.anaconda.org/package/conda-forge/bamnostic': {
            'files': [{'ndownloads': 900}, {'ndownloads': 1100}]
        },
    }
    seen = []
    opener = fake_opener(documents, seen)
    assert counts.pypi_total('secret', opener) == 41000
    assert counts.conda_totals(opener) == {'conda-forge': 2000}
    headers = dict((key.lower(), value) for key, value in seen[0][1].items())
    assert headers['x-api-key'] == 'secret'
    assert [url for url, _ in seen[1:]] == [
        'https://api.anaconda.org/package/{}/bamnostic'.format(channel)
        for channel in counts.CONDA_CHANNELS
    ]


def test_badge_documents(counts):
    badge, detail = counts.badge_documents(
        41000,
        {'conda-forge': 2000, 'bioconda': 345},
        now=datetime.datetime(2026, 12, 28),
    )
    assert badge == {
        'schemaVersion': 1,
        'label': 'total downloads',
        'message': '43.3k',
        'color': 'blue',
        'cacheSeconds': 86400,
    }
    assert (
        detail['total'] == 43345
        and detail['measured_at'] == '2026-12-28T00:00:00Z'
    )


@pytest.mark.parametrize(
    'count, text',
    [
        (0, '0'),
        (950, '950'),
        (1000, '1k'),
        (12345, '12.3k'),
        (4500000, '4.5M'),
        (2 * 10**9, '2B'),
    ],
)
def test_abbreviate(counts, count, text):
    assert counts.abbreviate(count) == text


def test_unknown_project_and_missing_key(counts, monkeypatch, tmp_path):
    with pytest.raises(ValueError):
        counts.pypi_total('secret', fake_opener({}, []))
    monkeypatch.delenv('PEPY_API_KEY', raising=False)
    with pytest.raises(SystemExit):
        counts.main(str(tmp_path))
