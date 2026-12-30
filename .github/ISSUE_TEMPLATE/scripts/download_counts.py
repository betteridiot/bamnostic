"""Add up bamnostic's downloads from PyPI and conda, for a "total downloads" badge.

Sources, all of which report all-time totals:

* PyPI, through the pepy.tech API (needs a free API key in ``PEPY_API_KEY``; pepy counts
  downloads from PyPI and its known mirrors);
* anaconda.org, for each conda channel in ``CONDA_CHANNELS`` that carries the package
  (anaconda.org counts every download of every build; channels without the package are
  skipped).

The script writes two files into the output folder:

* ``downloads.json``: the total, in the format of a shields.io endpoint badge
  (https://shields.io/badges/endpoint-badge);
* ``downloads_detail.json``: the count from each source and when it was taken.

Usage::

    PEPY_API_KEY=... python .github/scripts/download_counts.py OUTPUT_FOLDER

It runs weekly in ``.github/workflows/download-badge.yml``. Standard library only.
"""

import datetime
import json
import os
import sys
import urllib.error
import urllib.request

PACKAGE = 'bamnostic'
CONDA_CHANNELS = ('conda-forge', 'anaconda', 'bioconda')
PEPY_URL = 'https://api.pepy.tech/api/v2/projects/{package}'
ANACONDA_URL = 'https://api.anaconda.org/package/{channel}/{package}'
TIMEOUT_SECONDS = 30


def fetch_json(url, headers=None, opener=urllib.request.urlopen):
    """Fetch and decode a JSON document; return None if it does not exist (HTTP 404)."""
    request = urllib.request.Request(
        url,
        headers=dict(
            headers or {}, **{'User-Agent': 'bamnostic-download-badge'}
        ),
    )
    try:
        with opener(request, timeout=TIMEOUT_SECONDS) as response:
            return json.loads(response.read().decode('utf-8'))
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return None
        raise


def pypi_total(api_key, opener=urllib.request.urlopen):
    """All-time PyPI downloads according to pepy.tech."""
    document = fetch_json(
        PEPY_URL.format(package=PACKAGE), {'X-API-Key': api_key}, opener
    )
    if document is None:
        raise ValueError(
            'pepy.tech does not know the package {}'.format(PACKAGE)
        )
    return int(document['total_downloads'])


def conda_totals(opener=urllib.request.urlopen):
    """All-time downloads in each conda channel that carries the package."""
    totals = {}
    for channel in CONDA_CHANNELS:
        document = fetch_json(
            ANACONDA_URL.format(channel=channel, package=PACKAGE),
            opener=opener,
        )
        if document is not None:
            totals[channel] = sum(
                int(build.get('ndownloads', 0))
                for build in document.get('files', [])
            )
    return totals


def abbreviate(count):
    """Format a count the way download badges do: 950, 12.3k, 4.5M."""
    for limit, suffix in ((10**9, 'B'), (10**6, 'M'), (10**3, 'k')):
        if count >= limit:
            value = (
                '{:.1f}'.format(count / float(limit)).rstrip('0').rstrip('.')
            )
            return value + suffix
    return str(count)


def badge_documents(pypi, conda, now=None):
    """Build the shields.io endpoint document and the per-source detail document."""
    total = pypi + sum(conda.values())
    timestamp = (now or datetime.datetime.now(datetime.timezone.utc)).strftime(
        '%Y-%m-%dT%H:%M:%SZ'
    )
    badge = {
        'schemaVersion': 1,
        'label': 'total downloads',
        'message': abbreviate(total),
        'color': 'blue',
        'cacheSeconds': 86400,
    }
    detail = {
        'package': PACKAGE,
        'total': total,
        'pypi (pepy.tech)': pypi,
        'conda (anaconda.org)': conda,
        'measured_at': timestamp,
    }
    return badge, detail


def main(output_folder):
    api_key = os.environ.get('PEPY_API_KEY')
    if not api_key:
        sys.exit(
            'Set PEPY_API_KEY (a free key from https://pepy.tech, stored as a repository secret)'
        )
    badge, detail = badge_documents(pypi_total(api_key), conda_totals())
    if not os.path.isdir(output_folder):
        os.makedirs(output_folder)
    for name, document in (
        ('downloads.json', badge),
        ('downloads_detail.json', detail),
    ):
        with open(os.path.join(output_folder, name), 'w') as handle:
            json.dump(document, handle, indent=2, sort_keys=True)
            handle.write('\n')
    print(json.dumps(detail, indent=2, sort_keys=True))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else '.')
