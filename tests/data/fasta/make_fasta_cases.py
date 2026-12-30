"""Write awkward FASTA files and record what htslib (pysam) makes of them.

Run from this folder with pysam installed: ``python make_fasta_cases.py``. Writes each
``*.fa`` file, its ``.fai`` from ``samtools faidx``, and ``expected.json`` with
``pysam.FastaFile`` answers for a set of regions (or the error htslib raises).
"""

import json
import os

import pysam

CASES = {
    # several sequences with descriptions; the last line of each is short
    'described.fa': '>alpha first sequence\nACGTACGTAC\nGTACGTACGT\nACG\n>beta\nTTTTTGGGGG\nCC\n',
    # Windows line endings
    'crlf.fa': '>one\r\nACGTACGTAC\r\nGTACG\r\n>two desc\r\nGGGGGCCCCC\r\nAAAAATTTTT\r\nN\r\n',
    # an empty sequence between two others
    'empty_middle.fa': '>first\nACGT\n>empty\n>last\nGGCCAATT\nGG\n',
    # lower case and IUPAC codes are kept as written
    'mixed_case.fa': '>mix\nacgtNNRYacgt\nKMSW\n',
    # one-character names, as in human assemblies (1-22, X, Y)
    'short_names.fa': '>1\nACGTACGTAA\nCC\n>X\nGGGGTTTT\n',
    # one base per line
    'one_per_line.fa': '>single\nA\nC\nG\nT\nN\nA\n',
}
INVALID = {
    # a sequence whose lines differ in length before the last line: samtools refuses it
    'ragged.fa': '>ragged\nACGTACGT\nACG\nACGTACGT\n',
    # no sequences at all: samtools cannot build an index
    'no_sequences.fa': '',
}
REGIONS = [None, (0, 1), (0, 10), (5, 15), (9, 11), (10, 10), (3, 1000)]


def main():
    expected = {}
    for name, text in CASES.items():
        with open(name, 'wb') as handle:
            handle.write(text.encode('ascii'))
        pysam.faidx(name)
        fasta = pysam.FastaFile(name)
        answers = {
            'references': list(fasta.references),
            'lengths': list(fasta.lengths),
            'fetch': [],
        }
        for reference in fasta.references:
            for region in REGIONS:
                if region is None:
                    answers['fetch'].append(
                        [reference, None, None, fasta.fetch(reference)]
                    )
                else:
                    answers['fetch'].append(
                        [
                            reference,
                            region[0],
                            region[1],
                            fasta.fetch(reference, *region),
                        ]
                    )
        expected[name] = answers
    for name, text in INVALID.items():
        with open(name, 'wb') as handle:
            handle.write(text.encode('ascii'))
        try:
            pysam.faidx(name)
            expected[name] = {'error': None}
        except Exception as error:
            expected[name] = {'error': type(error).__name__}
        if os.path.exists(name + '.fai'):
            os.remove(name + '.fai')
    with open('expected.json', 'w') as handle:
        json.dump(expected, handle, indent=1, sort_keys=True)


if __name__ == '__main__':
    main()
