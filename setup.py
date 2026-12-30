from setuptools import setup
import os


def get_version():
    here = os.path.abspath(os.path.dirname(__file__))
    with open(os.path.join(here, 'bamnostic', 'version')) as version_file:
        return version_file.read().strip()


def readme():
    path = os.path.dirname(__file__) or '.'
    with open(os.path.join(path, 'README.rst')) as rst:
        return rst.read()


setup(
    name='bamnostic',
    version=get_version(),
    description='Pure Python, OS-agnostic reading, writing and indexing of SAM, BAM and CRAM files',
    long_description=readme(),
    long_description_content_type='text/x-rst',
    url='https://github.com/betteridiot/bamnostic/',
    author='Marcus D. Sherman',
    author_email='mdsherman@betteridiot.tech',
    license='BSD-3-Clause',
    extras_require={
        'test': [
            'pytest<5; python_version < "3"',
            'pytest; python_version >= "3"',
        ]
    },
    packages=['bamnostic', 'bamnostic.data'],
    package_data={
        'bamnostic': ['version', 'py.typed', '*.pyi'],
        'bamnostic.data': ['*'],
    },
    classifiers=[
        'Development Status :: 5 - Production/Stable',
        'Intended Audience :: Developers',
        'Intended Audience :: End Users/Desktop',
        'Intended Audience :: Science/Research',
        'Intended Audience :: Information Technology',
        'Natural Language :: English',
        'Operating System :: Unix',
        'Operating System :: Microsoft :: Windows',
        'Operating System :: MacOS',
        'Programming Language :: Python :: 2',
        'Programming Language :: Python :: 2.7',
        'Programming Language :: Python :: 3',
        'Programming Language :: Python :: 3.6',
        'Programming Language :: Python :: 3.7',
        'Programming Language :: Python :: 3.8',
        'Programming Language :: Python :: 3.9',
        'Programming Language :: Python :: 3.10',
        'Programming Language :: Python :: 3.11',
        'Programming Language :: Python :: 3.12',
        'Programming Language :: Python :: 3.13',
        'Programming Language :: Python :: 3.14',
        'Programming Language :: Python :: Implementation :: CPython',
        'Programming Language :: Python :: Implementation :: PyPy',
        'Topic :: Scientific/Engineering',
        'Topic :: Scientific/Engineering :: Information Analysis',
    ],
    keywords='SAM BAM CRAM BAI CSI CRAI tabix pysam htslib genomics bioinformatics',
    include_package_data=True,
    zip_safe=False,
)
