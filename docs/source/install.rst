Installation
------------

bamnostic is pure Python with no dependencies beyond the standard library. Choose one of
the following.

From conda-forge
~~~~~~~~~~~~~~~~

.. code-block:: bash

    conda install -c conda-forge bamnostic

From the Python Package Index (`PyPI <https://pypi.org/project/bamnostic/>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    pip install bamnostic

    # without administrator rights
    pip install --user bamnostic

Straight from GitHub
~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    pip install git+https://github.com/betteridiot/bamnostic.git

From a clone, for development
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    git clone https://github.com/betteridiot/bamnostic.git
    cd bamnostic
    pip install -e .
    pip install pytest      # to run the tests; see "Running the tests"
