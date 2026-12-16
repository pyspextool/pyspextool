.. Batch reduction instructions.


Batch Reduction
===============

.. toctree
   :maxdepth: 3

This page will describe the batch reduction instructions. You can also find a set of instructions at `this page <https://docs.google.com/document/d/1Gvtut3LX2xGovEj0vIN0D9VaL2oJI1X1iYfMBcPUNRg/edit?tab=t.0#heading=h.jmm7ut7g9i0l>`_.


Batch reduction via command line
--------------------------------

Basic workflow
^^^^^^^^^^^^^^

* Download and organized data
* Generate log
* Generate driver file
* Run extractions
* Check outputs on QA page

Getting set up
^^^^^^^^^^^^^^

* download pyspextool
* activate environment
* set up alias and check it worked
* try on test data

Downloading and organzing data from IRTF or IRSA
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* from IRTF
* from IRSA
* batch script to organize

Running batch: log generation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* initial call and outputs
* checking log - common issues

Running batch: driver file generation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* structure of driver file
* common issues
* optional parameters

Running batch: reduction sequence
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* process calibration files
* pairwise substrction and profile check
* order - standards then science targets
* source identification and tracing
* source extraction
* spectral combination
* telluric and flux calibration - fixed verus moving
* order merging
* file renaming

Running batch: checking outcomes
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* QA page organization
* things to look for


Command line options
^^^^^^^^^^^^^^^^^^^^
* list of optional commands

Batch reduction via Jupyter notebook
------------------------------------

* instructions?


Contents
--------

.. toctree::
   :maxdepth: 2
   :caption: Contents:
    index
    api


*Search*

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`

