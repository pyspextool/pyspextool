.. pyspextool documentation master file, created by
   sphinx-quickstart on Thu Dec  3 09:01:01 2026.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

.. _Rayner et al. (2003): https://scixplorer.org/abs/2003PASP..115..362R/abstract`
.. _SpeX spectrograph: https://scixplorer.org/abs/2003PASP..115..362R/abstract`
.. _Cushing et al. (2004): https://scixplorer.org/abs/2004PASP..116..362C/abstract`
.. _Spextool: https://scixplorer.org/abs/2004PASP..116..362C/abstract`
.. _Cushing et al. (2026): https://zenodo.org/records/24667362`

pyspextool: The python SpeX reduction pipeline
===============================================

pyspextool is a python-based spectral access designed to reduce IRTF/`SpeX spectrograph`_ data, particularly in a batch reduction mode.
It is a pythonized and much-improved version of the IDL `Spextool`_ package developed by `Cushing et al. (2004)`_.

Installation
------------

1. Setup your computer and install miniforge if you haven't already: Follow Steps 0-2 of the `Astropy Workshop Setup instructions <https://github.com/astropy/astropy-workshop/tree/main/00-Install_and_Setup>`_ to install WSL (if using Windows) and to install conda with miniforge.

2. Make a ``pyspextool`` conda environment with Python 3.12 (pySpextool requires Python 3.11 or 3.12)::
   
      conda create -n pyspextool python=3.12

3. Activate the new environment::
   
      conda activate pyspextool

4. Install the ``pyspextool`` package from PyPI using `pip`. This also installs the other Python packages that ``pyspextool`` depends upon::
   
      pip install pyspextool

5. Install other Python packages: If you want to use Jupyter notebooks or other Python tools with ``pyspextool``, you need to install them in the new environment. For example::
   
      pip install jupyterlab


Dependencies
------------

pyspextool uses the following external packages, which are automatically downloaded when using the ``pip`` install:

    * `astropy <http://www.astropy.org/>`_
    * `astroquery <https://astroquery.readthedocs.io/en/latest/>`_
    * `dust_extinction <https://dust-extinction.readthedocs.io/en/latest//>`_
    * `git_lfs <https://git-lfs.com/>`_
    * `importlib_resources <https://pypi.org/project/importlib-resources/>`_
    * `jinja2 <https://jinja.palletsprojects.com/en/stable/>`_
    * `matplotlib <http://matplotlib.org/>`_
    * `numpy <http://www.numpy.org/>`_
    * `pandas <http://pandas.pydata.org/>`_
    * `pooch <https://www.fatiando.org/pooch/dev/>`_
    * `regions <http://pandas.pydata.org/>`_
    * `scipy <https://docs.astropy.org/projects/regions/en/stable/>`_
    * `specutils <https://docs.astropy.org/projects/specutils/en/stable/>`_

Using the example notebooks
---------------------------

1. The Jupyter notebook tutorials are under ``notebooks/`` folder, and are available for pre-upgraded and upgraded SpeX Prism, SXD, and LXD data.

2. Follow the instructions above to download the test data which will be saved under ``tests/test_data/``. To use the data in a Jupyter notebook, clone the `test_data <https://github.com/pyspextool/test_data>`_ repository::
   
      git clone git@github.com:pyspextool/test_data.git


The raw and processed example data products are available under ``tests/test_data/raw/`` and ``tests/test_data/processed/`` respectively. The data products include the ``cal`` (calibration data), ``proc`` (processed data), and ``qa`` (quality assurance plots).

3. While you should be able to run the Jupyter notebook tutorials without changing the output paths, users are encouraged to move the data folder and rename the output paths. The default saving directory is ``/test_pyspextool/test_data/processed/``.



Citing pyspextool
-----------------


The authors are currently finalizing a JOSS publication for the code; meanwhile, please consider citing the Zenodo link for the most recent code version: `Cushing et al. (2026)`_ 


Acknowledgements
----------------


pyspextool was developed by Michael Cushing, Adam Burgaser, Kelle Cruz, Christopher Theissen, Cristina Thomas, Chihchun "Dino" Hsu, and John Rayner, with contributions by Christian Aganze, Vivian Liu, Jean Marroquin, anf Evan Watson.

This project has been supported by the National Aeronautics and Space Administration under Grant No. 80NSSC22K0490.


Contents
--------

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   batch
   parameters
   logging
   api
   
*Search*

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
