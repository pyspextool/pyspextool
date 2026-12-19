.. User parameter files.

Customizing parameters with a ``parameters.toml`` file
======================================================

pyspextool reads its default parameters from a `TOML <https://toml.io>`_ file
that ships with the package (``src/pyspextool/parameters.toml``). It holds the
instrument, the file extension and suffix used to find raw files, the
quality-assurance (QA) plot settings, and the options for each reduction step.

You can override any of these defaults without editing the package by putting
your own file called ``parameters.toml`` in a directory of your choice and
passing that directory to :func:`pyspextool.pyspextool_setup` with the
``toml_path`` keyword.

Writing a user file
-------------------

A user file only needs the parameters you want to change. Use the same table
names as the package file. For example, to write QA plots as PDFs instead of
PNGs, create ``parameters.toml`` containing::

   [setup.plot]
   qa_extension='.pdf'

Then point setup at the directory that holds it::

   from pyspextool import pyspextool_setup

   pyspextool_setup(instrument='spex', toml_path='/path/to/my/toml/')

The file must be named exactly ``parameters.toml``.

Order of precedence
-------------------

Values are resolved from lowest to highest priority:

1. The package defaults (``parameters.toml`` in the pyspextool package).
2. Your user ``parameters.toml`` in ``toml_path``.
3. Keywords passed directly to :func:`pyspextool.pyspextool_setup`
   (``instrument``, ``verbose``, ``qa_show``, ``qa_write``, ``qa_extension``,
   and so on).

If ``toml_path`` is not given, or the directory has no ``parameters.toml``,
the package defaults are used. A missing file is not an error. It is logged
at the INFO level (see :doc:`logging`).

