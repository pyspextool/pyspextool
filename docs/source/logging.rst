.. Logging and verbosity.

Logging
=======

pyspextool reports progress through Python's standard :mod:`logging` module.
Every module logs to the ``pyspextool`` logger (or a child such as
``pyspextool.extract.make_flat``), so a single setting controls the whole
package. Messages are printed to the screen as ``LEVEL: message``.

Controlling the amount of output
--------------------------------

The ``verbose`` and ``debug`` keywords of :func:`pyspextool.pyspextool_setup`
set the level:

.. list-table::
   :header-rows: 1

   * - ``verbose``
     - ``debug``
     - Logging level
     - What you see
   * - ``True`` (or ``None``, the default)
     - ``False`` (default)
     - INFO
     - Progress messages, warnings, errors
   * - ``False``
     - ``False`` (default)
     - WARNING
     - Warnings and errors only
   * - any
     - ``True``
     - DEBUG
     - Everything, including detailed debugging output

``debug=True`` overrides ``verbose``.

Turning on debug messages
-------------------------

Pass ``debug=True`` to setup::

   from pyspextool import pyspextool_setup

   pyspextool_setup(debug=True)

To change the level after setup (for example in a notebook), use
:func:`pyspextool.set_log_level`, which takes a case-insensitive name
(``"debug"``, ``"info"``, ``"warning"``, ``"error"``) or a :mod:`logging`
constant such as ``logging.DEBUG``::

   import pyspextool

   pyspextool.set_log_level("debug")

Running ``pyspextool_setup`` again resets the level from ``verbose`` and
``debug``.

Using your own logging configuration
------------------------------------

The ``pyspextool`` logger has its own stderr handler and does not pass
messages on to the root logger, so calling ``logging.basicConfig`` will not
change pyspextool's output or duplicate it. To send messages elsewhere, add a
handler to the pyspextool logger, for example to also write a log file::

   import logging

   handler = logging.FileHandler("pyspextool.log")
   logging.getLogger("pyspextool").addHandler(handler)
