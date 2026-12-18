.. Logging and verbosity.

Logging
=======

pyspextool reports progress through Python's standard :mod:`logging` module.
Every module logs to the ``pyspextool`` logger (or a child such as
``pyspextool.extract.make_flat``), so a single setting controls the whole
package. Messages are printed to the screen as ``LEVEL: message``.

Controlling the amount of output
--------------------------------

The ``verbose`` keyword of :func:`pyspextool.pyspextool_setup` sets the
default level:

* ``verbose=True``: INFO messages and above are shown (progress information).
* ``verbose=False``: only WARNING messages and above are shown.

Turning on debug messages
-------------------------

Call :func:`pyspextool.set_log_level` *after* ``pyspextool_setup``, because
setup applies its own ``verbose`` choice::

   import pyspextool
   from pyspextool import pyspextool_setup

   pyspextool_setup()
   pyspextool.set_log_level("debug")   # or "info", "warning", "error"

The level may be a case-insensitive name or a :mod:`logging` constant such as
``logging.DEBUG``.

Using your own logging configuration
------------------------------------

The ``pyspextool`` logger has its own stderr handler and does not pass
messages on to the root logger, so calling ``logging.basicConfig`` will not
change pyspextool's output or duplicate it. To send messages elsewhere, add a
handler to the pyspextool logger, for example to also write a log file::

   import logging

   handler = logging.FileHandler("pyspextool.log")
   logging.getLogger("pyspextool").addHandler(handler)
