Getting Started
===============

A Postgresql instance must be running with a database for sbsearch data.


Installing sbsearch
-------------------

The recommended way to install sbsearch is use a Python virtual environment.  The ``build_venv.sh`` script can be used for this purpose:

.. code:: bash

    bash build_venv.sh <path>

Where ``<path>`` is the base directory of the (new) virtual environment.  Use ``--help`` to see other options.

The script will:

1. Test if ``<path>`` exists, and if not, creates the directory with a new Python virtual environment.
2. Builds and installs the S2 Geometry library.
3. Builds and installs sbsearch.

For more details see :ref:`installation`.


General sbsearch configuration
------------------------------

sbsearch can be configured, in order of increasing precedence:

1. through environment variables
2. with a .env file
3. with command line parameters

There are currently two global configuration items:

* the database connection URI, using the `same format as libpq <https://www.postgresql.org/docs/current/libpq-connect.html#LIBPQ-CONNSTRING>`_, e.g., "postgresql:///sbsearch"
* the name of a file for logging


Environment variables
^^^^^^^^^^^^^^^^^^^^^

The two configuration items can be specified in your shell's environment with the variables SBS_DATABASE and SBS_LOG_FILE.  For example, with bash:

.. code:: bash

    export SBS_DATABASE=postgresql:///sbsearch
    export SBS_LOG_FILE=sbsearch.log


.env files
^^^^^^^^^^

The .env file format is one variable per line, with an equals size separating the variable and value.  For example:

.. code:: text

    SBS_DATABASE=postgresql:///sbsearch
    SBS_LOG_FILE=sbsearch.log


Command-line
^^^^^^^^^^^^

sbsearch commands take two global options, ``-D`` or ``--database`` for the database URI, and ``-L`` or ``--log-file`` for the log file:

.. code:: bash

    sbs-configure --database=postgresql:///sbsearch --log-file=sbsearch.log


Database configuration
----------------------

Use the `sbs-configure` command to initialize the database:

.. code:: bash

    $ sbs-configure --create

    Current index setup:
      Maximum spatial cells: 8
      Minimum spatial level: 4 (5.22542 deg)
      Maximum spatial level: 12 (0.0204118 deg)

Use ``sbs-configure --help`` to show additional options, such as specifying the database cell ranges.  This documentation will be updated with S2 Cell statistics for the sky.  For now, see the S2 Geometry site for `S2 cell sizes <https://s2geometry.io/resources/s2cell_statistics>`_ on the surface of the Earth.
