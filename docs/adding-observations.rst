Adding observations
===================

Format your observational data in a JSON or CSV file.  The file specification can be described with `sbs-observation --format-help`.  With the data formatted, it is added to the database with::

    $ sbs-observation add <file>

When adding many observations, it may be faster to drop the observations indices and re-build them when finished.  This is done with the `-i` option::

    $ sbs-observation add -i <file>

If adding many observations over several files, use the `sbs-configure` to drop and rebuild the indices:

.. code:: bash

    $ sbs-configure --drop
    Current index setup:
      Maximum spatial cells: 8
      Minimum spatial level: 4 (5.22542 deg)
      Maximum spatial level: 12 (0.0204118 deg)
    
    Dropping observations indices.
    $ sbs-observations add observations1.csv
    $ sbs-observations add observations2.csv
    $ sbs-observations add observations3.csv
    $ sbs-configure --reindex


Adding observations with custom code
------------------------------------

You might also consider adding observations with custom code, which can be useful for complex data sources, or to avoid formatting the source data twice.  See extras/sbs-add-lsst for an example.
