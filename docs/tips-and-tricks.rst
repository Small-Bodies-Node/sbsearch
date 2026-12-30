Tips and tricks
===============

Postgresql settings
-------------------

With larger data sets (>10M?), sbsearch will `benefit from having more memory <https://techcommunity.microsoft.com/blog/adforpostgresql/optimizing-query-performance-with-work-mem/4196408>`_ for some operations.  For example:

.. code-block:: sql

    ALTER DATABASE sbsearch SET work_mem = '64MB';


Horizons and comet orbits
-------------------------

Comet orbits vary with time, such that a single orbital solution may not be valid for every observed apparition.  sbsearch uses Horizons's `"closest apparition" (CAP) <https://ssd.jpl.nasa.gov/horizons/manual.html#select>`_ parameter for orbit selection.  Specifically, the last date of an ephemeris request is given as the CAP parameter, and Horizons selects the orbit valid for the apparition before this date.  It may take some thought to carefully select start and end dates to ensure that a valid orbit is obtained for the ephemeris period in question.