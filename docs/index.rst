sbsearch documentation
======================

Search for solar system objects in astronomical surveys.

``sbsearch`` is designed for efficient searching of solar system small bodies (comets, asteroids) in large amounts of wide-field data. The guiding principle is to execute a fast and approximate search to narrow down the list of images and objects needed for a more-precise search. The search is based on an object's ephemeris, i.e., it identifies observations that cover an object's location in the sky.  It does not, however, determine if the object was detected or not.

sbsearch v4 is a complete re-write of v3, replacing most Python code with C++. The code is conceptually similar to but incompatible with previous versions.

Features:

* Basic metadata format that can be readily adapted for any survey dataset.

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   getting-started
   installation
   adding-observations
   tips-and-tricks