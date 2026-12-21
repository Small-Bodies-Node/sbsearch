.. _installation:

Installation
============

Requirements:

* cmake >=3.22
* g++
* libpqxx 7.8+
* libcurl4
* openssl
* libgtest
* Boost C++ >= 1.81
    * Boost.Json
    * Boost.Program_options
* Python
* Postgresql


Single-script build
-------------------

The script ``build_venv.sh`` builds S2 and sbsearch within a new virtual environment under the ``.venv`` directory:

.. code:: bash

    BOOST_ROOT=/path/to/boost build_venv.sh


Here, we have specified the path to the Boost root directory. If a specific version of python is needed use the `--python` option. To build a development environment, use the ``--dev`` option.  To set the virtual environment prompt label, use ``--prompt``.


Manual build
------------

sbsearch and s2geometry should be compiled with the same C++ standard. See s2geometry's installation instructions, or use the ``build_s2.sh`` script:

.. code:: bash
    
    build_s2.sh /path/to/s2installation

Then compile sbsearch, using the path to the S2 installation (e.g., the same as
used in the ``build_s2`` script):

.. code:: bash

    mkdir build
    cd build
    cmake -DCMAKE_PREFIX_PATH=/path/to/s2installation  -DCMAKE_INSTALL_PREFIX=/path/to/sbsearch-installation ..
    make -j$(nproc)
    make install

Another possibly useful option is ``-DBOOST_ROOT=/path/to/boost``
