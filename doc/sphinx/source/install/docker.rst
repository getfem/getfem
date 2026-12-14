.. include:: ../replaces.txt

.. highlight:: none

.. _ud-install-docker:

Docker images of the Python interface
=====================================

Docker images of |gf| are published on `Docker Hub <https://hub.docker.com/>`_:

- `getfemdoc/getfem <https://hub.docker.com/r/getfemdoc/getfem>`_

.. hint::

   To run a Python script with the development version::

      $ docker run --rm -v `pwd`:/work getfemdoc/getfem:latest /venv/bin/python3 script.py

   To run the Python interpreter with the development version::

      $ docker run --rm -v `pwd`:/work -t -i getfemdoc/getfem:latest /venv/bin/python3

   To run a Python script with version 5.4::

      $ docker run --rm -v `pwd`:/work getfemdoc/getfem:v5.4 /venv/bin/python3 script.py

   To run the Python interpreter with version 5.4::

      $ docker run --rm -v `pwd`:/work -t -i getfemdoc/getfem:v5.4 /venv/bin/python3

