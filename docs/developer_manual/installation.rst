===========================
Installation for developers
===========================

The development of Capytaine mostly happens on Linux or Windows Subsystem for Linux (WSL).
You can find below some instructions to compile Capytaine on macOS or Windows.
These instruction are not updated regularly and might be out-of-date.
Please open an issue on Github if you need help.

Previous versions of this documentation recommended the use of Conda_ (or Mamba_) to develop Capytaine.
This is not really necessary on Linux, where it might be simpler and faster to use a PyPI-based workflow.
Conda might nonetheless be useful on Windows in order to install development tools such as `git`, `just` or a C++ compiler.

.. _Conda: https://conda.io
.. _Mamba: https://mamba.readthedocs.io/en/latest/


Installation for development using `pip` on Linux or WSL
--------------------------------------------------------

As of February 2025, the build backend used by Capytaine since version 2.0 (meson-python_) is not fully compatible with some modern tools such as `uv` for development (see https://github.com/astral-sh/uv/issues/10214).

.. _meson-python: https://mesonbuild.com/meson-python/index.html

You might need to have Python installed as well as common development tools such as ``git``, a C++ compiler (``g++`` or ``clang++``) and ``just``.
On Ubuntu or Debian, this can be done with::

    sudo apt install python3 python3-pip python3-venv python-is-python3 git g++ just

Not that ``just`` is only available in this way in recent versions of Ubuntu (24.04 and newer) and Debian (13 and newer).

Get the source code from Github using ``git``::

    git clone https://github.com/capytaine/capytaine
    cd capytaine

If you wish to contribute to the project, you might want to create a fork of the project and clone it using the SSH interface (see Github's documentation for more details).
Let us create a virtual environment in which the development version of Capytaine and its dependencies will be installed, such as::

    python -m venv /tmp/capy_dev_venv

Note that the build-system used by Capytaine does not like the use of virtual environment in the same directory as the source code (https://github.com/capytaine/capytaine/issues/396).

Activate the virtual environment with::

    source /tmp/capy_dev_venv/bin/activate  # with bash shell, change accordingly for other shell

To prepare the development environment, we'll install the required dependencies.
Assuming you have a recent enough version of ``pip``, this can be done with::

    pip install --group editable_install

and then build Capytaine in editable mode::

    pip install --no-build-isolation --editable .

The above two commands can also be executed by typing::

    just editable_install

As long as the virtual environment is activated, every import of Capytaine in Python will use the development version in this directory.
All change made to the source code should automatically affects the
installed package. (You may need to restart you Python interpreter, but
rerunning `pip install` should not be necessary.)

Call for instance the following line to check that Capytaine has been correctly installed::

    python -c 'import capytaine as cpt; print(cpt.__version__)'


Installation for development using Conda
----------------------------------------

If you are for instance on Windows, it is recommended to use Conda_ (or the alternative implementation with the same user interface Mamba_) as package manager and virtual environment manager to install Capytaine for development.
Let us first `create a new virtual environment <https://conda.io/docs/user-guide/tasks/manage-environments.html>`_ with::

    conda create --name capy_dev python pip
    conda activate capy_dev

By default, Conda will install the latest version of Python.

If ``git`` is not available in your environment, you can install it through ``conda``::

    conda install -c conda-forge git

Then the source code can be downloaded using ``git`` with::

    git clone https://github.com/capytaine/capytaine
    cd capytaine

Alternatively, the source code can be directly downloaded from Github web interface.

Several options are available to get a C++ compiler.
Please choose below the most relevant to your case.

.. tabs::
   .. tab:: Linux or WSL

       You can install ``g++`` with the package
       manager of your distribution. For instance on Debian or Ubuntu::

           sudo apt install g++

       Alternatively, a C++ compiler is also available from the ``conda-forge``
       channel of the Conda package repository::

           conda install -c conda-forge cxx-compiler


   .. tab:: macOS

       The default ``clang++`` from Xcode Command Line Tools is sufficient::

           xcode-select --install

       Make sure that the compiler is in your path (e.g.,
       :code:`which clang++`).


   .. tab:: Windows (MSVC)

      Install Microsoft Visual Studio with C++ support:

           * https://visualstudio.microsoft.com/downloads/
           * During installation check the box to include :code:`Desktop development with C++`

      Alternatively, the MSVC toolchain can be installed via ``conda``::

           conda install -c conda-forge cxx-compiler


Once you have a C++ compiler installed, the same instructions as above can be used to install the Python dependencies of Capytaine::

    pip install --group editable_install

and then build Capytaine in editable mode::

    pip install --no-build-isolation --editable .

If ``just`` is not available in your environment, you can install it through ``conda``::

    conda install -c conda-forge just

and simply use the following line to install Capytaine in editable mode in your conda environment::

    just editable_install

You can check that the package is installed by running::

    python -c 'import capytaine as cpt; print(cpt.__version__)'


Building the documentation
--------------------------

In a ``pip`` or ``conda`` virtual environment (which can be the same as above or a different one), install Capytaine with the extra dependencies ``docs``::

    pip install --group docs
    pip install .[optional]

Then run the ``make`` command in the ``docs/`` directory::

    make --directory="./docs/"

and the documentation will be built in the ``docs/_build`` directory.

Alternatively, use::

    just build_docs
