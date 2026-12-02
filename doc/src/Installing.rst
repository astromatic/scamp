.. File Installing.rst

Installing the software
=======================

Hardware requirements
---------------------

|SCAMP| runs in (ANSI) text-mode from a shell. A window system is
not necessary for basic operation.

The amount of memory required depends mostly on the size of the input
catalogues and on the number of exposures and
astrometric “contexts” (stable instruments) involved in the astrometric
solution. Each detection in the input catalogues amounts to about 140 bytes,
plus a few tens of kbytes for every FITS table. To this one
should add the memory space used by the normal equation matrix, which is
:math:`8 \times N_{\rm T}^2` bytes, with, in the default |SCAMP|
configuration,

.. math::

   N_{\rm T} = N_{\rm ast} \times N_{\rm arr} \times N_{\rm P_{arr}}
       + (N_{\rm exp} - N_{\rm ast}) \times N_{\rm P_{foc}},

where :math:`N_{\rm arr}` is the number of focal plane arrays
(extensions) in each exposure, :math:`N_{\rm P_{arr}}` the number of
polynomial terms describing the static distortion pattern of each array
(20 for a :math:`3^{\rm rd}` in :math:`x` and :math:`y`),
:math:`N_{\rm P_{\rm foc}}` the number of polynomial terms for the
exposure\-dependent focal plane distortion pattern, and :math:`N_{\rm exp}`
the number of exposures. Actually one should probably double the memory space
used by the normal equation matrix to account for buffers in the ATLAS library.
It is not uncommon to see memory usage amounting to gigabytes when
many large mosaic exposures are involved. For instance, computing an astrometric
solution with :math:`N_{\rm P_{arr}}=60` and :math:`N_{\rm P_{\rm foc}}=6` for
a set of 500 exposures of a 60-CCD camera, each with 10,000 detections, spread
over three runs and five bands, may consume as much as 8GB of memory.

Although multiple CPU cores are not required for running |SCAMP|, they can
dramatically reduce execution time, especially when the solution is computed
over a large number of exposures.

Obtaining |SCAMP|
-----------------

For Linux users, the simplest way to have |SCAMP| up and running is to install
the standard binary package the comes with your Linux distribution. Run, e.g.,
``apt-get install scamp`` (on Debian) or ``dnf install scamp`` (Fedora) and
|SCAMP|, as well as all its dependencies, will automatically be installed. If
you decided to install the package this way you may skip the following and move
straight to the :ref:`next section <using_SCAMP>`.

However if |SCAMP| is not available in your distribution, or to obtain the most
recent version, the |SCAMP| source package can be downloaded from `the official
GitHub repository <https://github.com/astromatic/scamp>`_ . One may choose
`one of the stable releases <https://github.com/astromatic/scamp/releases>`_,
or for the fearless, `a copy of the current master development branch
<https://github.com/astromatic/scamp/archive/master.zip>`_.

Software requirements
---------------------

|SCAMP| has been developed on `GNU/Linux <http://en.wikipedia.org/wiki/Linux>`_
machines and should compile on any
`POSIX <http://en.wikipedia.org/wiki/POSIX>`_-compliant system (this includes
macOS, see below, and `Cygwin <http://www.cygwin.com>`_ on |Windows|_, at the
price of some difficulties with the configuration), provided
that the *development* packages of the following libraries have been installed:

* |ATLAS|_ V3.6 and above, or OpenBLAS with LAPACKe [#atlas_install]_,
* |FFTw|_ V3.0 and above [#fftw_install]_,
* `cURL <https://curl.se>`_ (libcurl), for querying reference catalogues on the
  web,
* |PLPlot|_ V5.9 and above.

|PLPlot| is only required for producing diagnostic plots (use the
``--disable-plplot`` :program:`configure` option to build without it). Note
that |ATLAS|/OpenBLAS and |FFTw| are not necessary if |SCAMP| is linked with
|Intel|'s |MKL|_ library. Building from the |GitHub| sources also requires the
GNU autotools (:program:`autoconf`, :program:`automake`, :program:`libtool`)
and :program:`pkg-config`. Running the test suite (``make check``) requires
Python 3 with the ``numpy`` and ``astropy`` modules.

On Fedora, the packages are, for instance:

.. code-block:: console

  $ sudo dnf install autoconf automake libtool pkgconf-pkg-config \
      atlas-devel fftw-devel libcurl-devel plplot-devel

On Red Hat Enterprise Linux 9 and its clones (e.g., AlmaLinux or Rocky Linux),
the same packages are available after enabling the EPEL and CRB repositories:

.. code-block:: console

  $ sudo dnf install epel-release
  $ sudo dnf config-manager --set-enabled crb

Version 10 of these distributions provides neither |ATLAS| nor |PLPlot|; use
``openblas-devel lapack-devel`` instead of ``atlas-devel``, and omit
``plplot-devel``.

On Debian/Ubuntu distributions:

.. code-block:: console

  $ sudo apt-get install autoconf automake libtool pkg-config \
      libopenblas-dev liblapacke-dev libfftw3-dev \
      libcurl4-openssl-dev libplplot-dev

(up to Debian 12 and Ubuntu 24.04, ``libatlas-base-dev`` may be used instead
of ``libopenblas-dev`` and ``liblapacke-dev``, see [#atlas_install]_; |ATLAS|
is no longer packaged in Debian 13 and Ubuntu 26.04).

On openSUSE (Tumbleweed):

.. code-block:: console

  $ sudo zypper install autoconf automake libtool pkgconf-pkg-config \
      libopenblas_pthreads-devel lapacke-devel fftw3-devel \
      fftw3-threads-devel libcurl-devel

On Arch Linux:

.. code-block:: console

  $ sudo pacman -S autoconf automake libtool pkgconf \
      openblas lapacke fftw curl

|PLPlot| is not part of the standard openSUSE and Arch Linux repositories;
without it, :program:`configure` deactivates the diagnostic plots.

On macOS, the libraries are best installed with `Homebrew <https://brew.sh>`_,
after installing Apple's command line tools:

.. code-block:: console

  $ xcode-select --install
  $ brew install autoconf automake libtool pkg-config \
      fftw openblas plplot

Homebrew's ``imagemagick`` package is optional; it provides the
:program:`convert` command used for anti-aliasing the diagnostic plots
(``CHECKPLOT_ANTIALIAS Y``). |ATLAS| and |MKL| are not available on macOS, and
Apple's Accelerate framework is not supported: |SCAMP| uses OpenBLAS there. No
:program:`configure` options are needed, as the Homebrew libraries are located
automatically through :program:`pkg-config`.

Installation
------------

To install from the |GitHub| source package, you must first uncompress the
archive:

.. code-block:: console

  $ unzip scamp-<version>.zip

A new directory called :file:`scamp-<version>` should now appear at the current
location on your disk. Enter the directory and generate the files required by
the `autotools <http://en.wikipedia.org/wiki/GNU_Build_System>`_, which the
package relies on:

.. code-block:: console

  $ cd scamp-<version>
  $ sh autogen.sh

A :program:`configure` script is created. This script has many options, which
may be listed with the ``--help`` option:

.. code-block:: console

  $ ./configure --help

No options are required for compiling with the default C compiler
(:program:`gcc` on Linux, :program:`clang` on macOS) if all the required
libraries are installed at their default locations (or, on macOS, with
Homebrew):

.. code-block:: console

  $ ./configure

Compared to the libraries above, the |MKL|_ libraries can give the |SCAMP|
executable a strong boost in performance, possibly in combination with the
|Intel| compiler (:program:`icx` or :program:`icc`), thanks to better
vectorized code. If the |MKL| is installed on your system [#geticc]_ , you can
take advantage of it using

.. code-block:: console

  $ ./configure --enable-mkl

With ``--enable-mkl``, :program:`configure` picks the |Intel| compiler if it is
found, and the default C compiler otherwise. On x86_64 Linux, the |MKL| can also
be used with :program:`gcc`; to select :program:`gcc` while an |Intel| compiler
is installed, run

.. code-block:: console

  $ ./configure --enable-mkl CC=gcc

The |MKL| is found through the ``MKLROOT`` environment variable (set, e.g., by
|Intel|'s :file:`setvars.sh` script) or at the standard locations of the Linux
distribution packages; an alternative path can be given with the
``--with-mkl-dir`` option.

Additionally, if the |SCAMP| binary is to be run on a different machine
that does not have the |MKL| installed (e.g., a cluster computing node), you
must configure a partially statically linked executable using

.. code-block:: console

  $ ./configure --enable-mkl --enable-auto-flags --enable-best-link

In all cases, |SCAMP| can now be compiled with

.. code-block:: console

  $ make -j

and the result can be checked by running the test suite in the source
directory:

.. code-block:: console

  $ make check

An :file:`src/scamp` executable is created. For system-wide installation, run
the usual

.. code-block:: console

  $ sudo make install

You may now check that the software is properly installed by simply
typing in your shell:

.. code-block:: console

  $ scamp

which will return the version number and other basic information (note that
some shells require the :program:`rehash` command to be run before making a
freshly installed executable accessible in the execution path).

.. [#atlas_install] By default, :command:`configure` uses |ATLAS| if it is
   usable and falls back to OpenBLAS otherwise. Use ``--enable-atlas`` or
   ``--enable-openblas`` to force one of them. Use the ``--with-atlas-libdir``
   and/or ``--with-atlas-incdir`` options (or ``--with-openblas-libdir`` and
   ``--with-openblas-incdir``) of the |SCAMP| :command:`configure` script to
   specify the library and include paths if the files are installed at unusual
   locations. On Debian/Ubuntu, :file:`cblas.h` is managed by
   :program:`update-alternatives` and may point to another library than
   |ATLAS|; in this case, :command:`configure` falls back to OpenBLAS. To use
   |ATLAS|, point the :file:`cblas.h` alternative to |ATLAS|, or use
   ``--with-atlas-incdir``.
.. [#fftw_install] Make sure that |FFTW| has been compiled with
   :command:`configure` options ``--enable-threads --enable-float``.
.. [#geticc] The Linux versions of the |Intel| compiler and |MKL| are
   `available for free to academic researchers, students, educators and open
   source contributors <http://software.intel.com/qualify-for-free-software>`_.
   Many Linux distributions also provide the |MKL| as a package (e.g.,
   ``libmkl-dev`` on Debian/Ubuntu).

.. include:: keys.rst

