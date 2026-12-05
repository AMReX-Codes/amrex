.. role:: cpp(code)
   :language: c++

Continuous Compilation Testing
==============================

As a first line of testing, on every pull request and every commit to the repository, we
verify that AMReX compiles and that its test suite passes for a common set of configuration
options. This runs through GitHub Actions, covering GCC, Clang, Intel, CUDA, HIP, SYCL,
macOS and Windows, and through HPSF GitLab CI on NVIDIA, AMD and Intel GPU hardware.
Besides x86-64, GitHub Actions also builds and tests AMReX natively on Arm64 (AArch64)
CPUs: with GCC and Clang on Linux, with MSVC on Windows and with AppleClang on macOS. This
layer of testing is deliberately limited, so that it can be run quickly on every commit.
For more extensive testing, we rely on the nightly regression results.


Nightly Regression Testing
==========================

Each night, we automatically run a suite of tests, both on AMReX itself and on most of the major
application codes that use it as a framework. We use an in-house test runner script to manage this
operation, originally developed by Michael Zingale for the Castro code, and later expanded to other
application codes as well. The results for each night are collected and stored on a web page; see
https://ccse.lbl.gov/pub/RegressionTesting/ for the latest set of results.
The runtime option ``amrex.abort_on_unused_inputs`` (``0`` or ``1``; default is ``0`` for false) is useful for making sure that tests always stay up to date with API changes. It aborts the application after the test run if any unused input parameters are detected.

Running the test suite locally
==============================

The test suite is mostly used internally by AMReX developers. However,
if you are making a pull request to AMReX, it can be useful to run the test suite
on your local machine to reduce the likelihood that your changes break some existing functionality.
To run the test suite locally, you must first obtain a copy of the test runner source, available
on GitHub here: https://github.com/AMReX-Codes/regression_testing. The test runner requires
Python 3.6 or later. Additional information on the test suite software can be found at
https://amrex-codes.github.io/regression_testing/.

After obtaining the code, you will need a configuration file that defines which tests to run, which
AMReX repository to test,
which branch to use, etc. A sample configuration file for AMReX is distributed with the AMReX source
code at :cpp:`amrex/Tools/RegressionTesting/AMReX-tests.ini`. You will need to modify a few of the entries
to, for example, point the test runner to the clone of AMReX on your local machine. Entries you will
likely want to change include:

.. highlight:: bash

::

   testTopDir = /path/to/test/output # the test results and benchmarks will be stored here
   webTopDir  = /path/to/web/output  # a web page with the test results will be written here

to control where the generated output will be written, and

::

   [AMReX]
   dir = /path/to/amrex  # the path to the amrex repository you want to test
   branch = "development"

to control which repository and branch to test.

The test runner is a Python script and can be invoked like so:

::

   python regtest.py <options> AMReX-tests.ini

Before you can use it, you must first generate a set of "benchmarks", i.e., known "good" answers to the
tests that will be run. If you are testing a pull request, you can generate these by running the script
with a recent version of the :cpp:`development` branch of AMReX. You can generate the benchmarks like so:

::

   python regtest.py --make_benchmarks 'generating initial benchmarks' AMReX-tests.ini

Once that is finished, you can switch over to the branch you want to test in :cpp:`AMReX-tests.ini`, and then
re-run the script without the :cpp:`--make_benchmarks` option:

::

   python regtest.py AMReX-tests.ini

The script will generate a set of HTML pages in the directory specified in your :cpp:`AMReX-tests.ini`
file that you can examine using the browser of your choice.

For a complete set of script options, run

::

   python regtest.py --help

A particularly useful option lets you run just a subset of the complete test suite. To run only one test, you can do:

::

   python regtest.py --single_test <TestName> AMReX-tests.ini

To run an enumerated list of tests, do:

::

   python regtest.py --tests '<TestName1> <TestName2> <TestName3>' AMReX-tests.ini


Adding a new test
=================

New tests can be added to the suite by modifying the :cpp:`AMReX-tests.ini` file. The easiest thing to
do is start from an existing test and modify it. For example, this entry:

::

   [MLMG_FI_PoisCom]
   buildDir = Tests/LinearSolvers/ABecLaplacian_F
   inputFile = inputs-rt-poisson-com
   dim = 3
   restartTest = 0
   useMPI = 1
   numprocs = 2
   useOMP = 1
   numthreads = 3
   compileTest = 0
   doVis = 0
   outputFile = plot
   testSrcTree = C_Src

defines a test called :cpp:`MLMG_FI_PoisCom` by specifying the appropriate build directory, inputs file,
and a set of configuration options. The above options are the most commonly changed; for a full list
of options, see the example configuration file at https://github.com/AMReX-Codes/regression_testing/blob/main/example-tests.ini.


NCCL GIN GPU test
----------------

The ``GpuParallelReduce_NCCLGIN_3d`` test requires NCCL 2.30.4 or newer,
a C++23 host compiler, and full GIN support. Run exactly two MPI ranks,
each on a distinct GPU and execution node. The test reuses its registered
windows for two iterations and checks every received value against the
host reference. All ranks complete their GPU work before the test releases
the GIN communicator and registered windows.
