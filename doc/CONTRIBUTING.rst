==========================
Contributing to UMI-tools
==========================

While the original version of UMI-tools was primarily created by two developers - Ian Sudbery and Tom Smith, the current code contains contributions from 37 contributors (as of 31st December 2026). It’s people being willing to engage with the project that has kept UMI-tools functional over the years.  

We welcome contributions to UMI-tools that **fix problems, improve performance, extend functionality, or add documentation**. 

To ensure a smooth review process, please take a moment to review the following guidelines before getting started.

---

Discuss Major Changes First
===========================

If your contribution is more than a simple bug fix or a minor documentation update, **please open an issue to discuss the problem and your proposed approach before submitting a Pull Request (PR).** Discussing your ideas beforehand helps us make sure that your work aligns with the project's design philosophy, saving you time and effort.

---


Code Style
==========

We follow the **PEP 8** Python style guide, with a few minor exceptions. 

We use **flake8** to enforce our code style and linting standards. Before submitting a PR, please ensure your code is properly formatted and passes all linting rules by running ``flake8`` locally (see the testing section below).

---

Dependencies
============

**We try really hard to keep our dependency burden low.** As a core principle, we are highly unlikely to accept PRs that introduce new dependencies without a really good reason. If your change requires a new external package, please make a strong case for it in your initial issue or discussion thread.

---

Backwards Compatibility
=======================

UMI-tools is widely used in production pipelines. Therefore, **we will not accept PRs that break backwards compatibility without an exceptionally good reason.** Consider if your breaking change could be activated by an option. If a breaking change is absolutely necessary, it must be thoroughly discussed and justified in an issue first.

---

Language
========

UMI-tools is a Python tool, and (with the exception of the Cython extension) is highly likely to stay that way for the near term future. This is a considered decision that allows us to stay full on top of all the details of how UMI-tools functions. While modern AI tools allow rewrites in other languages, we are not confident enough in other languages to be sure we understand all the details of the code. Rewrites of UMI-tools in other languages do already exist, and we direct you to seek out and contribute to them if that is your interest. 

If you wish to contribute a C-extension, please write it in Cython, and provide a good argument for why the performance benefit outweighs the additional maintinance burden. 

---

Working with the C-Extension (Cython)
=====================================

UMI-tools includes a C-extension for performance-critical operations. We handle this extension using **Cython**, but with a specific workflow: the generated ``.c`` file is committed directly to the repository so that end-users do not need Cython installed to build the package.

Because of this, **Cython is not included as a standard project dependency.** If you are modifying the C-extension, you will need to install Cython manually and regenerate the C file locally.

Step-by-Step Cython Workflow
----------------------------

If you make changes to ``umi_tools/_dedup_umi.pyx``, follow these steps before submitting your PR:

1. **Install Development Dependencies:**
   Ensure Cython and the standard Python build frontend are installed in your development environment:

   .. code-block:: bash

      pip install cython build

2. **Regenerate the C File:**
   Run Cython to compile the ``.pyx`` file into the corresponding ``.c`` file:

   .. code-block:: bash

      cython umi_tools/_dedup_umi.pyx

3. **Compile Locally for Testing:**
   Because we use ``pyproject.toml`` for our build configuration, you can build the extension in-place for local testing by running:

   .. code-block:: bash

      pip install --editable .

   *Note: This compiles the C-extension and links the package to your environment so any further Python changes are live. You must rerun this command if you modify the Cython code again.*

4. **Commit the Generated C File:**
   When staging your changes for Git, **you must include both the modified .pyx file and the newly generated .c file** in your commit:

   .. code-block:: bash

      git add umi_tools/_dedup_umi.pyx umi_tools/_dedup_umi.c
      git commit -m "Update dedup C-extension and regenerate C source"

.. warning::
   Never manually edit ``umi_tools/_dedup_umi.c``. Any modifications must be made in ``umi_tools/_dedup_umi.pyx`` and then re-compiled using the steps above.

---

Testing Locally
===============

To ensure everything works as expected, **contributors should always run the tests locally before submitting a PR.**

1. Prerequisites
----------------

To run the local test suite and style checks, you will need to install ``pytest``, ``pyyaml``, and ``flake8``. You can install them via pip or conda/mamba:

.. code-block:: bash

   pip install pytest pyyaml flake8 pep8

2. Running the Tests
--------------------

You can execute the functional tests and style checks using the following commands:

* **Run functional tests:**

  .. code-block:: bash

     pytest tests/test_umi_tools.py

* **Run style and lint checks:**

  .. code-block:: bash

     flake8 . --count --select=E9,F63,F7,F82 --show-source --statistics

Make sure all tests pass before pushing your code!

---

Including new tests
===================

We use a regression test style tests in the repository. The `tests` directory includes input and output files for the tests. The tests themselves are specified in the `tests/tests.yaml` file. This lists the inputs passed as `stdin`, the output file names (use `[stdout]` for standard out), the references to compare them to, and the `umi_tools` command to run. If you need to specify input files in the command other than the standard in, you can use `<DIR>` to specify the path to the tests directory. You can also specify if the standard out should be sorted before comparison to the reference. 

We use this style of test as it makes debugging test failures easier. 

If you wish to include new tests, please think if you can stick to this style, and consider if any of the existing input files would work for you before you introduce a new one. 

Submitting a Pull Request
=========================

When you are ready to submit your PR, please ensure:

1. Your branch is up-to-date with the main repository branch.
2. Your commit messages are clear and descriptive.
3. You have added tests for any new functionality or bug fixes where applicable.
4. All local tests and linting checks pass successfully.

Thank you again for your time and effort in making UMI-tools better!
