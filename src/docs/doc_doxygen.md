Using Doxygen    {#doc_doxygen}
=============

[TOC]

The Open FUSION Toolkit uses [Doxygen](https://www.doxygen.nl) to create structured and
navigable documentation from the source code and structured comments. When adding
new components or modifying exisiting elements the associated documentation should be
updated to allow easy reference. For information on Doxygen specific commands which can
be used to supplement documentation see the Doxygen
[documentation](https://www.doxygen.nl/manual/commands.html).

\section doc_doxygen_build Building documentation

Documentation is built as part of the CMake build when OFT is configured with `-DOFT_BUILD_DOCS=ON`
(`--oft_build_docs=1` when using `build_libs.py`), which requires the `doxygen` executable to be available.
To build only the documentation, without compiling the code, `-DOFT_DOCS_ONLY=ON` can also be set.
The Doxygen configuration file is generated in the build directory from the template `src/docs/Doxyfile.in`.
Once configured, the documentation can be built from the build directory using

\verbatim
~$ make docs
\endverbatim

This first runs the `build_ex_docs` target, which uses `src/utilities/generate_doc.py` to convert the examples in
`src/examples` into documentation pages (see \ref doc_doxygen_write_examples), and then runs Doxygen. The resulting
HTML documentation is placed in `doc/html` in the build directory.

\section doc_doxygen_write Writing Documentation

\subsection doc_doxygen_write_source In Source Documentation

Doxygen processes the source files in `src/base`, `src/grid`, `src/lin_alg`, `src/fem`, `src/physics`,
`src/bin`, and `src/python`, in addition to the documentation pages in `src/docs`. New modules, functions, and
subroutines in these folders should be documented using Doxygen comments:
 - Fortran: Documentation blocks use `!>` to start a block and `!!` to continue it, while `!<` can be used for
 inline documentation of variables. Arguments and return values are documented using `@param` and `@result` respectively.
 - Python: Documentation is provided using docstrings with `@`-style commands (eg. `@param`, `@result`).

\subsection doc_doxygen_write_pages Documentation Pages

Stand-alone documentation pages are written in Markdown and placed in `src/docs` (or a tool-specific sub-folder).
Each page should begin with a title line containing a unique page label (eg. `My Page {#doc_my_page}`), which can be
referenced from other pages using `\ref`. Pages should be added as sub-pages of an existing page using `\subpage`
to include them in the navigation tree.

\subsection doc_doxygen_write_examples Example Programs

Examples in `src/examples` are converted to documentation pages by `src/utilities/generate_doc.py`, which writes
the resulting pages to `src/docs/generated`.
 - Fortran examples (`src/examples/*.F90` and `src/examples/*/*/*.F90`): Lines starting with `!!` in the first
 column are treated as page text, while all other lines are placed in code listings. The first line should contain the
 page title and label (eg. `!!API Example 1: Helmholtz solve {#doc_api_ex1}`). Doxygen source documentation markers
 (`!>`, `!<`) and commands such as `@param` should not be used in examples, as they will appear verbatim in the code
 listings. The directives `! START SOURCE`/`! STOP SOURCE` and `! OFT_DOC_INCLUDE: <file>` are also supported.
 - Jupyter notebooks (`src/examples/**/*.ipynb`, at any depth): Markdown cells are treated as page text and code cells (and
 their outputs) as code listings. Only notebooks whose first cell contains a page label (`{#doc_...}`) are converted.

\section doc_doxygen_command Doxygen Commands

Commonly used Doxygen commands include `\ref` (link to a page, section, or code entity), `\subpage`,
`\section`/`\subsection`, `\note`, `\image`, and `\f$ ... \f$` (inline LaTeX math). See the Doxygen
[command reference](https://www.doxygen.nl/manual/commands.html) for the full list.
