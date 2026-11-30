# theory

Welcome to my repository of math and physics theory.
If something won't build, doesn't make sense, or if you would like to ask any questions at all about this repository, [file an issue](https://github.com/DanielSank/theory/issues).

## Building

1. `cd` to the directory containing the document's `main.tex`.
1. `$ make-figures-all`
1. `$ texbuild`
1. The result is in `texbuild-out/main.pdf`.

`make-figures-all` builds figures in the working directory and all subdirectories, recursively.
If the document in the working directory pulls in sources from directories that aren't subdirectories, `make-figures-all` may miss figures.

It may be convenient to add this repository's `bin/` directory to your `PATH`.

### Requirements

1. `pdflatex`
1. `inkscape`
1. `python3` with `texbuild`, `schemdraw`, and `matplotlib`.

### Images

`pdflatex` directly supports PDF, PNG, and JPEG, so no special treatment is needed; just include those files normally.

We provide some support for other images.
* `bin/svg-to-pdf` converts all SVG files in the working directory to PDF.
* `bin/make-figures-all` runs in the working directory and all subdirectories, following symlinks, doing the following:
  * Runs the `make-figures` executable in each directory, if it exists. This is meant to produce images from code.
  * Runs `bin/svg-to-pdf` if any SVG files are discovered.

## Style guide

### Files and directories

1. Directories are `AllCapsCamelCase` with the following exceptions:
    1. Directories under `Book/` are `lower-case-hyphenated`.
    1. `Presentations/*` directories.
    1. `bin/`

1. Executable files are `lower-case-hyphenated`.

1. Other files are `lower_case_with_underscores`. Acronyms are fine in file names, e.g. `SNR_calculation.tex`.

1. Each note should have a `main.tex` containing the preamble and `content.tex` containing actual TeX. This is done so that the book can include content from smaller notes.

1. `Bibliography/references_main.bib` is the main bibliography.

1. `TeX/*` contains macros and packages.

### TeX

1. One sentence per line.
1. Two space indentation in equations.


#### Equation formatting
```
\begin{equation}
  f(x) = \int_0^x \cos(y) \, dy = \sin(x) \, .
\end{equation}
```

#### Aligned equation formatting
```
\begin{align}
  f(x)
  &= \int_0^x \cos(y) \, dy \\
  &= \sin(x)
  \, .
\end{align}
```

#### Labelling and referring to equations
Label equations like this:
```
\begin{equation}
  f(x) = \sin(x) \label{eq:name}
\end{equation}
```
Refer to equations like this
```
Let's refer to Eq.~(\ref{eq:name})

```
The repo uses [texbuild](https://github.com/DanielSank/texbuild) for import/export semantics.
See the documentation there for examples.
Some notes use `\label` and `\ref` semantics that predate texbuild and could be updated.
