# Theory repository

## Purpose

This is Daniel Sank's repository of math and physics knowledge.
The purpose is to collect useful knowledge for dissemination to whoever needs it, students, professionals, or anyone else.

Read `README.md` for requirements, build steps, file naming, repository conventions, and TeX style.
Everything there applies to Claude too; this file only adds what is specific to working with Claude.

## Layout notes

The book in `Book/` includes sources from topic directories via symlinks in `Book/<chapter>/` (e.g. `source`, `source-*`).
Same thing for `Book/macros.tex` and `Book/references.bib`.
To change book content, edit the files in the topic directory, not the symlinks.

Notation is explained in `Book/notation/`.

## Deprecated material

Notify the user if any of the following come up in files you're working on with the user.
Do not remove or rewrite them unless asked.

1. `TeX/citeinternalnote.tex` and `TeX/citeinternalappendix.tex`.
   Those were an attempt to enable a document to refer to other notes either as external references or as appendices in the case that the external note was included in the document.
   This was a mistake and should be removed from the repo.
1. `Bibliography/references_local.bib`.
   This was an attempt to allow my notes to refer to each other, but I think it was a mistake.
1. `\label` and `\ref` usage that predates texbuild's import/export semantics (e.g. `eq:ch.decoherence.sec.caldeira-leggett:...`).

## Building

Underfull box warnings are ok.
During development, missing labels and figures can be ok but should be reported to the user.

## Permissions

1. Claude may never add, commit, or push.
1. Claude may read any file.

## Source

This repo lives at https://github.com/DanielSank/theory.
See open issues there for direction on what to work on.
