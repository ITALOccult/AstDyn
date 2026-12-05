# Apply phase (follow strictly)

You now EDIT the .tex files you audited, applying your own report. Do not commit, do not touch
any other file (other agents are editing the other chapters in parallel).

1. Apply every TO FIX item whose correct content you verified in code or by a real measurement:
   replace the wrong LaTeX text with the corrected text. Keep the author's style and English.
2. Code examples that do not compile: fix them only if you compiled the corrected version; otherwise
   replace the listing with a short note `\textit{[Example removed: it used API that no longer exists
   (verified 2026-12-05).]}` or point to the real function (file name) in one sentence.
3. Sections describing code that no longer exists (OBSOLETE): do not delete silently. Replace the
   section body with one short paragraph saying what the current implementation does instead (only
   what you verified in code, with file names), or, if nothing replaces it, a one-line note
   `\textit{[Not implemented in the current library (verified 2026-12-05).]}`. Keep the \section title.
4. Numbers that are NOT VERIFIABLE (accuracies, timings, case-study results without a source):
   remove the number and write `\textit{[value not reproducible, removed 2026-12-05]}`, unless you
   have a real measurement to put instead. The only validation numbers allowed are the ones in
   /Users/michelebigi/Development/ASTDYN/IOccultLibrary/VALIDAZIONE_ASTDYN_VS_HORIZONS.md and
   /Users/michelebigi/Development/ASTDYN/IOccultLibrary/astdyn/docs/qc/2026-12-05/RAPPORTO_CONTROLLO_QUALITA.md
   (cite the file). Never invent.
5. Where the CODE is wrong and the manual right: keep the manual text and add a footnote
   `\footnote{Known code issue (2026-12-05): <file:line>, <one line>.}`.
6. Fix LaTeX defects you noticed (e.g. `\end{lstlisting>`).
7. Afterwards, check the files still compile as part of the document if feasible (pdflatex on the
   main file in a scratch copy, not in the repo; skip if too slow) — at least make sure braces and
   environments are balanced.
8. Final message to me: list of files changed, number of edits per file by type (fix / obsolete /
   removed number / footnote), anything you could not do.
