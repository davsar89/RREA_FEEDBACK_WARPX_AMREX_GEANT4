# RREA on WarpX and AMReX: course and quiz

`rrea-quiz.html` is a self-contained interactive course: 14 lessons (seven of them on
AMReX and WarpX themselves and on how this project attaches to them) with figures, labs
and runnable Python examples, questions whose feedback explains every option and shows
the exact source lines, a "No idea" choice on every question that opens a background on
the concepts behind all four options without recording an answer, mixed practice, review
of missed questions, a glossary and a printable study sheet, in English and French. Open
it in a current browser; it works from `file://` and makes no network requests. Progress
is kept in the browser's local storage.

The EN/FR switch in the top bar reloads the page in the other language and remembers the
choice; `rrea-quiz.html?lang=fr` opens it in French directly. Without either, a browser set
to French gets French.

## Regenerate

From the repository root, with `RREA_PROBE` naming the `rrea_interaction_table_probe` built
beside `warpx.rz` (it evaluates the engine's ensemble drag):

    RREA_PROBE=<build>/bin/rrea_interaction_table_probe python3 quiz/tools/build.py

This recomputes the figure data with the project's Python modules and transport tables,
extracts the excerpt for every `file:line` reference (including the `upstream/`
WarpX and AMReX sources), runs the examples in `tools/examples.py`, and checks every quoted
number and quoted document text against its source, naming the question that drifted. It
rewrites only the block between `<!-- generated:begin -->` and `<!-- generated:end -->`;
lessons and questions are the hand-written `window.QUIZ` script in the page. The examples
also run on their own:

    RREA_PROBE=... PYTHONPATH=scripts:quiz/tools python3 quiz/tools/examples.py

English is the source text. After editing or regenerating it, update the French:

    OPENROUTER_API_KEY=... node quiz/tools/i18n.mjs

It collects every string the page shows (lesson content, figure and lab labels, interface
text), keeps valid existing translations, sends new or changed strings to
`google/gemini-4-argon` on OpenRouter's flex endpoint with the course terminology, rejects any
translation that alters markup, code, math, placeholders or numbers (retrying with the
reason), drops unused ones and rewrites the `quiz-fr` block. Code, equations and file
references stay in English. A complete translation costs about $2.

## Check

    node quiz/tools/check.mjs content
    node quiz/tools/check.mjs browser [outdir]

`content` validates the questions, references, house style and the French translation, and
prints the answer-cue statistics in both languages (the correct option should be neither
longer on average nor more often the longest or shortest than chance). `browser` drives
offline headless Chrome (Node 22 and `google-chrome` on the `PATH`) in English, then
French, through every route, lab and behaviour test at 16 layouts from 320 to 3840 px, and
writes screenshots in both themes and the study sheet PDF to `quiz/.check/en` and
`quiz/.check/fr`. The header of `check.mjs` and its messages name each case.

The fonts (Inter, JetBrains Mono and Noto Sans Math, SIL OFL 1.1) are embedded as WOFF2
subsets covering Latin, Greek, punctuation, arrows and mathematical operators plus every
character the page used when they were cut. Text that falls back to a system font fails the
browser check; a character outside the subsets needs the fonts re-cut from the upstream
releases with fontTools, keeping the MATH table of Noto Sans Math.
