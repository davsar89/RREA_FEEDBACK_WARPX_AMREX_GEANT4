# GPU review with GPT 6 Astra Pro

Use the browser conversation for a difficult performance hypothesis or a
correctness review. Verify the requested model in the live picker (`6 Pro`
in the current UI). Treat its proposals as hypotheses requiring local review,
real production measurements and independent physics checks.

## Keep the conversation

Reuse the same tab and conversation. The user explicitly wants it left open.
With the current browser tool, call `tab.markDeliverable()` each active turn
so automatic tab cleanup does not close it; do not call `close()`. Record the
conversation URL in the campaign journal for recovery. A long reasoning phase
is normal; inspect the stop/generation control rather than assuming a hang.

## Give the reviewer the actual experiment

Attach a fresh ZIP whenever code changes. Include the complete relevant native
source and overlay, affected callers, build/configuration settings, the proposed
diff, benchmark harness, raw measurements and a concise results note. State the
hardware, backend, workload, repetitions, uncertainty and physics checks.
Exclude credentials, large captures and unrelated personal data. Include needed
upstream excerpts or identify the upstream version; do not assume a source ZIP
contains the external WarpX/AMReX trees.

Use the current browser tool's documented file-chooser API. Select the visible
upload control, attach the ZIP and verify its name before sending. The older
DOM-rewrite/CDP upload instructions are obsolete. Browser API availability can
change; read the tool's current documentation instead of guessing methods.

Ask for one smallest useful intervention, its mechanism and a falsifying
measurement. Request an exact unified diff with relative paths and a focused
runnable check. Require the complete patch **inline**, even if an attachment is
also offered. State physics invariants and the code-size constraint explicitly.
When new evidence changes the suspected bottleneck, send it to the same thread.

## Verify the answer

Trace every affected caller, ownership boundary and failure path before applying
anything. Check that the proposal uses real installed APIs. Keep each candidate
separate; do not combine suggestions before measuring their individual effects.
Test the real selected backend and workload, and verify the treatment executes.
Arena allocation counts are not CUDA allocation API counts; overlapping kernel,
copy and synchronization durations cannot be added as independent wall time.

Use adjacent counterbalanced baseline/candidate runs. The pair or run is the
uncertainty unit, not neighboring timesteps. Keep profiling separate from timing
and avoid competing local work during CPU timing. Physics agreement means
conservation, stability and appropriate numerical/statistical agreement, not
byte identity. Follow the campaign's predeclared retention criteria.

Record the proposal, measured outcome, disposition and evidence location in
`JOURNAL.md`. Remove rejected production changes and experimental flags. Keep
operational docs focused on the accepted implementation, not the conversation.
At each round end, update the architecture TeX performance section/table and
report kept/rejected, gain and uncertainty, and physics checks to the user.
Stop and ask before starting the next round.
