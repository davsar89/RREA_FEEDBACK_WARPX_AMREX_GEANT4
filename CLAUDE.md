# Claude Code

Follow `AGENTS.md`. It is the single repository policy source. Current
architecture, rerun, and OLIVIA procedures are indexed by `docs/README.md`; do
not duplicate any of them here.

NEVER let a turn exceed 8 agents TOTAL: the main loop plus at most 7
sub-agents, counting every nested stage. This one rule is restated here because
it is broken by forgetting, not by disagreeing. `AGENTS.md` owns the reasoning
and the rest of the fan-out shape rules.
