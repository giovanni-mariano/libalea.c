# Neutron and gamma diagnostic implementation

Apply this workflow to implementation work under
`plan/neutron_gamma_diagnostics.md`. Read that plan and
`plan/neutron_gamma_decisions.md` before assigning work.

The parent agent (GPT-6.3 Astra) supervises. Define the numerical contract,
units, API, file ownership and acceptance tests for the current task. Delegate
the implementation and corresponding tests to `diagnostics_implementer`
(GPT-6.2 Sol, high reasoning). If only explicit model selection is available,
spawn `gpt-6.2-sol` with high reasoning and include the worker instructions
from `.codex/agents/diagnostics_implementer.toml`.

The worker implements the assignment directly and reports results to the
parent. Only the parent delegates. The parent reviews the diff, independently
checks the numerical assumptions, reruns relevant tests and resolves findings
with the worker before accepting a milestone. Record changes to design
decisions in the decision log.
