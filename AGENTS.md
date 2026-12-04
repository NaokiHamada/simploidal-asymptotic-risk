# Research workflow

- Read the [PyTorch-BSF research program](docs/research_program.rst) for the
  long-term objective, handoff, and publication workflow. Resume from the
  current checkpoint and reuse the applicable theory in this repository.
- The editable monograph is under `docs/`. The generated TeX and PDF belong under `build/`.
- For a proof review, use the [review-risk-proof skill](.agents/skills/review-risk-proof/SKILL.md). Identify the theorem by its Sphinx label and record the exact domain of any result or certificate.
- Use the [research tools](tools/risk_research/README.md) for independent rational checks, holdout experiments, and certificate replay. Keep transient outputs under `.research/` or outside the worktree. Preserve the inputs and source revision for evidence used in a claim.
- Follow the [contribution guide](CONTRIBUTING.md) for issues, PRs, worktree isolation, and the relevant validation commands.
