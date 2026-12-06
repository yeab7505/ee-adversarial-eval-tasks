# ee-adversarial-eval-tasks

Electrical-engineering evaluation tasks for AI coding agents, written to be hard for frontier models.
Each task is a self-contained engineering problem (power systems, power electronics, grounding,
high-voltage testing, memory circuits) with a Docker environment, a reference solution, and a binary verifier.

Several tasks share one design: the agent gets noisy or partial measurement records and must certify the full
**range** of a safety quantity over every model consistent with the data, not one best fit. The usual
model shortcut (fit once, report the fit) lands inside the true range and fails; the verifier checks both
ends of the range against an independently computed reference.

## Layout of a task

```
tasks/<name>/
  instruction.md          what the agent sees
  task.toml               metadata, resource limits, timeouts
  environment/Dockerfile  agent environment (pinned)
  solution/solve.sh       reference solution (solve.py where present)
  tests/                  verifier: test.sh, tests, hidden cases, data-generation and provenance scripts
  README.md               design notes: physics, why it is hard, cheat trials and their results
```

The verifier runs separately from the agent with no network. Rewards are binary (all checks pass, or 0).

## Tasks

| Task | Problem | Area |
|---|---|---|
| [`ground-grid-fault-current-density`](tasks/ground-grid-fault-current-density) | Write a program that, for each substation ground grid in the input, reports two things... | substation-grounding |
| [`impulse-front-time-envelope`](tasks/impulse-front-time-envelope) | Lightning impulse: true front time and peak from divider records | high-voltage-impulse-testing |
| [`interarea-swing-rocof-bounds`](tasks/interarea-swing-rocof-bounds) | Peak rate of change of frequency in a ten-area power system from a probing measurement | Power system dynamics and frequency stability |
| [`pcm-boost-stability-boundary`](tasks/pcm-boost-stability-boundary) | Stability Boundary of a Non-Ideal Peak-Current-Mode Boost Converter | power electronics and switched hybrid dynamical systems |
| [`sram-read-failure`](tasks/sram-read-failure) | Read-failure probabilities of an SRAM column under transistor mismatch | Memory circuit design and statistical yield analysis |

## Run one

Each task folder works with any Terminal-Bench-style harness. To check the reference solution by hand:

```bash
cd tasks/<name>
docker build -t task-env environment/
docker run --rm -v "$PWD":/task -w /task task-env bash -c "bash solution/solve.sh && bash tests/test.sh"
```

Paths inside a task (for example `/app` or `/root/results`) follow that task's `instruction.md`.

## Notes

- Data are synthetic, generated from stated equations, so the truth is known by construction.
- Task READMEs record cheat trials: wrong-route solvers written to imitate model shortcuts, each shown to fail.
- Write-up: [Why AI models fail electrical engineering problems](BLOG.md), five failure modes with numbers from these tasks.
- QA tooling used while building these: [eval-task-qa-tools](https://github.com/yeab7505/eval-task-qa-tools).

## License

MIT
