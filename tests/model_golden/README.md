# Golden model suite

This suite builds models from stored recipes. It compares each result with a
stored reference or with a second engine.

## Run the suite

- Default run (fast cases and unit tests):
  `pytest tests/model_golden`
- Slow cases (example models). They have the marker `golden_slow`:
  `pytest -m golden_slow tests/model_golden`

## Compare two engines

`python -m tests.model_golden.compare --help` shows the options. The command
builds each case with two named engines. It writes one report.

## Change the references

Only the regenerate command writes into `tests/model_golden/cases/`.

- Check the stored files (nothing is written):
  `python -m tests.model_golden.regenerate`
- Write the files:
  `python -m tests.model_golden.regenerate --write --reason "<text>"`
- Select cases with `--case ID [ID ...]`.

The option `--write` needs a non-empty `--reason`. The command stores the
reason in `reference.json`. It does not store the host name.

## Pull requests

A pull request that changes a file in `tests/model_golden/cases/` must give a
reason. Add this line to the pull request body:

`Golden-reference-reason: <text>`

The text after the colon must not be empty. The CI job `reference-reason`
fails if the line is not there.
