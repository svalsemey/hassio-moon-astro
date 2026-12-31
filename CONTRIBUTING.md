# Contributing

Thank you for your interest in improving Moon Astro for Home Assistant.

## Code style and quality

- Python 3.14 only, strongly typed everywhere; every overriding method carries
  `@override`.
- No bare `except` and no `except Exception`; catch explicit exceptions and
  raise translated Home Assistant exceptions with `from err`.
- Docstrings for every module, class and function; comments explain why, in
  English.
- Prefer Home Assistant helpers to home-grown abstractions.
- Never log credentials.

## Tests

The tests run on the latest stable Home Assistant. The validation workflow also
runs them on Home Assistant 2026.11.0, without comparing the snapshots: it is the
first version `pytest-homeassistant` exists for, later than the minimum supported
one (`homeassistant` in `hacs.json`).

```shell
uv venv .venv --python 3.14
VIRTUAL_ENV=.venv uv pip install -U -r requirements_test.txt
VIRTUAL_ENV=.venv uv pip install -r requirements_test.txt \
  -c .venv/lib/python3.14/site-packages/homeassistant/package_constraints.txt
.venv/bin/mypy
.venv/bin/pytest --cov
```

The second installation brings every package to the version Home Assistant pins.
When a new release changes the snapshots, repeat both, run
`.venv/bin/pytest --snapshot-update` and review the diff.

## Shared files

The workflows, `renovate.json` and `pyproject.toml` come from
[svalsemey/hassio-harness](https://github.com/svalsemey/hassio-harness): change what every integration
shares there. Local additions to these files survive the updates.

## Commit and pull request guidelines

- One feature or fix per pull request, with its tests and documentation.
- Commit subject in the imperative mood, capitalized, without prefix nor final
  period; the body explains what changed and why.
- The `version` of `manifest.json` is raised only by a commit changing the
  behavior of the integration; its release then takes the matching `vX.Y.Z` tag.
