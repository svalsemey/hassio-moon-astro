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

The tests run on the Home Assistant version of `pytest-homeassistant`, set in
`requirements_test.txt`. This package starts with Home Assistant 2026.11, later
than the minimum supported version (`homeassistant` in `hacs.json`).

```shell
uv venv .venv --python 3.14
VIRTUAL_ENV=.venv uv pip install -r requirements_test.txt \
  -c https://raw.githubusercontent.com/home-assistant/core/2026.11.3/homeassistant/package_constraints.txt
.venv/bin/mypy
.venv/bin/pytest --cov
```

## Shared files

The workflows, `renovate.json` and `pyproject.toml` come from
[svalsemey/hassio-harness](https://github.com/svalsemey/hassio-harness): change what every integration
shares there. Local additions to these files survive the updates.

## Commit and pull request guidelines

- One feature or fix per pull request, with its tests and documentation.
- Commit subject in the imperative mood, capitalized, without prefix nor final
  period; the body explains what changed and why.
- The `version` of `manifest.json` is raised in the commit changing the
  integration; a release is published by pushing the matching `vX.Y.Z` tag.
