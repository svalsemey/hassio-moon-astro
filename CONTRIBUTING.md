# Contributing

Thank you for your interest in improving Moon Astro for Home Assistant.

This guide comes from
[svalsemey/hassio-harness](https://github.com/svalsemey/hassio-harness)
and is the same for all its integrations. What only concerns this one is in the
[last section](#specific-to-this-integration).

## Reporting issues

- Use the issue forms: they ask for what most issues need, such as the versions
  and the debug logs. Attach the diagnostics file when the integration has one.
- Enable debug logging from the menu of the entry, reproduce the problem, then
  disable it to download the log.
- Remove credentials and personal data from everything you attach.
- Never report a vulnerability in a public issue: see [SECURITY.md](SECURITY.md).

## Local development

Link or copy `custom_components/moon_astro` into the `custom_components` folder
of a Home Assistant
[development environment](https://contributors.home-assistant.io/core/development/environment/),
restart it, then add the integration from the user interface.

## Code style and quality

- The syntax of the Python version that the minimum supported Home Assistant runs
  on, which its `.python-version` file gives: `type` aliases, PEP 695 generics,
  `except A, B:`, and never `from __future__ import annotations`.
- Strong typing everywhere; every overriding method carries `@override`.
- No bare `except` and no `except Exception`; catch explicit exceptions and
  raise translated Home Assistant exceptions with `from err`.
- Docstrings for every module, class and function; comments explain why, in
  English.
- Prefer Home Assistant helpers to home-grown abstractions
  (`DataUpdateCoordinator`, entity descriptions, `icons.json`, translated
  exceptions). Validation schemas use `probatio`.
- Never log credentials nor personal data, and keep them out of the diagnostics.
- Follow the
  [quality scale](https://contributors.home-assistant.io/core/quality-scale/) of
  Home Assistant. When the integration has a `quality_scale.yaml`, update the
  status of a rule in the pull request that implements it.

## Static checks

- Ruff, with the rules of Home Assistant core, which apply when the repository is
  checked out as the `config` folder of a core checkout: `ruff check .` and
  `ruff format .`
- mypy, with the strict options of Home Assistant set in `pyproject.toml`: `mypy`
- hassfest, from the root of that core checkout:
  `python3 -m script.hassfest --integration-path config/custom_components/moon_astro`

## Tests

The tests run on the latest stable Home Assistant. The validation workflow also
runs them, without comparing the snapshots, on the minimum supported version
(`homeassistant` in `hacs.json`), or on 2026.11.0 when that version is older:
`pytest-homeassistant` does not exist for earlier ones.

```shell
uv venv .venv --python "$(curl -sS https://raw.githubusercontent.com/home-assistant/core/master/.python-version)"
VIRTUAL_ENV=.venv uv pip install -U -r requirements_test.txt
VIRTUAL_ENV=.venv uv pip install -r requirements_test.txt \
  -c .venv/lib/python3.*/site-packages/homeassistant/package_constraints.txt
.venv/bin/mypy
.venv/bin/pytest --cov
```

The second installation brings every package to the version Home Assistant pins.
Repeat both for a new Home Assistant release.

- Snapshots change after an intended change or a new Home Assistant release:
  regenerate them with `.venv/bin/pytest --snapshot-update` and review the diff.
- The validation fails when the coverage, branches included, falls below
  95% in total. Cover the config flow in full, and each other module above 95%.
- Never commit data from a real installation: no credentials, identifiers, names
  nor locations.

## Translations

`translations/en.json` holds the English texts, each written in full: nothing
resolves a reference (`[%key:...%]`) in a custom integration, which has no
`strings.json` either. Every change of it updates all the files of
`translations/` in the same pull request, with natural wording following the
official Home Assistant translation of each language.

## Shared files

This guide, the workflows that call those of the harness, `renovate.json`,
`pyproject.toml` and `.github/FUNDING.yml` come from the harness: change there
what every integration shares. Local additions to these files survive the
updates; those of this guide belong in its last section.

## Commit and pull request guidelines

- One feature or fix per pull request, with its tests, documentation and
  translations.
- Commit subject in the imperative mood, capitalized, without prefix nor final
  period; the body explains what changed and why.
- The `version` of `manifest.json` is raised only by a commit changing the
  behavior of the integration, or its requirements to fix a vulnerability or an
  incompatibility; its release then takes the matching `vX.Y.Z` tag.
- The checks of a pull request must pass before its merge, by squash, on a branch
  up to date with `main`.

## Releases

1. Wait until the checks of the last commit of `main` have passed.
2. Draft a release whose tag is `v` followed by the `version` of
   `manifest.json`, write its notes, and save it as a draft.
3. Run the Release workflow by hand on `main`: it checks the workflows of the
   commit and the versions, adds the archive to the draft and publishes it, which
   creates the tag.

## Specific to this integration

Everything above is shared: only this section is written here.

### Code

- `astronomy.py` and `const.py` import nothing from Home Assistant: the
  computations run in the executor, and are tested on their own.

### Tests

- The tests compute with `tests/fixtures/de440_2026_2027.bsp`, an excerpt of the
  DE440 ephemeris limited to 2026 and 2027, whose results match those of the full
  file. The `ephemeris_path` fixture of `tests/conftest.py` gives the command that
  produces it.
- The clock is frozen at an instant whose search windows lie within that excerpt:
  a test at another date has to stay within it too.
