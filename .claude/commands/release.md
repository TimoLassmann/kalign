Pre-release check and preparation for version $ARGUMENTS.

Run ALL of the following checks in order. For each check, report PASS or FAIL. Fix issues automatically where possible, and ask before making changes that need judgment.

## 1. Validate version argument

The user must provide a version in `X.Y.Z` format (e.g. `3.4.9`). If `$ARGUMENTS` is empty or not in the right format, stop and ask for the version number.

## 2. Check git state

- Run `git status` — warn about uncommitted changes
- Run `git tag -l "v$ARGUMENTS"` — verify the tag `v$ARGUMENTS` does not already exist
- If the tag exists, warn and ask whether to continue

## 3. Check & fix version numbers

All four files must contain the version `$ARGUMENTS`. Check each one and fix any that don't match:

- **pyproject.toml**: `version = "$ARGUMENTS"`
- **CMakeLists.txt**: `KALIGN_LIBRARY_VERSION_MAJOR`, `KALIGN_LIBRARY_VERSION_MINOR`, `KALIGN_LIBRARY_VERSION_PATCH` must match the three parts of `$ARGUMENTS`
- **build.zig**: `kalignPackageVersion` string and the `KALIGN_PACKAGE_VERSION` in the cflags array must both be `"$ARGUMENTS"`
- **CITATION.cff**: `version:` field must be `$ARGUMENTS`

For any mismatches, fix them directly using the Edit tool and report what was changed.

## 4. Run all checks

```
tests/check-local.sh
```

This runs lint, the C tests (Release and ASAN, on this machine and on Linux) and the Python tests. It must end with "Safe to push", or, while the release changes are not committed yet, with "All steps ran and passed, but the changes above are not committed". Any FAIL or NOT VERIFIED is a FAIL of the release check; start podman (`podman machine start`) if the Linux steps did not run. There are no known failures.

If the lint step fails on formatting, run `uv run black python-kalign/` and `uv run isort python-kalign/`, then run the script again. If a later step of this command changes code, run the script again.

## 5. Dependencies

- `uv lock --upgrade`, then check `git diff uv.lock`: no package may move to an older version.
- No Dependabot alert may be open at a release: each one is fixed, or dismissed on GitHub with a written reason. List them with `gh api repos/TimoLassmann/kalign/dependabot/alerts --paginate --jq '.[] | select(.state=="open") | [.dependency.package.name, .security_advisory.severity] | @tsv'`. Ask before dismissing one.
- An alert about numpy (the only package every user gets) is not left for the release: look at it at once.
- If `uv.lock` changed, run `tests/check-local.sh` again.

## 6. Audit documentation — package name

Search all files for bare `pip install kalign` that should be `pip install kalign-python`. Use grep to find:
- Any `pip install kalign` NOT followed by `-python`
- Specifically check: README files, python-docs/, python-examples/, python-kalign/

If any incorrect references are found, fix them.

## 7. Audit emails

Extract the author email from `pyproject.toml` (the `authors` field). Then search all project files for email addresses and verify they are consistent. Check at minimum:
- `python-kalign/__init__.py` (`__email__`)
- `CITATION.cff`
- `ChangeLog` (most recent entry)

Report any mismatches. Do not hardcode any email — always extract the canonical email from pyproject.toml dynamically.

## 8. Check ChangeLog

Read the `ChangeLog` file and check whether it contains an entry for `version $ARGUMENTS`.

If an entry exists, report PASS.

If NO entry exists:
1. Run `git log $(git describe --tags --abbrev=0)..HEAD --oneline` to get commits since the last tag
2. Read the existing ChangeLog to understand the format (date, author, email, version line, bullet points with changes)
3. Draft a new ChangeLog entry matching the existing format, using today's date and the author name and email from pyproject.toml
4. Present the draft to the user for approval or edits
5. Only after user approval, insert the entry at the top of the ChangeLog file

## 9. Build & verify

Reinstall the package and verify the version:

```
uv pip install -e .
uv run python -c "import kalign; print(kalign.__version__)"
```

Confirm the printed version matches `$ARGUMENTS`. If not, investigate and fix.

## 10. Wheels on GitHub, before the tag

After the release commit is pushed and before the tag is created, run the wheels workflow by hand (it also runs the whole CI and publishes nothing):

```
gh workflow run wheels.yml --ref <branch>
# wait a few seconds, then take the id of the new run
gh run list --workflow wheels.yml --branch <branch> --event workflow_dispatch --limit 1 --json databaseId --jq ".[0].databaseId"
gh run watch <id> --exit-status
```

Only tag when this run is green. Report it as "pending" in the summary until then.

## 11. Summary

Print a results table like this:

```
## Release $ARGUMENTS — Pre-release Check Results

| Check                  | Status |
|------------------------|--------|
| Git state              | ...    |
| Version consistency    | ...    |
| tests/check-local.sh   | ...    |
| Dependencies           | ...    |
| Package name audit     | ...    |
| Email consistency      | ...    |
| ChangeLog              | ...    |
| Build & version verify | ...    |
| Wheels run on GitHub   | ...    |
```

Then, if all checks pass, ask the user:

> All checks passed. Would you like me to:
> 1. Commit all changes with message "Release vX.Y.Z"
> 2. Push the branch and run the wheels workflow (step 10)
> 3. Merge the pull request once "CI passed" is green
> 4. Tag the merge commit on `main` as `vX.Y.Z` and push the tag
>
> Or pick individual steps?

Wait for the user's response before taking any of those actions.
