"""Read a settings file for the nanobacta command.

Checks the file with the schema of the workflow, and prints each setting as a variable of the command.
"""

import difflib
import os
import shlex
import sys
from pathlib import Path

try:
    import yaml
    from jsonschema import Draft202012Validator
except ImportError as error:
    sys.exit(f"\nError: --config-file needs the Python package {error.name}, which is part of Snakemake\n")

SCHEMA = Path(__file__).resolve().parent.parent / "schemas" / "config.schema.yaml"
# Variables of the nanobacta command that do not have the name of the setting in capital letters.
VARIABLES = {"samples": "SAMPLETABLE_INPUT", "working_dir": "OUTDIR", "conda_prefix": "CONDAENVS"}
TYPES = {
    "boolean": "true or false",
    "integer": "a whole number",
    "number": "a number",
    "string": "text",
    "null": "null",
}


def describe(error, names):
    """Return the problems of a schema error as text."""
    if error.validator == "additionalProperties":
        problems = []
        for name in error.instance:
            if name not in names:
                similar = difflib.get_close_matches(str(name), names, n=1, cutoff=0.85)
                hint = f". Did you mean '{similar[0]}'?" if similar else ""
                problems.append(f"'{name}' is not a setting{hint}")
        return problems
    name, value = ".".join(str(part) for part in error.path), error.instance
    if error.validator == "type":
        types = error.validator_value
        expected = " or ".join(TYPES[kind] for kind in ([types] if isinstance(types, str) else types))
        return [f"{name} is '{value}', but must be {expected}"]
    if error.validator == "minimum":
        return [f"{name} is {value}, but must be {error.validator_value} or more"]
    return [f"{name}: {error.message}"]


def read_config(path, allowed=()):
    """Return the settings of the file and its problems. Without allowed, all settings are accepted."""
    try:
        settings = yaml.safe_load(Path(path).read_text(encoding="utf-8-sig"))
    except OSError as error:
        return {}, [f"The file cannot be read: {error.strerror}"]
    except (yaml.YAMLError, UnicodeDecodeError) as error:
        return {}, [f"The file is not correct YAML: {error}"]
    if settings is None:
        return {}, []
    if not isinstance(settings, dict):
        return {}, ["The file must contain lines such as 'name: value'"]
    schema = yaml.safe_load(SCHEMA.read_text())
    if allowed:
        schema["properties"] = {name: schema["properties"][name] for name in allowed}
    problems = []
    for error in Draft202012Validator(schema).iter_errors(settings):
        problems += describe(error, list(schema["properties"]))
    return settings, problems


def find(path, folder):
    """Return the path of a file. A relative path starts from the current folder or the folder of the settings."""
    path = os.path.expanduser(path)
    other = os.path.join(folder, path)
    return other if not os.path.exists(path) and os.path.exists(other) else path


def main(path, *allowed):
    settings, problems = read_config(path, allowed)
    if problems:
        lines = "".join(f"\n  - {problem}" for problem in problems)
        hint = f"This file can only contain: {', '.join(allowed)}. " if allowed else ""
        sys.exit(
            f"\nError: The settings file cannot be used: {path}\n\nProblems:{lines}\n\n"
            f"{hint}All settings are described in config/README.md of Nanobacta\n"
        )
    for name, value in settings.items():
        if value is None:
            continue
        if name in ("samples", "plassembler_db"):
            value = find(value, os.path.dirname(os.path.abspath(path)))
        elif name == "conda_prefix":
            value = os.path.expanduser(value)
        print(f"{VARIABLES.get(name, name.upper())}={shlex.quote(str(value))}")


if __name__ == "__main__":
    main(*sys.argv[1:])
