"""Read and merge YAML configuration mappings."""

from copy import deepcopy
from pathlib import Path

import yaml


def merge_config(base, overrides):
    """Merge nested mappings without aliases; lists/scalars (including null) replace."""
    if not isinstance(base, dict) or not isinstance(overrides, dict):
        raise ValueError("Configuration and overrides must be mappings")
    result = deepcopy(base)
    for key, value in overrides.items():
        if isinstance(value, dict) and isinstance(result.get(key), dict):
            result[key] = merge_config(result[key], value)
        else:
            result[key] = deepcopy(value)
    return result


def read_config(path):
    try:
        config = yaml.load(
            Path(path).read_text(encoding="utf-8"),
            Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader),
        )
    except (OSError, UnicodeError, yaml.YAMLError) as error:
        raise ValueError(f"Cannot read configuration {path}: {error}") from error
    if not isinstance(config, dict):
        raise ValueError("Configuration must be a mapping")
    return config
