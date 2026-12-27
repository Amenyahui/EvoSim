"""Partition committed ledgers by their generation key without rewriting them."""

import hashlib

import numpy as np
import pandas as pd

from evo_sim.models.plant_insect.audit.lifecycle_checks.events import close

UNPARTITIONED = {"allele_catalog", "mutations"}
ROUND_KEY = {"oviposition", "plant_proposals", "host_flows", "lagged_networks"}
CHILD_COHORT = {"offspring", "gamete_transmissions"}
CSV_OPTIONS = dict(float_precision="round_trip", low_memory=False)


def file_sha256(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def header_tables(path, names):
    return {
        name: pd.read_csv(
            path / f"{name}.csv", nrows=None if name in UNPARTITIONED else 0, **CSV_OPTIONS
        )
        for name in names
    }


class GenerationTable:
    """Consume archived rows in publication order using bounded Pandas chunks."""

    def __init__(self, file, header, key):
        self.reader = pd.read_csv(file, chunksize=1024, **CSV_OPTIONS)
        self.header = header
        self.key = key
        self.name = file.name
        self.remaining = header
        self.previous = -1
        self.rows = 0

    def __enter__(self):
        self.reader.__enter__()
        return self

    def __exit__(self, *exc):
        return self.reader.__exit__(*exc)

    def refill(self):
        if self.remaining.empty:
            self.remaining = next(self.reader, self.header)
            if not self.remaining.empty:
                values = self.remaining[self.key].to_numpy()
                assert values.dtype.kind in "iu", (self.name, "noninteger generation")
                assert values[0] >= self.previous and (np.diff(values) >= 0).all(), (
                    self.name,
                    "out-of-order published generations",
                )
                self.previous = values[-1]
        return not self.remaining.empty

    def take(self, generation):
        parts = []
        while self.refill():
            values = self.remaining[self.key].to_numpy()
            assert values[0] >= generation, (self.name, "unconsumed earlier generation", values[0])
            if values[0] > generation:
                break
            stop = np.searchsorted(values, generation, side="right")
            parts.append(self.remaining.iloc[:stop])
            self.remaining = self.remaining.iloc[stop:]
            self.rows += len(parts[-1])
        if not parts:
            return self.header
        return parts[0] if len(parts) == 1 else pd.concat(parts, ignore_index=True)


def round_tables(path, headers, stack):
    return {
        name: stack.enter_context(
            GenerationTable(
                path / f"{name}.csv",
                header,
                "reproduction_round" if name in ROUND_KEY else "generation",
            )
        )
        for name, header in headers.items()
        if name not in UNPARTITIONED
    }


def load_round(tables, streams, generation):
    for name, stream in streams.items():
        tables[name] = stream.take(generation + (name in CHILD_COHORT))
    for name in CHILD_COHORT:
        frame = tables[name]
        for key, offset in (("reproduction_round", -1), ("adult_cohort", 0)):
            if key in frame:
                close(frame[key], frame.generation + offset, (name, key))
