"""Use the frozen independent checker with generation-bounded event tables."""

import hashlib
import inspect
from pathlib import Path

import bounded_tables

from evo_sim.models.plant_insect.audit import lifecycle, run
from evo_sim.models.plant_insect.audit.lifecycle_checks import events


def replace_once(source, old, new):
    assert source.count(old) == 1, f"Frozen checker anchor drift: {old[:100]}"
    return source.replace(old, new, 1)


def replace_region(source, beginning, ending, replacement):
    begin = source.index(beginning)
    end = source.index(ending, begin + len(beginning))
    assert source.count(beginning) == 1 and source.count(ending) == 1
    return source[:begin] + replacement + source[end:]


def module_source(module):
    return Path(inspect.getsourcefile(module)).read_text(encoding="utf-8")


def install_reader(source_root):
    """Install an audit-only adapter, with no modifications to the frozen package."""
    assert __debug__
    for module in (events, lifecycle, run):
        assert Path(module.__file__).resolve().is_relative_to(source_root.resolve())

    old_hash = "hashlib.sha256((path / name).read_bytes()).hexdigest()"
    event_source = replace_once(module_source(events), old_hash, "file_sha256(path / name)")
    event_source = replace_region(
        event_source,
        "    tables = {\n        name: pd.read_csv",
        '    for name in ("offspring", "mutations", "gamete_transmissions"):',
        "    tables = header_tables(path, names)\n",
    )
    vars(events).update(
        file_sha256=bounded_tables.file_sha256, header_tables=bounded_tables.header_tables
    )
    exec(compile(event_source, "<bounded-audit/events.py>", "exec"), vars(events))

    run_source = replace_once(module_source(run), old_hash, "file_sha256(path / name)")
    run.file_sha256 = bounded_tables.file_sha256
    exec(compile(run_source, "<bounded-audit/run.py>", "exec"), vars(run))

    source = module_source(lifecycle)
    source = replace_once(
        source,
        "from functools import partial",
        "from contextlib import ExitStack\nfrom functools import partial",
    )
    source = replace_once(
        source,
        "def audit_run_lifecycle(path, meta):",
        """def audit_run_lifecycle(path, meta):
    with ExitStack() as stack:
        return _audit_in_order(path, meta, stack)


def _audit_in_order(path, meta, stack):""",
    )
    source = replace_once(
        source,
        "    disabled, panel_digests, feedback_ledger = read_feedback(",
        "    streams = round_tables(path, tables, stack)\n"
        "    disabled, panel_digests, feedback_ledger = read_feedback(",
    )
    source = replace_once(
        source,
        '        assert all(tables[name].empty for name in names if name != "allele_catalog")',
        '        assert all(tables[name].empty for name in names if name != "allele_catalog")\n'
        "        assert not any(stream.refill() for stream in streams.values())",
    )
    source = replace_region(
        source,
        '    tx = tables["gamete_transmissions"]',
        '    calls = {(r["generation"], r["kind"]): r for r in meta["slim_calls"]}',
        """    snapshot_sizes = [
        sum(state[kind + "_genotypes"].size for kind in ("plant", "insect"))
        for state in states
    ]
    retained_values = sum(snapshot_sizes)
    track_storage = "stored_genotype_values" in meta
    streaming = meta.get("genotype_storage_mode") == "generation_stream_v1"
    seen_mutations = set()
""",
    )
    source = replace_once(
        source,
        "    for t, state in enumerate(states):\n        pl, hl",
        """    for t, state in enumerate(states):
        load_round(tables, streams, t)
        tx = tables["gamete_transmissions"]
        retained_values += len(tx)
        if track_storage and streaming:
            next_size = snapshot_sizes[t + 1] if t + 1 < len(states) else 0
            assert snapshot_sizes[t] + next_size + len(tx) <= spec["max_genotype_values_safety"]
        unique_keys(
            tx, ("generation", "kind", "offspring_id", "role", "copy", "locus_id"), "transmissions"
        )
        tx_lookup = {
            (r.generation, r.kind, r.offspring_id, r.role, r.copy, r.locus_id): r
            for r in tx.itertuples()
        }
        seen_tx = set()
        oviposition = tables["oviposition"]
        unique_keys(oviposition, keys["oviposition"], "oviposition")
        oviposition_lookup = {
            (row.reproduction_round, row.maternal_id, row.egg_index): row
            for row in oviposition.itertuples()
        }
        pl, hl""",
    )
    source = replace_once(
        source,
        "        if t + 1 == len(states):\n            continue",
        """        if t + 1 == len(states):
            assert not tx_lookup, "orphan transmission after final transition"
            for name in expected:
                check_rows(tables[name], keys[name], expected[name], name)
            continue""",
    )
    source = replace_region(
        source,
        '            recorded = tables["oviposition"]',
        '                acceptance_probabilities,\n                "contact probabilities",',
        """            recorded = oviposition_lookup[t, hids[m], egg_indices[j]]
            close(
                json.loads(recorded.contact_probabilities),
""",
    )
    source = replace_region(
        source,
        '            ov = tables["oviposition"]',
        '            expected["offspring"][t + 1, "insect", row.offspring_id]["egg_index"]',
        """            ov = oviposition_lookup[t, row.maternal_id, egg_indices[egg]]
            assert row.oviposition_event_id == ov.event_id
            assert ov.offspring_id == row.offspring_id
""",
    )
    source = replace_once(
        source,
        "    if feedback_ledger is not None:\n        check_rows(",
        """        assert seen_tx == set(tx_lookup), ("orphan/missing transmission", set(tx_lookup) ^ seen_tx)
        for name in expected:
            check_rows(tables[name], keys[name], expected[name], name)
            expected[name].clear()
    for name, stream in streams.items():
        assert not stream.refill(), ("rows beyond final generation", name)
    if track_storage:
        assert retained_values == meta["stored_genotype_values"]
        if not streaming:
            assert retained_values <= spec["max_genotype_values_safety"]
    if feedback_ledger is not None:
        check_rows(""",
    )
    source = replace_once(
        source,
        '    assert seen_tx == set(tx_lookup), ("orphan/missing transmission", set(tx_lookup) ^ seen_tx)\n    assert seen_mutations',
        "    assert seen_mutations",
    )
    source = replace_once(
        source,
        "    for name in expected:\n        check_rows(tables[name], keys[name], expected[name], name)\n",
        "",
    )
    for name in ("events", "plants", "offspring", "allele_contributions"):
        source = replace_once(source, f'len(tables["{name}"])', f'streams["{name}"].rows')
    vars(lifecycle).update(
        read_records=events.read_records,
        round_tables=bounded_tables.round_tables,
        load_round=bounded_tables.load_round,
    )
    exec(compile(source, "<bounded-audit/lifecycle.py>", "exec"), vars(lifecycle))
    return {
        "events": hashlib.sha256(event_source.encode()).hexdigest(),
        "run": hashlib.sha256(run_source.encode()).hexdigest(),
        "lifecycle": hashlib.sha256(source.encode()).hexdigest(),
    }
