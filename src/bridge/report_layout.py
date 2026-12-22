"""BRIDGE report filenames and compatibility with archived run tables."""

from pathlib import Path

REPORT = "report.csv"
RESISTANCE = "resistance.csv"
IDENTIFICATION = "evidence/identification.csv"
AMR_CALLS = "evidence/amr_calls.csv"
BASELINES = "evidence/baselines.csv"

_LEGACY = {
    IDENTIFICATION: "identification_summary_all.csv",
    AMR_CALLS: "amr_summary_all.csv",
    RESISTANCE: "predicted_phenotype_all.csv",
}


def input_table(folder: Path, name: str) -> Path:
    """Prefer the new table, including a valid header-only table."""
    path = Path(folder) / name
    if not path.is_file() and name in _LEGACY:
        return Path(folder) / _LEGACY[name]
    return path


def merge_report(outcomes: list[dict], clinical: list[dict]) -> list[dict]:
    """Keep every sample and repeat outcome fields for each reported organism."""
    by_sample: dict[str, dict[str, dict]] = {}
    for row in clinical:
        by_sample.setdefault(row['sample'], {}).setdefault(row['organism'], row)
    return [
        {**sample, **row}
        for sample in outcomes
        for row in by_sample.get(sample['sample'], {'': {'organism': ''}}).values()
    ]
