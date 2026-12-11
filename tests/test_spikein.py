import json
import math
import os
import pathlib

import pandas as pd
import pytest

from decombinator import io, pipeline
from decombinator.translate import (
    SPIKE,
    add_estimated_cell_count,
    check_prediction_interval,
    remove_spikein,
)

BETA = SPIKE["beta"]


def _mutate(seq: str, positions: list) -> str:
    bases = list(seq)
    for p in positions:
        bases[p] = "A" if bases[p] != "A" else "C"
    return "".join(bases)


@pytest.fixture
def clones() -> pd.DataFrame:
    junction = BETA["junction"]
    rows = [
        # exact spike-in
        ("TRBV12-4", "TRBJ1-2", junction, 1000, "1, 1, 0, 0, A"),
        # 1 edit, different V/J -> error copy
        ("TRBV20-1", "TRBJ2-5", _mutate(junction, [10]), 20, "2, 2, 0, 0, A"),
        # 2 edits (substitution + deletion) -> error copy
        (
            "TRBV12-4",
            "TRBJ1-2",
            _mutate(junction, [5])[:20] + junction[21:],
            5,
            "3, 3, 0, 0, A",
        ),
        # 3 edits -> kept
        ("TRBV12-4", "TRBJ1-2", _mutate(junction, [3, 9, 15]), 7, "4, 4, 0, 0, A"),
        # non-productive, empty junction -> kept
        ("TRBV12-4", "TRBJ1-2", "", 3, "5, 5, 0, 0, A"),
        # unrelated clone -> kept
        ("TRBV9", "TRBJ2-7", "TGTGCCAGCAGCTTCTAC", 40, "6, 6, 0, 0, A"),
    ]
    return pd.DataFrame(
        rows,
        columns=[
            "v_call",
            "j_call",
            "junction",
            "duplicate_count",
            "decombinator_id",
        ],
    )


def test_remove_spikein(clones: pd.DataFrame) -> None:
    filtered, stats = remove_spikein(clones, BETA)

    assert stats == {
        "exact_umis": 1000,
        "exact_dcrs": 1,
        "total_umis": 1025,
        "total_dcrs": 3,
    }
    assert list(filtered["duplicate_count"]) == [7, 3, 40]


def test_remove_spikein_none_present(clones: pd.DataFrame) -> None:
    filtered, stats = remove_spikein(clones.iloc[3:], BETA)
    assert stats["total_umis"] == 0
    assert stats["total_dcrs"] == 0
    assert len(filtered) == 3


@pytest.mark.parametrize(
    "umis, sample_type, expected",
    [
        (1200, "Blood", True),
        (800, "Blood", False),
        (1800, "Blood", False),
        (2500, "Tissue", True),
        (1200, "Tissue", False),
    ],
)
def test_check_prediction_interval(umis, sample_type, expected) -> None:
    within, lower, upper = check_prediction_interval(umis, "beta", sample_type)
    assert within is expected
    assert lower < upper


def test_add_estimated_cell_count() -> None:
    df = pd.DataFrame({"duplicate_count": [4, 8, 1]})
    # 512 spike UMIs / 256 cells = 2 transcripts per cell
    out = add_estimated_cell_count(df.copy(), 512)
    assert list(out["estimated_cell_count"]) == [2.0, 4.0, 0.5]

    out = add_estimated_cell_count(df.copy(), 0)
    assert all(math.isnan(x) for x in out["estimated_cell_count"])


def test_load_spikein(tmp_path: pathlib.Path) -> None:
    assert io.load_spikein(None) == SPIKE
    assert io.load_spikein("none") is None
    assert io.load_spikein("None") is None

    custom = {"beta": {"v": "TRBV9", "j": "TRBJ2-7", "junction": "TGT"}}
    path = tmp_path / "spike.json"
    path.write_text(json.dumps(custom))
    assert io.load_spikein(str(path)) == custom

    path.write_text(json.dumps({"beta": {"v": "TRBV9"}}))
    with pytest.raises(ValueError):
        io.load_spikein(str(path))


def test_pipeline_without_spikein(
    tmp_path: pathlib.Path, resource_location: pathlib.Path
) -> None:
    args = io.create_args_dict(
        infile=str((resource_location / "TINY_1.fq").resolve()),
        chain="b",
        bc_read="R2",
        dontgzip=True,
        outpath=f"{tmp_path}{os.sep}",
        tagfastadir="tests/resources/Decombinator-Tags-FASTAs",
        spikein=None,
    )
    pipeline.run(args)
    out = pd.read_csv(tmp_path / "dcr_TINY_1_beta.tsv", sep="\t")
    assert "estimated_cell_count" not in out.columns
