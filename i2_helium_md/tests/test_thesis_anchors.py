"""The thesis runs on disk reproduce the committed numbers the figures quote.

The figure scripts only report a difference; the exact checks are here.
"""

from __future__ import annotations

import csv
from types import SimpleNamespace

import numpy as np
import pytest

from i2_helium_md.presets import RUNS_ROOT, TABLES_ROOT, pool_dir
from scripts.post_processing.thesis import (
    anchors,
    calibration_law_comparison_figure,
    calibration_scores,
    production_anisotropy_figure,
    production_lq_thesis_figure,
    production_shed_timing,
    production_law_comparison_figure,
    production_thesis_observable_table,
)
from scripts.common.calibration_runs import CALIBRATION_ROOT, calibration_runs

LAWS = production_thesis_observable_table.LAWS
pytestmark = pytest.mark.filterwarnings("ignore::RuntimeWarning")
needs_pools = pytest.mark.skipif(
    not all((pool_dir(law) / "detection.npz").is_file() for law in LAWS),
    reason="thesis pools not on disk")


def copy_with(path, tmp_path, label, column, value):
    """Copy of a committed table with one cell changed."""
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    hit = [r for r in rows if r["label"] == label]
    assert len(hit) == 1 and column in hit[0]
    hit[0][column] = value
    out = tmp_path / path.name
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return out


class TestAnchors:
    @pytest.fixture
    def table(self, tmp_path):
        path = tmp_path / "t.csv"
        path.write_text("label,container,nbar_det,midHot\nLQ,c,3.90284712,1.0016225\n")
        return path

    def test_equal_to_4_dp_is_no_difference(self, table):
        values = {"nbar_det": 3.90284, "midHot": 1.00162}
        assert anchors.row_differences(values, table, "LQ", "c") == []

    def test_a_difference_names_table_law_and_column(self, table):
        bad = anchors.row_differences({"nbar_det": 3.9040, "midHot": 1.00162}, table, "LQ")
        assert bad == ["t.csv LQ nbar_det: 3.9040 vs 3.9028"]

    def test_nan_is_a_difference(self, table):
        assert anchors.row_differences({"nbar_det": float("nan")}, table, "LQ")

    def test_wrong_container_or_missing_row_raises(self, table):
        with pytest.raises(ValueError, match="belongs to"):
            anchors.row_differences({"nbar_det": 3.9}, table, "LQ", "other")
        with pytest.raises(ValueError, match="expected one row"):
            anchors.row_differences({"nbar_det": 3.9}, table, "LQ_eff")

    def test_report_prints_each_difference_or_ok(self, capsys):
        anchors.report(["a", "b"], "fine")
        assert capsys.readouterr().out.splitlines() == [
            anchors.PREFIX + "a", anchors.PREFIX + "b"]
        anchors.report([], "fine")
        assert capsys.readouterr().out == "fine\n"


class TestTableOnDisk:
    """The observable table compares what it is about to write with the file."""

    @staticmethod
    def committed_rows():
        path = production_thesis_observable_table.OUT_EXTRA_CSV
        with open(path, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        return path, [{k: (float(v) if v and k != "label" else v) for k, v in r.items()}
                      for r in rows]

    def test_the_committed_table_has_no_difference(self):
        path, rows = self.committed_rows()
        assert anchors.table_differences(rows, path, "label") == []

    def test_one_changed_cell_gives_one_line_naming_law_and_column(self, tmp_path):
        path, rows = self.committed_rows()
        changed = copy_with(path, tmp_path, "LQ_eff", "bare_share", "0.5")
        (text,) = anchors.table_differences(rows, changed, "label")
        assert "LQ_eff bare_share" in text and changed.name in text

    def test_blank_against_number_and_a_missing_row_are_differences(self, tmp_path):
        path, rows = self.committed_rows()
        changed = [rows[0], {**rows[1], "KE1_mode_eV": 1.0}, *rows[2:]]
        assert anchors.table_differences(changed, path, "label") == [
            f"{path.name} LQ KE1_mode_eV: 1.0000 vs blank"]
        assert anchors.table_differences(rows[:-1], path, "label") == [
            f"{path.name} {rows[-1]['label']}: row not written"]

    def test_main_reports_the_drift_before_it_writes(self, tmp_path, monkeypatch, capsys):
        table = production_thesis_observable_table
        path, rows = self.committed_rows()
        changed = copy_with(path, tmp_path, "LQ", "bare_share", "0.5")
        per_n = [{"n": 1, "f_exp": 0.1}]
        monkeypatch.setattr(table, "build_tables", lambda: (per_n, rows))
        monkeypatch.setattr(table, "anchor_differences", lambda *a: [])
        monkeypatch.setattr(table, "OUT_EXTRA_CSV", changed)
        monkeypatch.setattr(table, "OUT_PER_N_CSV", tmp_path / "per_n.csv")
        assert table.main() == 0
        out = capsys.readouterr().out
        assert anchors.PREFIX + f"{changed.name} LQ bare_share: " in out
        assert anchors.table_differences(rows, changed, "label") == []   # then written

    def test_a_missing_file_has_nothing_to_compare(self, tmp_path):
        assert anchors.table_differences([{"label": "LQ", "x": 1.0}],
                                         tmp_path / "new.csv", "label") == []


# --- a changed committed value is reported ------------------------------------

def test_shed_timing_reports_law_and_column(tmp_path, monkeypatch):
    row = anchors.committed_row(TABLES_ROOT / "decoupled_release_scores.csv", "LQ")
    n_det = np.array([0.0, 1.0])
    read = SimpleNamespace(scored=np.array([True, True]), n_det=n_det,
                           ke_det_eV=np.array([0.0, float(row["KE1_mean"])]))
    bad = production_shed_timing.anchor_differences("LQ", read)
    assert any("LQ num_scored" in text for text in bad)
    assert any("LQ nbar_det" in text for text in bad)
    assert not any("KE1_mean" in text for text in bad)


def test_anisotropy_reports_the_size():
    series = production_anisotropy_figure.BetaSeries(n=np.array([0, 1]), beta=np.array([1.88, 2.1]))
    assert production_anisotropy_figure.anchor_differences(series, {0: 1.88, 1: 2.04, 2: 1.97}) == [
        "THESIS_DISCUSSION.md §13.3 (tag thesis-final) beta n = 1: 2.1 vs 2.04",
        "THESIS_DISCUSSION.md §13.3 (tag thesis-final) beta n = 2: None vs 1.97"]


def test_calibration_thesis_reports_law_and_quantity():
    def runs(rmse, margin):
        return {"LQ": {"rmse": rmse}}, {"LQ": {"row": {"margin_Aps": margin}}}

    rmse, margin = calibration_scores.committed_lq()
    assert calibration_scores.anchor_differences(*runs(rmse, margin)) == []
    bad = calibration_scores.anchor_differences(*runs(rmse * (1 + 1e-15), margin + 1.0))
    assert len(bad) == 2 and all("LQ" in text for text in bad)
    assert "RMSE" in bad[0] and "margin" in bad[1]


def references(fig):
    return (fig.load_he_abundance_reference(fig.ABUNDANCE_REF_PATH),
            fig.load_ihe_ked_reference(fig.IHE_KED_REFERENCE_DIR / "IHe_KED_reference.csv"))


def lq_differences():
    fig = production_lq_thesis_figure
    abundance, ked = references(fig)
    _, read = fig.load_pool()
    return fig.anchor_differences(fig.size_data(read, abundance), fig.ke_data(read, ked))


def law_differences(law):
    fig = production_law_comparison_figure
    return fig.anchor_differences(fig.load_law(law, *references(fig)))


# --- the stored runs reproduce the committed numbers ----------------------------

@needs_pools
def test_lq_figure():
    assert lq_differences() == []


@needs_pools
def test_lq_figure_reports_a_changed_value(tmp_path, monkeypatch):
    changed = copy_with(production_lq_thesis_figure.WINNERS_CSV, tmp_path, "LQ", "midHot", "9.0")
    monkeypatch.setattr(production_lq_thesis_figure, "WINNERS_CSV", changed)
    (text,) = lq_differences()
    assert "LQ midHot" in text


@needs_pools
@pytest.mark.parametrize("law", LAWS)
def test_law_comparison(law):
    assert law_differences(law) == []


@needs_pools
def test_law_comparison_reports_a_changed_value(tmp_path, monkeypatch):
    changed = copy_with(production_law_comparison_figure.EXTRA_CSV, tmp_path, "LQ_eff", "bare_share", "9")
    monkeypatch.setattr(production_law_comparison_figure, "EXTRA_CSV", changed)
    (text,) = law_differences("LQ_eff")
    assert "LQ_eff bare_share" in text


@needs_pools
def test_anisotropy():
    fig = production_anisotropy_figure
    model = fig.model_beta(fig.RUN_DIR, fig.N_MAX_MODEL, fig.MIN_COUNT)
    assert fig.anchor_differences(model, fig.ANCHOR_BETA_MODEL) == []


@needs_pools
def test_observable_table():
    table = production_thesis_observable_table
    per_n, extra = table.build_tables()
    assert table.anchor_differences(per_n, extra) == []


@needs_pools
def test_observable_table_reports_a_changed_value(tmp_path, monkeypatch):
    table = production_thesis_observable_table
    changed = copy_with(table.SCORE_TABLE_CSV, tmp_path, "CC", "KE2_med", "9.0")
    monkeypatch.setattr(table, "SCORE_TABLE_CSV", changed)
    (text,) = table.anchor_differences(*table.build_tables())
    assert "CC KE2_med" in text


@pytest.mark.skipif(
    not all((pool_dir(law) / "stage1_events.npz").is_file()
            for law in production_shed_timing.LAWS),
    reason="merged thesis pools not on disk")
@pytest.mark.parametrize("law", production_shed_timing.LAWS)
def test_shed_timing(law):
    timing = production_shed_timing
    assert timing.anchor_differences(law, timing.read_law(law)) == []


@pytest.mark.skipif(not all((CALIBRATION_ROOT / name / "ion.npz").is_file()
                            for name in calibration_runs()),
                    reason="calibration runs not on disk")
def test_calibration_thesis():
    runs18 = calibration_scores.run_18a()
    runs9, _ = calibration_scores.run_9a()
    assert calibration_scores.anchor_differences(runs18, runs9) == []


@pytest.mark.skipif(not all((CALIBRATION_ROOT / name / "ion.npz").is_file()
                            for name in calibration_runs()),
                    reason="calibration runs not on disk")
def test_stored_18a_runs_reproduce_the_committed_csvs():
    """The stored 18 A runs, scored over 20 ps, give the committed series and
    scores exactly: the values as the CSVs write them (repr of the float)."""
    runs18 = calibration_scores.run_18a()
    out = calibration_scores.OUT_DIR
    stem = calibration_scores.STEM
    with open(out / f"{stem}_series.csv", newline="", encoding="utf-8") as fh:
        committed = [r for r in csv.DictReader(fh) if r["case"] == "18A"]
    rows = [{"case": "18A", "law": label, "time_ps": str(t), "mean_speed_Aps": str(v)}
            for label, d in runs18.items() for t, v in zip(d["t"], d["v"])]
    assert rows == committed
    with open(out / f"{stem}_scores.csv", newline="", encoding="utf-8") as fh:
        scores = {r["law"]: r for r in csv.DictReader(fh)}
    for label, d in runs18.items():
        assert (str(d["rmse"]), str(d["escape"])) == (scores[label]["rmse_18A_Aps"],
                                                      scores[label]["escape_18A"])


@pytest.mark.skipif(not all((CALIBRATION_ROOT / name / "ion.npz").is_file()
                            for name in calibration_runs()),
                    reason="calibration runs not on disk")
def test_a_stored_18a_run_shorter_than_the_scored_length_is_refused(monkeypatch):
    monkeypatch.setattr(calibration_scores, "SCORE_STEPS", 10**6)
    with pytest.raises(ValueError, match="fewer than"):
        calibration_scores.run_18a()


def test_calibration_law_comparison_figure():
    fig = calibration_law_comparison_figure
    assert fig.anchor_differences(fig.read_scores(), fig.read_series()) == []


def test_missing_run_names_the_driver(tmp_path, monkeypatch):
    """Scripts that read one run directory name the driver that makes it."""
    from scripts.post_processing.thesis import legacy_ke_size_figure, legacy_ked_shapes_figure

    for mod, driver in ((production_lq_thesis_figure, "gen_thesis_laws.py"),
                        (production_anisotropy_figure, "gen_thesis_laws.py"),
                        (legacy_ke_size_figure, "gen_legacy_runs.py"),
                        (legacy_ked_shapes_figure, "gen_legacy_runs.py")):
        monkeypatch.setattr(mod, "RUN_DIR", tmp_path / "gone")
        with pytest.raises(FileNotFoundError, match=driver):
            mod.main()


def _diagnostics():
    """(module, main arguments, driver) of every kept diagnostic plot."""
    from scripts.post_processing.diagnostics import plot_detection_summary
    from scripts.post_processing.legacy_diagnostics import (
        plot_experimental_comparison,
        plot_legacy_hedft_comparison,
        plot_paper_cov,
        plot_paper_v2,
        plot_paper_v3,
        plot_paper_v4,
        plot_run_summary,
    )

    legacy, laws = "gen_legacy_runs.py", "gen_thesis_laws.py"
    paper = (["--no-show"],)
    return [(plot_run_summary, (), legacy), (plot_legacy_hedft_comparison, (), legacy),
            (plot_experimental_comparison, (), legacy), (plot_paper_v2, paper, legacy),
            (plot_paper_v3, paper, legacy), (plot_paper_v4, paper, legacy),
            (plot_paper_cov, paper, legacy), (plot_detection_summary, (), laws)]


@pytest.mark.parametrize("state", ["missing", "empty"])
def test_diagnostics_name_the_driver_of_their_run(tmp_path, monkeypatch, state):
    """Same message on a fresh clone; nothing is created in the run directory."""
    run = tmp_path / "run"
    if state == "empty":
        run.mkdir()
    for mod, args, driver in _diagnostics():
        if state == "empty" and mod.__name__.endswith("plot_detection_summary"):
            continue        # an existing run without detection.npz has its own message
        monkeypatch.setattr(mod, "RUN_DIR", run)
        with pytest.raises(FileNotFoundError, match=driver):
            mod.main(*args)
        assert (sorted(run.iterdir()) if run.exists() else None) == (
            [] if state == "empty" else None), mod.__name__


def test_shed_timing_refuses_an_unverified_pool(tmp_path, monkeypatch):
    """Review finding 3: merged files without pool.json were never verified."""
    pool = tmp_path / "LQ_N6000"
    pool.mkdir()
    (pool / "stage1_events.npz").write_bytes(b"")
    monkeypatch.setattr(production_shed_timing, "pool_dir", lambda law: pool)
    with pytest.raises(FileNotFoundError, match="pool.json"):
        production_shed_timing.read_law("LQ")
    from scripts.post_processing.thesis import production_chord_map
    (pool / "detection.npz").write_bytes(b"")
    monkeypatch.setattr(production_chord_map, "pool_dir", lambda law: pool)
    with pytest.raises(FileNotFoundError, match="pool.json"):
        production_chord_map._decoupled_read("LQ")


def test_missing_pool_names_the_driver(tmp_path, monkeypatch):
    from scripts.post_processing.thesis import legacy_continuum_drag_figure, production_chord_map

    gone = tmp_path / "runs"
    for mod in (production_shed_timing, production_chord_map):
        monkeypatch.setattr(mod, "pool_dir", lambda law: gone / law)
        with pytest.raises(FileNotFoundError, match="gen_thesis_laws.py"):
            mod.main()
    monkeypatch.setattr(production_thesis_observable_table, "pool_dir", lambda law: gone / law)
    with pytest.raises(FileNotFoundError, match="gen_thesis_laws.py"):
        production_thesis_observable_table.main()
    monkeypatch.setattr(production_law_comparison_figure, "RUNS_DIR", gone)
    with pytest.raises(FileNotFoundError, match="gen_thesis_laws.py"):
        production_law_comparison_figure.main()
    monkeypatch.setattr(legacy_continuum_drag_figure, "RUNS_ROOT", gone)
    with pytest.raises(FileNotFoundError, match="gen_legacy_runs.py"):
        legacy_continuum_drag_figure.main()


def test_unfinished_run_names_the_driver(tmp_path, monkeypatch):
    """A directory without its result file, as an interrupted run leaves it."""
    from scripts.post_processing.thesis import (
        legacy_continuum_drag_figure,
        legacy_ke_size_figure,
        legacy_ked_shapes_figure,
        production_chord_map,
    )

    empty = tmp_path / "unfinished"
    empty.mkdir()
    laws, legacy = "gen_thesis_laws.py", "gen_legacy_runs.py"
    monkeypatch.setattr(production_law_comparison_figure, "RUNS_DIR", tmp_path)
    monkeypatch.setattr(legacy_continuum_drag_figure, "RUNS_ROOT", tmp_path)
    for name in ("LQ_N6000", "legacy_9A_N2000"):
        (tmp_path / name).mkdir()
    for mod in (production_shed_timing, production_chord_map):
        monkeypatch.setattr(mod, "pool_dir", lambda law: empty)
    monkeypatch.setattr(production_thesis_observable_table, "pool_dir", lambda law: empty)
    for mod in (production_lq_thesis_figure, production_anisotropy_figure, legacy_ke_size_figure,
                legacy_ked_shapes_figure):
        monkeypatch.setattr(mod, "RUN_DIR", empty)
    for mod, driver in ((production_shed_timing, laws), (production_chord_map, laws),
                        (production_thesis_observable_table, laws), (production_lq_thesis_figure, laws),
                        (production_anisotropy_figure, laws), (production_law_comparison_figure, laws),
                        (legacy_ke_size_figure, legacy), (legacy_ked_shapes_figure, legacy),
                        (legacy_continuum_drag_figure, legacy)):
        with pytest.raises(FileNotFoundError, match=driver):
            mod.main()
