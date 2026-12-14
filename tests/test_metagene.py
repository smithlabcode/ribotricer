"""Tests for metagene read-length filtering (issue #175)."""

from __future__ import annotations

import pytest
from click.testing import CliRunner

from ribotricer.cli import cli
from ribotricer.metagene import metagene_coverage


def test_all_read_lengths_below_meta_min_reads_exits_with_hint(tmp_path) -> None:
    with pytest.raises(SystemExit) as exc:
        metagene_coverage(
            [], {}, {28: 50, 29: 99}, str(tmp_path / "x"), meta_min_reads=100
        )
    assert "--meta-min-reads" in str(exc.value)


def test_learn_cutoff_exposes_meta_min_reads() -> None:
    result = CliRunner().invoke(cli, ["learn-cutoff", "--help"])
    assert "--meta-min-reads" in result.output
