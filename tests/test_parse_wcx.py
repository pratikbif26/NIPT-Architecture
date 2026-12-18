import pytest

from parse_wcx_stats import parse

TD = "test_data"


def test_good_file_22_rows():
    res = parse(f"{TD}/t21_statistics.txt")
    assert len(res) == 22 and res["21"][0] == 5.0


def test_no_zscore_column_fails():
    with pytest.raises(SystemExit):
        parse(f"{TD}/nozscore_statistics.txt")


def test_missing_chr13_fails():
    with pytest.raises(SystemExit):
        parse(f"{TD}/nochr13_statistics.txt")
