"""`plunge_dive.io.tracks` 的读取健壮性烟雾测试。"""

from __future__ import annotations

import glob
import os

import numpy as np
import pytest

from plunge_dive.io.tracks import DiveTrack, load_all_tracks, load_dive_track


TRACK_DIR = os.path.join(
    os.path.dirname(__file__), "..", "..", "data", "raw", "tracks"
)


def _first_csv() -> str:
    files = sorted(glob.glob(os.path.join(TRACK_DIR, "bird_speed_*.csv")))
    if not files:
        pytest.skip("data/raw/tracks/ 里没有 CSV 可供测试。")
    return files[0]


def test_load_single_returns_well_shaped_track():
    t = load_dive_track(_first_csv())
    assert isinstance(t, DiveTrack)
    n = t.n_frames
    assert n >= 2
    for arr in (
        t.time_to_impact, t.x_rel, t.z_above_water,
        t.speed_raw, t.speed_smooth,
    ):
        assert arr.shape == (n,)
        assert arr.dtype == np.float64


def test_impact_frame_is_zero_anchored():
    """最后一帧必须是时间零点与高度零点。"""
    t = load_dive_track(_first_csv())
    assert t.time_to_impact[-1] == pytest.approx(0.0, abs=1e-15)
    assert t.z_above_water[-1] == pytest.approx(0.0, abs=1e-15)
    assert t.x_rel[-1] == pytest.approx(0.0, abs=1e-15)
    # 冲击前的帧都应该是负时间、正高度
    assert np.all(t.time_to_impact[:-1] < 0.0)
    assert np.all(t.z_above_water[:-1] >= 0.0)


def test_load_all_finds_every_csv():
    files = glob.glob(os.path.join(TRACK_DIR, "bird_speed_*.csv"))
    if not files:
        pytest.skip("无轨迹数据。")
    tracks = load_all_tracks(TRACK_DIR)
    assert len(tracks) == len(files)
    # 按文件名排序 → source 必须同样单调
    sources = [t.source for t in tracks]
    assert sources == sorted(sources)


def test_scale_is_finite_and_positive():
    t = load_dive_track(_first_csv())
    assert np.isfinite(t.scale_m_per_px)
    assert t.scale_m_per_px > 0.0
