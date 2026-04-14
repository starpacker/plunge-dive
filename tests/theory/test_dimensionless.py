"""无量纲数模块的单元测试与塘鹅 regime 的区间校验。

目的有两个：
1. 纯函数层 (`reynolds` / `froude` / `weber` / `mach`) 的代数正确性；
2. 塘鹅在默认速度下，各相位的假设条件必须全部通过——否则意味着 theory 章节
   的假设与实际数值相矛盾，属于 charter 级 bug。
"""

from __future__ import annotations

import pytest

from plunge_dive.io.constants import AIR, G, GANNET, SIGMA_AIR_WATER, WATER
from plunge_dive.theory.dimensionless import (
    aerial_regime,
    froude,
    gannet_regime_report,
    impact_regime,
    mach,
    reynolds,
    underwater_regime,
    weber,
)


# ---------------------------------------------------------------------
# 纯函数代数正确性
# ---------------------------------------------------------------------

def test_reynolds_matches_definition():
    V, L = 10.0, 0.5
    Re = reynolds(V, L, WATER)
    assert Re == pytest.approx(WATER.rho * V * L / WATER.mu, rel=1e-15)
    # 5e3 kg/(m s) / 1e-3 = 5e6
    assert Re == pytest.approx(5.0e6, rel=1e-12)


def test_reynolds_uses_abs_V():
    """负速度输入应按 |V| 处理，无量纲数应相同。"""
    a = reynolds(-7.0, 0.1, AIR)
    b = reynolds(+7.0, 0.1, AIR)
    assert a == pytest.approx(b, rel=1e-15)


def test_froude_matches_definition():
    V, L = 5.0, 2.0
    Fr = froude(V, L)
    assert Fr == pytest.approx(V / (G * L) ** 0.5, rel=1e-15)


def test_weber_matches_definition():
    V, L, rho = 10.0, 0.01, WATER.rho
    We = weber(V, L, rho)
    assert We == pytest.approx(rho * V * V * L / SIGMA_AIR_WATER, rel=1e-15)


def test_mach_below_three_hundredth():
    """塘鹅最大速度 ~40 m/s 下空气 Mach 也应 < 0.2 → 不可压安全。"""
    assert mach(40.0, AIR) < 0.2
    assert mach(40.0, WATER) < 0.05


# ---------------------------------------------------------------------
# 塘鹅 regime 假设必须全部满足
# ---------------------------------------------------------------------

def test_aerial_assumptions_hold_for_gannet():
    r = aerial_regime(17.0)
    assert r.phase == "aerial"
    assert all(r.assumptions_ok.values()), r.assumptions_ok
    # 空中 Re 应落在 1e5 ~ 1e7
    assert 1e5 < r.Re < 1e7


def test_impact_assumptions_hold_for_gannet():
    r = impact_regime(17.0)
    assert r.phase == "impact"
    assert all(r.assumptions_ok.values()), r.assumptions_ok
    # 关键数量级：Fr² > 100, We > 1e3
    assert r.Fr * r.Fr > 100.0
    assert r.We is not None and r.We > 1e3


def test_underwater_assumptions_hold_for_gannet():
    r = underwater_regime(16.4)
    assert r.phase == "underwater"
    assert all(r.assumptions_ok.values()), r.assumptions_ok
    # 水下 Re 比空中大一个量级以上
    assert r.Re > 1e6


def test_report_contains_three_phases():
    report = gannet_regime_report()
    assert [r.phase for r in report] == ["aerial", "impact", "underwater"]


# ---------------------------------------------------------------------
# 低速极限：入水假设开始失效
# ---------------------------------------------------------------------

def test_impact_assumptions_fail_at_slow_impact():
    """`Fr² ≫ 1` 依赖高速度；在 1 m/s 的假想慢速冲击下重力不可忽略。

    这个测试不是 regression，而是表明我们的假设判据是"可报警的"，
    不是恒真。如果将来有人把阈值调松到永远通过，这个测试会在慢速下失败。
    """
    r = impact_regime(1.0)
    # Fr² ≈ 1/(g·d_beak) ≈ 2.9 → 小于 100 → 应为 False
    assert not r.assumptions_ok["Fr^2 >> 1 (gravity negligible during impact)"]
