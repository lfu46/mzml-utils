"""Tests for the pairing module."""

import pytest

from mzml_utils.pairing import match_precursors, group_ms1_cycles, pair_hcd_ethcd


class TestMatchPrecursors:
    def test_exact_match(self):
        matched, ppm, offset = match_precursors(500.0, 500.0, 2, tolerance_ppm=10.0)
        assert matched is True
        assert ppm == pytest.approx(0.0)
        assert offset == 0

    def test_within_tolerance(self):
        matched, ppm, offset = match_precursors(500.001, 500.0, 2, tolerance_ppm=10.0)
        assert matched is True
        assert ppm < 10.0

    def test_outside_tolerance(self):
        # 500.0 vs 510.0 at charge 2 is too far even with isotope offsets
        matched, ppm, offset = match_precursors(500.0, 510.0, 2, tolerance_ppm=10.0)
        assert matched is False

    def test_isotope_offset(self):
        # Shift by 1 isotope for charge 2: 1.003355/2 = 0.5017
        from mzml_utils.constants import NEUTRON_MASS
        shifted_mz = 500.0 - NEUTRON_MASS / 2
        matched, ppm, offset = match_precursors(500.0, shifted_mz, 2, tolerance_ppm=10.0)
        assert matched is True
        assert offset == 1


class TestGroupMs1Cycles:
    def test_basic_grouping(self):
        scans = [
            {'scan_num': 1, 'activation_type': 'MS1'},
            {'scan_num': 2, 'activation_type': 'HCD'},
            {'scan_num': 3, 'activation_type': 'HCD'},
            {'scan_num': 4, 'activation_type': 'EThcD'},
            {'scan_num': 5, 'activation_type': 'MS1'},
            {'scan_num': 6, 'activation_type': 'HCD'},
        ]
        cycles = group_ms1_cycles(scans)
        assert len(cycles) == 2
        assert cycles[0][0]['scan_num'] == 1
        assert len(cycles[0][1]) == 3  # 2 HCD + 1 EThcD
        assert cycles[1][0]['scan_num'] == 5
        assert len(cycles[1][1]) == 1

    def test_no_ms1(self):
        scans = [
            {'scan_num': 1, 'activation_type': 'HCD'},
            {'scan_num': 2, 'activation_type': 'EThcD'},
        ]
        cycles = group_ms1_cycles(scans)
        assert len(cycles) == 1
        assert cycles[0][0] is None
        assert len(cycles[0][1]) == 2

    def test_act_type_alias(self):
        """Should also accept 'act_type' key."""
        scans = [
            {'scan_num': 1, 'act_type': 'MS1'},
            {'scan_num': 2, 'act_type': 'HCD'},
        ]
        cycles = group_ms1_cycles(scans)
        assert len(cycles) == 1


class TestPairHcdEthcd:
    def test_basic_pairing(self):
        cycles = [
            (
                {'scan_num': 1, 'activation_type': 'MS1'},
                [
                    {'scan_num': 2, 'activation_type': 'HCD',
                     'precursor_mz': 500.25, 'precursor_charge': 2},
                    {'scan_num': 3, 'activation_type': 'HCD',
                     'precursor_mz': 600.30, 'precursor_charge': 3},
                    {'scan_num': 4, 'activation_type': 'EThcD',
                     'precursor_mz': 500.25, 'precursor_charge': 2},
                ],
            )
        ]
        paired = pair_hcd_ethcd(cycles)
        assert 2 in paired
        assert paired[2] == 4
        assert 3 not in paired

    def test_no_ethcd(self):
        cycles = [
            (
                {'scan_num': 1, 'activation_type': 'MS1'},
                [
                    {'scan_num': 2, 'activation_type': 'HCD',
                     'precursor_mz': 500.0, 'precursor_charge': 2},
                ],
            )
        ]
        paired = pair_hcd_ethcd(cycles)
        assert len(paired) == 0


class _RecordReader:
    """A reader that keeps the instrument's trigger record, as a spectrum cache does."""

    def __init__(self, masters):
        self._masters = masters

    def raw_meta(self, scan_num):
        master = self._masters.get(scan_num)
        return {'master scan number': float(master)} if master else {}


def _scan(num, act, mz=0.0, z=0, master=None):
    d = {'scan_num': num, 'activation_type': act, 'precursor_mz': mz, 'precursor_charge': z}
    if master is not None:
        d['master_scan'] = master
    return d


class TestPairByTriggerRecord:
    """The instrument's record decides; the m/z rule is a labelled fallback."""

    def test_one_precursor_fragmented_twice_in_a_cycle(self):
        # scans 2 and 3 are two HCD events of the same precursor; 4 belongs to 2, 5 to 3
        def cycles(with_record):
            m = (lambda s: s) if with_record else (lambda s: None)
            return [({'scan_num': 1, 'activation_type': 'MS1'},
                     [_scan(2, 'HCD', 800.5, 3), _scan(3, 'HCD', 800.5, 3),
                      _scan(4, 'EThcD', 800.5, 3, m(2)), _scan(5, 'EThcD', 800.5, 3, m(3))])]
        with pytest.warns(UserWarning, match='rest on precursor m/z'):
            by_rule = pair_hcd_ethcd(cycles(False))
        assert by_rule == {2: 5}                      # the older rule: scan 3 loses its child
        assert pair_hcd_ethcd(cycles(True)) == {2: 4, 3: 5}

    def test_a_dependent_scan_in_the_next_cycle(self):
        cycles = [({'scan_num': 1, 'activation_type': 'MS1'}, [_scan(2, 'HCD', 800.5, 3)]),
                  ({'scan_num': 3, 'activation_type': 'MS1'},
                   [_scan(4, 'EThcD', 800.5, 3, master=2), _scan(5, 'HCD', 800.5, 3)])]
        assert pair_hcd_ethcd(cycles) == {2: 4}       # not scan 5, the same m/z in the same cycle

    def test_all_children_keeps_every_dependent_scan(self):
        cycles = [({'scan_num': 1, 'activation_type': 'MS1'},
                   [_scan(2, 'HCD', 800.5, 3)] + [_scan(n, 'EThcD', 800.5, 3, master=2) for n in (3, 4, 5)])]
        assert pair_hcd_ethcd(cycles) == {2: 5}       # the older return: one scan, the last
        assert pair_hcd_ethcd(cycles, all_children=True) == {2: [3, 4, 5]}

    def test_the_reader_supplies_the_record(self):
        import warnings
        cycles = [({'scan_num': 1, 'activation_type': 'MS1'},
                   [_scan(2, 'HCD', 800.5, 3), _scan(3, 'HCD', 800.5, 3),
                    _scan(4, 'EThcD', 800.5, 3), _scan(5, 'EThcD', 800.5, 3)])]
        sources = {}
        with warnings.catch_warnings():
            warnings.simplefilter('error')            # a pair by record raises no warning
            paired = pair_hcd_ethcd(cycles, reader=_RecordReader({4: 2, 5: 3}), sources=sources)
        assert paired == {2: 4, 3: 5}
        assert sources == {4: 'record', 5: 'record'}

    def test_the_fallback_is_labelled_and_counted(self):
        cycles = [({'scan_num': 1, 'activation_type': 'MS1'},
                   [_scan(2, 'HCD', 800.5, 3), _scan(3, 'HCD', 650.2, 2),
                    _scan(4, 'EThcD', 800.5, 3, master=2), _scan(5, 'EThcD', 650.2, 2)])]
        sources = {}
        with pytest.warns(UserWarning, match='1 of 2 HCD-EThcD pairs rest on precursor m/z'):
            paired = pair_hcd_ethcd(cycles, reader=_RecordReader({}), sources=sources)
        assert paired == {2: 4, 3: 5}
        assert sources == {4: 'record', 5: 'mz_rule'}

    def test_a_missing_or_empty_record_value_is_no_record(self):
        from mzml_utils.pairing import _as_scan
        assert _as_scan(None) is None and _as_scan('') is None and _as_scan(float('nan')) is None
        assert _as_scan(0) is None and _as_scan('37831.0') == 37831
