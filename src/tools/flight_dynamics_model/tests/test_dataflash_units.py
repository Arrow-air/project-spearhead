"""DataFlash units and scaling, checked against pymavlink and ArduPilot's log conventions.

Rule under test (spearhead/dataflash.py): ``decode`` returns pymavlink's values; their unit is
pymavlink's effective unit (FMTU unit with the multiplier's prefix for unscaled formats). The
analysis shows the FMTU base unit, converting unscaled fields by their multiplier exactly once and
leaving format-scaled fields (c, C, e, E, L) as decoded. Incomplete metadata is labelled, never
guessed.
"""

import math
import struct
from pathlib import Path

import numpy as np
import pytest

from analysis_fixtures import LogWriter
from spearhead import dataflash

REAL = Path(__file__).parent / "fixtures" / "sitl_dataflash_excerpt.BIN"     # real ArduPlane 4.7.3 SITL records
PREFIX = {"": 1., "d": 1e-1, "c": 1e-2, "m": 1e-3, "µ": 1e-6, "n": 1e-9}


def pymavlink_fields(path):
    """{(message, field): (format char, pymavlink unit, [values])} straight from pymavlink."""
    DFReader = pytest.importorskip("pymavlink.DFReader")
    reader = DFReader.DFReader_binary(str(path), zero_time_base=False)
    out = {}
    while (m := reader.recv_msg()) is not None:
        fmt = m.fmt
        if fmt.name in ("FMT", "FMTU", "UNIT", "MULT"):
            continue
        for i, column in enumerate(fmt.columns):
            if fmt.format[i] in "nNZa":
                continue
            key = (fmt.name, column)
            entry = out.setdefault(key, [fmt.format[i], fmt.get_unit(column) if fmt.units else None, []])
            entry[1] = fmt.get_unit(column) if fmt.units else entry[1]
            entry[2].append(getattr(m, column))
    return out


def ours(path):
    log = dataflash.scan_log(path)
    log["path"] = str(path)
    reader = dataflash.DataFlashLog(path, log)
    out = {}
    for kind, spec in log["types"].items():
        if spec["name"] in ("FMT", "FMTU", "UNIT", "MULT"):
            continue
        units = dataflash.field_units(log, kind)
        values = reader.decode(kind)
        for column, info in units.items():
            out[(spec["name"], column)] = (info, values[column])
    reader.close()
    return log, out


def base_factor(pymavlink_unit, base):
    """The factor pymavlink's unit implies relative to the base unit (independent of our MULT table)."""
    if pymavlink_unit == base:
        return 1.
    if pymavlink_unit.endswith(base) and pymavlink_unit[:-len(base)] in PREFIX:
        return PREFIX[pymavlink_unit[:-len(base)]]
    number, _, rest = pymavlink_unit.partition(" ")
    assert rest == base, (pymavlink_unit, base)
    return float(number)


@pytest.mark.skipif(not REAL.exists(), reason="real excerpt missing")
def test_real_records_match_pymavlink_values_and_units():
    reference = pymavlink_fields(REAL)
    log, mine = ours(REAL)
    checked = 0
    for key, (info, stored) in mine.items():
        if key not in reference or key[1] == "TimeUS":
            continue
        char, unit, values = reference[key]
        assert np.array_equal(stored, np.asarray(values, dtype=stored.dtype)), key             # same stored values
        if info["unit_status"] in ("ok", "dimensionless"):
            assert info["pymavlink_unit"] == (unit or ""), key                                    # same effective unit
            factor = base_factor(info["pymavlink_unit"], info["unit_raw"]) if info["unit_raw"] else (info["scale"] or 1.)
            assert (info["scale"] or 1.) == pytest.approx(factor, rel=1e-12), key
            base = dataflash.to_base(stored, info["scale"])
            assert np.allclose(base, stored * factor, rtol=1e-12, atol=0), key                   # one conversion
        checked += 1
    assert checked > 150


@pytest.mark.skipif(not REAL.exists(), reason="real excerpt missing")
@pytest.mark.parametrize("message,field,stored_unit,base_unit,scale", [
    ("MAG", "MagX", "mGauss", "Gauss", 1e-3),
    ("BARO", "SMS", "ms", "s", 1e-3),
    ("CTUN", "GU", "cm/s", "m/s", 1e-2),
    ("RATE", "A", "cm/s/s", "m/s/s", 1e-2),
    ("RATE", "ADes", "cm/s/s", "m/s/s", 1e-2),
    ("GPS", "GMS", "ms", "s", 1e-3),
    ("XKF1", "Roll", "deg", "deg", None),          # 'c': already scaled by the format, no second scaling
    ("ATT", "Roll", "deg", "deg", None),
    ("IMU", "GyrX", "rad/s", "rad/s", None),
])
def test_reviewer_fields_on_real_records(message, field, stored_unit, base_unit, scale):
    log, mine = ours(REAL)
    info, stored = mine[(message, field)]
    assert info["pymavlink_unit"] == stored_unit and info["unit_raw"] == base_unit and info["scale"] == scale
    assert info["unit_status"] == "ok"
    if scale == 1e-3:
        assert np.array_equal(dataflash.to_base(stored, scale), stored / 1000.)
    groups = {g["message"]: g for g in dataflash.field_catalog({**log, "path": str(REAL)})}
    shown = next(f for f in groups[message]["fields"] if f["name"] == field)
    assert shown["unit"] == dataflash.DISPLAY_UNITS.get(base_unit, base_unit)


def test_examples_from_the_review_convert_exactly():
    assert dataflash.to_base(np.array([247.]), 1e-3)[0] == .247              # 247 mGauss
    assert dataflash.to_base(np.array([59209.]), 1e-3)[0] == 59.209          # 59209 ms
    assert dataflash.to_base(np.array([-123.]), 1e-2)[0] == -1.23            # cm/s
    assert dataflash.to_base(np.array([2.]), 3.6)[0] == 7.2                  # ArduPilot '!' multiplier
    assert dataflash.to_base(np.array([5.]), None)[0] == 5.
    assert dataflash.mult_value(struct.unpack("<f", struct.pack("<f", 1e-3))[0]) == 1e-3


def synthetic(tmp_path):
    log = LogWriter()
    log.define(150, "MAGX", "QhI", "TimeUS,MagX,SMS", "sGs", "FCC")
    log.define(151, "CTN", "Qicf", "TimeUS,GU,Roll,A", "snd" + "o", "FBBB")
    log.define(152, "BAD", "Qch", "TimeUS,Roll,Raw", "sd?", "FC?")        # 'c' with 1e-3: contradicts the format
    log.define(153, "NOFM", "Qf", "TimeUS,V")                                # no FMTU at all
    log.define(154, "UNSP", "Qff", "TimeUS,R,Q", "sk-", "F??")              # ArduPilot '?' multipliers
    for k in range(5):
        log.write("MAGX", k, 247 + k, 59209 + k)
        log.write("CTN", k * 10, -123 + k, 4.5 + k, 981.)
        log.write("BAD", k, 12.34, 7)
        log.write("NOFM", k, 1.5)
        log.write("UNSP", k, 3.25, 0.5)
    return log.save(tmp_path / "s.BIN")


def test_synthetic_formats_multipliers_and_missing_metadata(tmp_path):
    path = synthetic(tmp_path)
    log, mine = ours(path)
    info, stored = mine[("MAGX", "MagX")]
    assert (info["pymavlink_unit"], info["unit_raw"], info["scale"], stored[0]) == ("mGauss", "Gauss", 1e-3, 247.)
    info, stored = mine[("MAGX", "SMS")]
    assert (info["pymavlink_unit"], info["unit_raw"]) == ("ms", "s") and dataflash.to_base(stored, info["scale"])[0] == 59.209
    info, stored = mine[("CTN", "GU")]
    assert (info["pymavlink_unit"], info["unit_raw"], info["scale"]) == ("cm/s", "m/s", 1e-2)
    info, stored = mine[("CTN", "Roll")]                   # implicit format scaling only, mult B is the format's own
    assert (info["unit_raw"], info["scale"], stored[0]) == ("deg", None, 4.5)
    info, stored = mine[("CTN", "A")]                      # an already-float value with a multiplier
    assert (info["pymavlink_unit"], info["scale"]) == ("cm/s/s", 1e-2) and dataflash.to_base(stored, 1e-2)[0] == 9.81
    assert mine[("BAD", "Roll")][0]["unit_status"] == "multiplier contradicts format"
    assert mine[("BAD", "Raw")][0]["unit_status"] == "unknown unit"
    assert mine[("NOFM", "V")][0]["unit_status"] == "no FMTU"
    assert mine[("UNSP", "R")][0]["unit_status"] == "multiplier unspecified"
    catalog = {g["group"]: {f["name"]: f for f in g["fields"]} for g in dataflash.field_catalog({**log, "path": str(path)})}
    assert catalog["BAD"]["Roll"]["overlay"] is None and catalog["NOFM"]["V"]["overlay"] is None
    assert catalog["NOFM"]["V"]["unit"] == "" and catalog["UNSP"]["R"]["unit"] == "°/s"
    assert catalog["UNSP"]["R"]["overlay"] == "unspecified" and catalog["MAGX"]["MagX"]["overlay"] == "confirmed"
    reference = pymavlink_fields(path)
    for key in (("MAGX", "MagX"), ("MAGX", "SMS"), ("CTN", "GU"), ("CTN", "Roll")):
        assert mine[key][0]["pymavlink_unit"] == reference[key][1]
        assert np.array_equal(mine[key][1], np.asarray(reference[key][2], dtype=float))


def test_analysis_series_and_csv_use_base_units_and_keep_the_stored_value(tmp_path):
    from analysis_fixtures import write_recording
    from spearhead import recording_analysis as ra
    directory, _ = write_recording(tmp_path / "run")
    path = synthetic(tmp_path)
    (directory / "logs" / "00000001.BIN").write_bytes(path.read_bytes())
    ra.build_stage(directory, "dataflash")
    run = ra.RunAnalysis(directory)
    s = run.series("MAGX.MagX")
    assert s["unit"] == "Gauss" and s["stored_unit"] == "mGauss" and s["y"][0] == .247 and s["stored"][0] == 247.
    stats = run.stats(["MAGX.SMS"], -10, 10)["MAGX.SMS"]
    assert stats["unit"] == "s" and stats["max"] == pytest.approx(59.213) and math.isclose(stats["min"], 59.209)
    lines = list(run.csv_lines(["MAGX.SMS"], -10, 10))
    row = lines[1].rstrip("\n").split(",")
    assert row[5:10] == ["59.209", "s", "59209", "ms", "×0.001 (ms → s)"]


@pytest.mark.parametrize("extra", [1, 2, 3, 25])
def test_an_incomplete_final_record_is_reported_with_its_size_and_never_used(tmp_path, extra):
    """A log cut inside a record (also inside its 3-byte header) is reported as truncated with the
    partial record described; the complete records are indexed unchanged and the file untouched."""
    from spearhead import dataflash
    source = (Path(__file__).parent / "fixtures" / "sitl_dataflash_excerpt.BIN").read_bytes()
    whole = dataflash.scan_log(Path(__file__).parent / "fixtures" / "sitl_dataflash_excerpt.BIN")
    assert not whole["truncated"] and whole["tail"] is None
    # The first record after the FMT preamble, cut after `extra` bytes.
    kind, spec = next((k, v) for k, v in whole["types"].items() if v["name"] == "ATT")
    start = int(spec["offsets"][0])
    path = tmp_path / "cut.BIN"
    path.write_bytes(source + source[start:start + extra])
    scanned = dataflash.scan_log(path)
    assert scanned["records"] == whole["records"] and scanned["skipped_bytes"] == 0 and scanned["truncated"]
    expected = {"type": "ATT", "bytes": extra, "length": spec["length"]} if extra >= 3 else {"type": None, "bytes": extra, "length": None}
    assert scanned["tail"] == expected
    assert path.read_bytes() == source + source[start:start + extra]          # never repaired or padded


def test_the_catalog_reports_the_incomplete_record_to_the_page(tmp_path):
    from analysis_fixtures import write_recording
    from spearhead import recording_analysis as ra
    directory, _ = write_recording(tmp_path / "run")
    log = directory / "logs" / "00000001.BIN"
    data = log.read_bytes()
    last = data.rfind(b"\xa3\x95")
    log.write_bytes(data + data[last:last + 10])  # the first 10 bytes of a record, nothing more
    ra.build_stage(directory, "dataflash")
    entry = ra.RunAnalysis(directory).catalog()["logs"][0]
    assert entry["truncated"] and entry["tail"]["bytes"] == 10 and entry["bytes"] == len(data) + 10
