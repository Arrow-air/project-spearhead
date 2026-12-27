"""Bounded, lazy access to ArduPilot DataFlash (.BIN) logs.

The Flight Deck's analysis reads a SITL run's own firmware log without decoding it eagerly:

1. ``scan_log`` walks the record headers once (in a worker process) and returns, per message
   type, the byte offset of every record plus the FMT, FMTU, UNIT and MULT tables. Offsets are
   ``uint32`` arrays (4 bytes per message), so a 600 s log costs a few MB, not a list of dicts.
2. ``DataFlashLog`` memory-maps the file and decodes one message type at a time with numpy from
   those offsets: a structured view over the selected records, never the whole log.

Values follow pymavlink's DFReader (the format scaling of ``c``/``C``/``e``/``E``/``L``); FMTU
multipliers are reported, not applied, because pymavlink does not apply them either (for
example ``L`` latitudes are already scaled). Units come from the log's own FMTU/UNIT tables.
Strings, arrays and geodetic position fields are not offered. ``tests/test_dataflash.py``
compares decoded values with pymavlink record by record.
"""

from __future__ import annotations

import mmap
import re
from pathlib import Path

import numpy as np

HEADER = b"\xa3\x95"
FMT_TYPE, FMT_LENGTH = 128, 89
# Format character -> (numpy dtype, scale) for numeric fields (pymavlink FORMAT_TO_STRUCT).
NUMERIC = {"b": ("i1", None), "B": ("u1", None), "M": ("u1", None), "h": ("<i2", None), "H": ("<u2", None),
           "i": ("<i4", None), "I": ("<u4", None), "q": ("<i8", None), "Q": ("<u8", None),
           "f": ("<f4", None), "d": ("<f8", None), "g": ("<f2", None),
           "c": ("<i2", .01), "C": ("<u2", .01), "e": ("<i4", .01), "E": ("<u4", .01), "L": ("<i4", 1e-7)}
SIZES = {"n": 4, "N": 16, "Z": 64, "a": 64}
INTEGER = set("bBMhHiIqQ")
# Geodetic and identity fields are not offered (a SITL location is synthetic, but the rule is general).
PRIVATE_FIELD = re.compile(r"^(Lat|Lng|Lon|OLat|OLng|TLat|TLng|lat|lon|Lat\d|Lng\d)$")
PRIVATE_UNITS = {"D", "U"}           # deglatitude, deglongitude
CIRCULAR_UNITS = {"h"}               # degheading: wraps at 360
STATE_NAME = re.compile(r"(Mode|ModeNum|Rsn|Flags|Flag|Status|State|Stat|SS|Inst|Id|ID|Type|Mask|Health|Fix)$")
MAX_RESYNC_BYTES = 1 << 20          # give up on a log that is mostly not DataFlash
# Display spelling of the log's own unit labels (the label itself is kept as unit_raw).
DISPLAY_UNITS = {"deg": "°", "degheading": "°", "deg/s": "°/s", "deg/s/s": "°/s²", "us": "µs", "m/s/s": "m/s²",
                 "rad/s/s": "rad/s²", "degC": "°C", "percent": "%", "Pa": "Pa", "gauss": "G"}


def _text(raw):
    return bytes(raw).split(b"\0", 1)[0].decode("ascii", "replace").strip()


def scan_log(path):
    """Record offsets and format tables of one .BIN file (pure Python; run it off the event loop).

    Returns ``{"types": {type_id: {"name", "format", "columns", "length", "offsets": np.uint32 array}},
    "units": {id: label}, "mults": {id: value}, "fmtu": {type_id: (units, mults)},
    "bytes": n, "records": n, "skipped_bytes": n, "truncated": bool}``. Unknown or corrupt bytes are
    skipped (counted) until the next valid header; a record cut off by the end of the file is
    reported as ``truncated`` and not indexed.
    """
    path = Path(path)
    size = path.stat().st_size
    types, offsets = {FMT_TYPE: {"name": "FMT", "format": "BBnNZ", "columns": "Type,Length,Name,Format,Columns",
                                 "length": FMT_LENGTH}}, {}
    skipped, truncated, records = 0, False, 0
    if size == 0:
        return {"types": {}, "units": {}, "mults": {}, "fmtu": {}, "bytes": 0, "records": 0,
                "skipped_bytes": 0, "truncated": False}
    with open(path, "rb") as handle, mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ) as data:
        pos = 0
        lengths = {FMT_TYPE: FMT_LENGTH}
        while pos + 3 <= size:
            if data[pos] != 0xA3 or data[pos+1] != 0x95:
                found = data.find(HEADER, pos+1)
                if found < 0:
                    skipped += size - pos
                    break
                skipped += found - pos
                pos = found
                if skipped > MAX_RESYNC_BYTES and records == 0:
                    raise ValueError("not a DataFlash log")
                continue
            kind = data[pos+2]
            length = lengths.get(kind)
            if length is None or length < 3:
                found = data.find(HEADER, pos+1)
                skipped += (size if found < 0 else found) - pos
                if found < 0:
                    break
                pos = found
                continue
            if pos + length > size:
                truncated = True
                break
            if kind == FMT_TYPE:
                body = data[pos+3:pos+length]
                new_type, new_length = body[0], body[1]
                if new_type not in types or types[new_type]["length"] != new_length:
                    types[new_type] = {"name": _text(body[2:6]), "format": _text(body[6:22]),
                                       "columns": _text(body[22:86]), "length": new_length}
                    lengths[new_type] = new_length
            offsets.setdefault(kind, []).append(pos)
            records += 1
            pos += length
    if records == 0:
        raise ValueError("not a DataFlash log")
    result = {}
    for kind, spec in types.items():
        if kind in offsets:
            result[kind] = {**spec, "offsets": np.asarray(offsets[kind], dtype=np.uint32 if size < 2**32 else np.uint64)}
    log = {"types": result, "units": {}, "mults": {}, "fmtu": {}, "bytes": size, "records": records,
           "skipped_bytes": skipped, "truncated": truncated}
    reader = DataFlashLog(path, log)
    for name, target in (("UNIT", "units"), ("MULT", "mults"), ("FMTU", "fmtu")):
        kind = reader.type_id(name)
        if kind is None:
            continue
        rows = reader.raw_records(kind)
        for row in rows:
            if name == "UNIT":
                log["units"][chr(row["Id"])] = row["Label"]
            elif name == "MULT":
                log["mults"][chr(row["Id"])] = float(row["Mult"])
            else:
                log["fmtu"][int(row["FmtType"])] = (row["UnitIds"], row["MultIds"])
    reader.close()
    return log


class DataFlashLog:
    """Numpy decoding of selected message types from a scanned log (memory-mapped, read-only)."""

    def __init__(self, path, index):
        self.path, self.index = Path(path), index
        self._file = self._map = self._bytes = None

    def _buffer(self):
        if self._bytes is None:
            self._file = open(self.path, "rb")
            self._map = mmap.mmap(self._file.fileno(), 0, access=mmap.ACCESS_READ)
            self._bytes = np.frombuffer(self._map, dtype=np.uint8)
        return self._bytes

    def close(self):
        self._bytes = None
        if self._map is not None:
            try:
                self._map.close()
            except BufferError:
                pass  # a decoded view is still alive; the map closes with it
            self._file.close()
        self._map = self._file = None

    def type_id(self, name):
        return next((k for k, spec in self.index["types"].items() if spec["name"] == name), None)

    def _dtype(self, spec):
        fields, columns = [], spec["columns"].split(",")
        for char, column in zip(spec["format"], columns):
            if char in NUMERIC:
                fields.append((column, NUMERIC[char][0]))
            elif char in SIZES:
                fields.append((column, f"S{SIZES[char]}"))
            else:
                raise ValueError(f"unknown DataFlash format character {char!r}")
        return np.dtype([("_head", "S3")] + fields)

    def _records(self, kind):
        spec = self.index["types"][kind]
        dtype = self._dtype(spec)
        if dtype.itemsize != spec["length"]:
            raise ValueError(f"{spec['name']}: format {spec['format']} does not match length {spec['length']}")
        offsets = spec["offsets"].astype(np.int64)
        rows = self._buffer()[offsets[:, None] + np.arange(spec["length"])]
        return rows.view(dtype).reshape(-1), spec

    def raw_records(self, kind):
        """Small tables (UNIT, MULT, FMTU) as dicts of Python values."""
        records, spec = self._records(kind)
        out = []
        for record in records:
            row = {}
            for char, column in zip(spec["format"], spec["columns"].split(",")):
                value = record[column]
                row[column] = _text(value) if char in SIZES else value.item()
            out.append(row)
        return out

    def decode(self, kind):
        """``{"TimeUS": int64 array, field: float64 array, ...}`` for one message type (scaled as pymavlink)."""
        records, spec = self._records(kind)
        out = {}
        for char, column in zip(spec["format"], spec["columns"].split(",")):
            if char not in NUMERIC:
                continue
            values = records[column]
            if column == "TimeUS":
                out[column] = values.astype(np.int64)
                continue
            scale = NUMERIC[char][1]
            values = values.astype(np.float64)
            # Divide by 1/scale exactly as pymavlink does (more accurate than multiplying by 0.01 or 1e-7).
            out[column] = values / (1/scale) if scale else values
        return out


def field_catalog(log):
    """Numeric, non-private fields grouped by message and instance, with units and kinds.

    Returns ``[{"group": "IMU[0]", "type": id, "message": "IMU", "instance_field": "I" or None,
    "instance": 0 or None, "fields": [{"name", "unit", "mult", "kind"}], "count": n}]``. The
    instance comes from the field FMTU marks with '#'. Kinds: "value", "circular" (unit
    degheading) or "state" (integer, dimensionless, a mode/flag/status-like name).
    """
    groups = []
    reader = None
    for kind, spec in sorted(log["types"].items(), key=lambda item: item[1]["name"]):
        if spec["name"] in ("FMT", "FMTU", "UNIT", "MULT", "PARM", "MSG", "FILE", "VER", "UNIT", "MULT"):
            continue
        columns = spec["columns"].split(",")
        if "TimeUS" not in columns:
            continue
        unit_ids, mult_ids = log["fmtu"].get(kind, ("", ""))
        instance_field = None
        for i, column in enumerate(columns):
            if i < len(unit_ids) and unit_ids[i] == "#":
                instance_field = column
        fields = []
        for i, (char, column) in enumerate(zip(spec["format"], columns)):
            if char not in NUMERIC or column in ("TimeUS", instance_field):
                continue
            uid = unit_ids[i] if i < len(unit_ids) else "?"
            mid = mult_ids[i] if i < len(mult_ids) else "?"
            if uid in PRIVATE_UNITS or PRIVATE_FIELD.match(column):
                continue
            unit = log["units"].get(uid, "")
            mult = log["mults"].get(mid)
            dimensionless = uid in ("-", "?", "") or unit in ("", "-")
            kind_name = ("circular" if uid in CIRCULAR_UNITS else
                         "state" if char in INTEGER and dimensionless and STATE_NAME.search(column) else "value")
            unit = "" if unit == "-" else unit
            fields.append({"name": column, "unit": DISPLAY_UNITS.get(unit, unit), "unit_raw": unit,
                           "mult": None if mult in (None, 0., 1.) else mult, "kind": kind_name})
        if not fields:
            continue
        if instance_field is None:
            groups.append({"group": spec["name"], "type": kind, "message": spec["name"], "instance_field": None,
                           "instance": None, "fields": fields, "count": int(len(spec["offsets"]))})
            continue
        reader = reader or DataFlashLog(log["path"], log)
        instances = reader.decode(kind)[instance_field]
        for value in np.unique(instances):
            groups.append({"group": f"{spec['name']}[{int(value)}]", "type": kind, "message": spec["name"],
                           "instance_field": instance_field, "instance": int(value), "fields": fields,
                           "count": int(np.count_nonzero(instances == value))})
    if reader is not None:
        reader.close()
    return groups
