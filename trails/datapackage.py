# datapackage.py
from __future__ import annotations

from pathlib import PurePosixPath
from typing import Any, Dict, Iterable, Iterator, List, Mapping, Sequence, Tuple
import json

import numpy as np
import sparse

from .utils import (
    _parse_float_or_none,
    _parse_intish_or_none as _parse_intish_or_none_utils,
)
from .temporal_distributions import TemporalExchange, resolve_temporal_offset_bounds

import logging

import os
from pathlib import Path
import pandas as pd

logger = logging.getLogger(__name__)


from pathlib import Path
import os


def _resource_abspath(package: Any, res: Any) -> Path:
    """resource abspath.

    :param package: Value for `package`.
    :type package: Any
    :param res: Value for `res`.
    :type res: Any
    :returns: Return value.
    :rtype: Path
    :raises FileNotFoundError: If an error occurs.
    :raises ValueError: If an error occurs."""
    # 1) Best: frictionless-resolved source (often absolute or correctly rooted)
    src = getattr(res, "source", None)
    if src:
        try:
            p = Path(str(src))
            if p.exists():
                return p.resolve()
        except Exception:
            pass

    # 2) Next: package.basepath is the canonical base for relative resource paths
    base = getattr(package, "basepath", None)
    if base:
        try:
            basep = Path(str(base))
            # basepath is usually a directory; sometimes a file path
            if basep.is_file():
                basep = basep.parent
            desc = res.descriptor or {}
            rel = desc.get("path")
            if not rel:
                raise ValueError("Resource has no descriptor['path']")
            p = basep / rel
            if p.exists():
                return p.resolve()
        except Exception:
            pass

    # 3) Last resort: package.path (path to datapackage.json) if present
    pkg_path = getattr(package, "path", None)
    if pkg_path:
        pkgp = Path(str(pkg_path))
        basep = pkgp.parent if pkgp.is_file() else pkgp
        desc = res.descriptor or {}
        rel = desc.get("path")
        if not rel:
            raise ValueError("Resource has no descriptor['path']")
        p = basep / rel
        return p.resolve()

    # 4) Fail loudly with useful diagnostics
    desc = res.descriptor or {}
    raise FileNotFoundError(
        f"Could not resolve resource path. "
        f"descriptor.path={desc.get('path')!r}, resource.source={getattr(res, 'source', None)!r}, "
        f"package.basepath={getattr(package, 'basepath', None)!r}, package.path={getattr(package, 'path', None)!r}"
    )


import numpy as np
import pandas as pd

# Columns we expect in any matrix file (A)
BASE_COLS_A = [
    "index of activity",
    "index of product",
    "value",
    "uncertainty type",
    "loc",
    "scale",
    "shape",
    "minimum",
    "maximum",
    "negative",
    "flip",
]

# Optional temporal columns (may or may not be present; may include temporal_amount_source)
TEMPORAL_COLS = [
    "temporal_distribution",
    "temporal_loc",
    "temporal_scale",
    "temporal_min",
    "temporal_max",
    "temporal_amount_source",
    "temporal_offsets",
    "temporal_weights",
    "construction_timing",
]

# For B you likely have "index of biosphere flow" instead of "index of product"
BASE_COLS_B = [
    "index of activity",
    "index of biosphere flow",
    "value",
    "uncertainty type",
    "loc",
    "scale",
    "shape",
    "minimum",
    "maximum",
    "negative",
    "flip",
]


def _to_numeric_with_whitespace_fallback(values: pd.Series) -> pd.Series:
    """Parse numbers directly, retrying failures with Unicode whitespace stripped."""
    result = pd.to_numeric(values, errors="coerce")
    if result.hasnans:
        retry = result.isna() & values.notna()
        if retry.any():
            result.loc[retry] = pd.to_numeric(
                values.loc[retry].str.strip(), errors="coerce"
            )
    return result


def _read_matrix_csv_fast(
    csv_path: Any, kind: Any = "A", *, inventory_only: bool = False
) -> Any:
    """read matrix csv fast.

    :param csv_path: Value for `csv_path`.
    :type csv_path: Any
    :param kind: Value for `kind`.
    :type kind: Any
    :param inventory_only: Read matrix values and timing, omitting unused
        uncertainty columns and flags (used for biosphere inventory loading).
    :type inventory_only: bool
    :returns: Return value.
    :rtype: Any
    :raises ValueError: If an error occurs."""
    if kind == "A":
        base = BASE_COLS_A
    elif kind == "B":
        base = BASE_COLS_B
    else:
        raise ValueError(f"Unknown kind={kind}")

    # Read header first to see what we have
    header = pd.read_csv(csv_path, sep=";", nrows=0)
    cols_present = list(header.columns)

    # Build the list of columns to read: required base + any temporal columns that exist
    cols_to_read = [c for c in base if c in cols_present]
    if len(cols_to_read) != len(base):
        missing = [c for c in base if c not in cols_present]
        raise ValueError(f"Missing required columns in {csv_path}: {missing}")

    if inventory_only:
        # LCI loading consumes no uncertainty parameters or flags from B.
        # Keep the required-header validation and the existing value parsing.
        cols_to_read = [
            c for c in cols_to_read if c.startswith("index of ") or c == "value"
        ]
    cols_to_read += [c for c in TEMPORAL_COLS if c in cols_present]

    # Read selected columns, but as strings (object) so we can control casting
    df = pd.read_csv(
        csv_path,
        sep=";",
        usecols=cols_to_read,
        dtype=str,
        keep_default_na=False,  # keep blanks as "" so we can decide how to treat them
        na_filter=False,
        engine="c",
    )

    # Numeric conversion below already accepts surrounding whitespace. Only
    # text fields need a separate strip; avoid Python string calls per number.
    for c in ("temporal_amount_source", "temporal_offsets", "temporal_weights"):
        if c in df.columns:
            df[c] = df[c].str.strip()

    # ---- Cast index columns (must be integer-like) ----
    index_cols = ["index of activity"]
    if kind == "A":
        index_cols.append("index of product")
    else:
        index_cols.append("index of biosphere flow")

    for col in index_cols:
        # Blank indices are not allowed; treat "" as NaN then fail with a useful error
        s = df[col].replace("", np.nan)
        arr = _to_numeric_with_whitespace_fallback(s).to_numpy(dtype=np.float64)

        if np.isnan(arr).any():
            bad_rows = np.where(np.isnan(arr))[0][:10]
            examples = df.loc[bad_rows, col].tolist()
            raise ValueError(
                f"Invalid/missing integer in '{col}' in {csv_path}. "
                f"Row examples (raw): {examples}"
            )

        rounded = np.rint(arr)
        if not np.allclose(arr, rounded, atol=0.0, rtol=0.0):
            bad = arr[arr != rounded][:10]
            raise ValueError(
                f"Non-integer values found in '{col}' in {csv_path}. Examples: {bad}"
            )

        df[col] = rounded.astype(np.int64)

    # ---- Cast numeric float columns (allow blanks) ----
    float_cols = [
        "value",
        "loc",
        "scale",
        "shape",
        "minimum",
        "maximum",
        "temporal_loc",
        "temporal_scale",
        "temporal_min",
        "temporal_max",
    ]
    for col in float_cols:
        if col not in df.columns:
            continue
        s = df[col]
        s = s.where(s != "", np.nan)
        df[col] = _to_numeric_with_whitespace_fallback(s).astype(np.float64)

    # ---- Cast int-like parameter columns where appropriate ----
    int_cols = ["uncertainty type"]
    # temporal_distribution might be int-coded; if you use strings, remove this
    if "temporal_distribution" in df.columns:
        int_cols.append("temporal_distribution")

    for col in int_cols:
        if col not in df.columns:
            continue

        s = df[col]
        s = s.where(s != "", 0)

        x = _to_numeric_with_whitespace_fallback(s)
        if x.isna().any():
            # keep your current permissive behavior
            x = x.fillna(0)

        df[col] = x.astype(np.int64)

    # ---- Cast flag columns (allow blanks -> 0) ----
    for col in ("negative", "flip"):
        if col not in df.columns:
            continue

        s = df[col]
        s = s.where(s != "", 0)

        x = _to_numeric_with_whitespace_fallback(s).fillna(0).astype(np.int64)
        df[col] = x

    return df


def _parse_intish_or_none(value: object) -> int | None:
    """parse intish or none.

    :param value: Value for `value`.
    :type value: object
    :returns: Return value.
    :rtype: int | None"""
    return _parse_intish_or_none_utils(value)


# ----------------------------------------------------------------------
# Internal helpers
# ----------------------------------------------------------------------
def _iter_inventory_resources(package: Any, filename: str) -> Iterator[tuple[str, Any]]:
    """iter inventory resources.

    :param package: Value for `package`.
    :type package: Any
    :param filename: Value for `filename`.
    :type filename: str
    :yields: Yielded values.
    :rtype: Iterator[tuple[str, Any]]"""
    for res in package.resources:
        desc = res.descriptor or {}
        path_str = desc.get("path")
        if not path_str:
            continue

        path = PurePosixPath(path_str)
        parts = path.parts

        if (
            len(parts) >= 5
            and parts[0] == "inventories"
            and parts[-1].lower() == filename.lower()
        ):
            year_label = parts[3]  # inventories/<model>/<pathway>/<year>/...
            yield year_label, res


def _parse_temporal_exchange_row(
    row: Mapping[str, Any],
) -> TemporalExchange | None:
    """parse temporal exchange row.

    :param row: Value for `row`.
    :type row: Mapping[str, Any]
    :returns: Return value.
    :rtype: TemporalExchange | None"""
    construction_timing = _parse_construction_timing(row.get("construction_timing"))
    dist_code = _parse_intish_or_none(row.get("temporal_distribution"))
    if dist_code is None:
        return _undistributed_construction(construction_timing)

    loc = _parse_float_or_none(row.get("temporal_loc"))
    scale = _parse_float_or_none(row.get("temporal_scale"))
    off_min, off_max = resolve_temporal_offset_bounds(
        distribution=int(dist_code),
        loc=loc,
        offset_min=_parse_intish_or_none(row.get("temporal_min")),
        offset_max=_parse_intish_or_none(row.get("temporal_max")),
    )
    offsets = _parse_json_number_list(row.get("temporal_offsets"), integer=True)
    weights = _parse_json_number_list(row.get("temporal_weights"), integer=False)

    amount_source = _parse_amount_source(row.get("temporal_amount_source"))

    return TemporalExchange(
        distribution=dist_code,
        loc=loc,
        scale=scale,
        offset_min=int(off_min),
        offset_max=int(off_max),
        amount_source=amount_source,
        offsets=offsets,
        weights=weights,
        construction_timing=construction_timing,
    )


def _parse_construction_timing(value: object) -> str:
    """Read an optional marker that applies only to construction routing."""
    if value is None or pd.isna(value):
        return ""
    role = str(value).strip()
    if role not in {"", "dated", "pass_through", "zero_fleet"}:
        raise ValueError(f"Unknown construction_timing: {role!r}")
    return role


def _undistributed_construction(role: str) -> TemporalExchange | None:
    if role == "dated":
        raise ValueError("A dated construction exchange needs a time distribution.")
    if role in {"pass_through", "zero_fleet"}:
        # Keep the role even when the row has no temporal distribution.
        return TemporalExchange(1, 0.0, None, 0, 0, construction_timing=role)
    return None


def _parse_json_number_list(
    value: object,
    *,
    integer: bool,
) -> list[int] | list[float] | None:
    """Parse a JSON list of numbers from a CSV cell."""
    if value is None:
        return None
    if isinstance(value, str):
        s = value.strip()
        if s == "":
            return None
        try:
            parsed = json.loads(s)
        except json.JSONDecodeError:
            return None
    elif isinstance(value, (list, tuple, np.ndarray)):
        parsed = value
    else:
        return None

    if not isinstance(parsed, (list, tuple)):
        return None

    out: list[int] | list[float] = []
    for item in parsed:
        try:
            v = float(item)
        except (TypeError, ValueError):
            continue
        if not np.isfinite(v):
            continue
        if integer:
            out.append(int(round(v)))
        else:
            out.append(float(v))
    return out if out else None


def _build_sparse_matrix(
    coords: Sequence[Sequence[int]],
    data: Sequence[float],
    shape: tuple[int, ...],
    idx_dtype: np.dtype,
    val_dtype: np.dtype,
) -> sparse.COO:
    """build sparse matrix.

    :param coords: Value for `coords`.
    :type coords: Sequence[Sequence[int]]
    :param data: Value for `data`.
    :type data: Sequence[float]
    :param shape: Value for `shape`.
    :type shape: tuple[int, ...]
    :param idx_dtype: Value for `idx_dtype`.
    :type idx_dtype: np.dtype
    :param val_dtype: Value for `val_dtype`.
    :type val_dtype: np.dtype
    :returns: Return value.
    :rtype: sparse.COO"""
    if data:
        coords_arrays = [np.array(axis, dtype=idx_dtype) for axis in coords]
        return sparse.COO(
            coords=coords_arrays,
            data=np.array(data, dtype=val_dtype),
            shape=shape,
        )

    empty_coords = [np.array([], dtype=idx_dtype) for _ in coords]
    return sparse.COO(
        coords=empty_coords,
        data=np.array([], dtype=val_dtype),
        shape=shape,
    )


def _parse_a_exchange_row(
    row: Mapping[str, Any],
    scenario_label: str,
    t: int,
    temporal_exchanges: Dict[tuple[str, int, int], TemporalExchange],
    A_coords: Dict[str, List[int]],
    max_indices: Dict[str, int],
) -> None:
    """parse a exchange row.

    :param row: Value for `row`.
    :type row: Mapping[str, Any]
    :param scenario_label: Value for `scenario_label`.
    :type scenario_label: str
    :param t: Value for `t`.
    :type t: int
    :param temporal_exchanges: Value for `temporal_exchanges`.
    :type temporal_exchanges: Dict[tuple[str, int, int], TemporalExchange]
    :param A_coords: Value for `A_coords`.
    :type A_coords: Dict[str, List[int]]
    :param max_indices: Value for `max_indices`.
    :type max_indices: Dict[str, int]"""
    act_idx = int(row["index of activity"])
    prod_idx = int(row["index of product"])
    value = float(row["value"])

    flip_flag = _parse_intish_or_none(row.get("flip")) or 0
    if flip_flag == 1:
        value = -value

    A_coords["t"].append(t)
    A_coords["i"].append(act_idx)
    A_coords["j"].append(prod_idx)
    A_coords["data"].append(value)

    max_indices["max_activity_idx_for_A"] = max(
        max_indices["max_activity_idx_for_A"], act_idx
    )
    max_indices["max_product_idx"] = max(max_indices["max_product_idx"], prod_idx)

    tex = _parse_temporal_exchange_row(row)
    if tex is not None:
        temporal_exchanges[(scenario_label, act_idx, prod_idx)] = tex


def _parse_b_exchange_row(
    row: Mapping[str, Any],
    scenario_label: str,
    t: int,
    temporal_biosphere_exchanges: Dict[tuple[str, int, int], TemporalExchange],
    B_coords: Dict[str, List[int]],
    max_indices: Dict[str, int],
) -> None:
    """parse b exchange row.

    :param row: Value for `row`.
    :type row: Mapping[str, Any]
    :param scenario_label: Value for `scenario_label`.
    :type scenario_label: str
    :param t: Value for `t`.
    :type t: int
    :param temporal_biosphere_exchanges: Value for `temporal_biosphere_exchanges`.
    :type temporal_biosphere_exchanges: Dict[tuple[str, int, int], TemporalExchange]
    :param B_coords: Value for `B_coords`.
    :type B_coords: Dict[str, List[int]]
    :param max_indices: Value for `max_indices`.
    :type max_indices: Dict[str, int]"""
    act_idx = int(row["index of activity"])
    flow_idx = int(row["index of biosphere flow"])
    value = float(row["value"])

    B_coords["t"].append(t)
    B_coords["i"].append(act_idx)
    B_coords["j"].append(flow_idx)
    B_coords["data"].append(value)

    max_indices["max_activity_idx_for_B"] = max(
        max_indices["max_activity_idx_for_B"], act_idx
    )
    max_indices["max_flow_idx"] = max(max_indices["max_flow_idx"], flow_idx)

    tex = _parse_temporal_exchange_row(row)
    if tex is not None:
        temporal_biosphere_exchanges[(scenario_label, act_idx, flow_idx)] = tex


def _label_to_year(label: str) -> int:
    """label to year.

    :param label: Value for `label`.
    :type label: str
    :returns: Return value.
    :rtype: int"""
    tail = str(label).split("/")[-1]
    return int(tail)


def _years_and_sorted_indices(
    scenario_labels: Sequence[str],
) -> tuple[np.ndarray, np.ndarray]:
    """years and sorted indices.

    :param scenario_labels: Value for `scenario_labels`.
    :type scenario_labels: Sequence[str]
    :returns: Return value.
    :rtype: tuple[np.ndarray, np.ndarray]"""
    years = np.array([_label_to_year(lbl) for lbl in scenario_labels], dtype=int)
    order = np.argsort(years)
    return years[order], order


# ----------------------------------------------------------------------
# Public loading functions
# ----------------------------------------------------------------------
def load_matrices_from_package(
    package: Any,
    value_dtype: np.dtype = np.float32,
    index_dtype: np.dtype = np.int32,
    debug: bool = False,
) -> tuple[
    sparse.COO,
    sparse.COO,
    list[str],
    dict[str, int],
    dict[tuple[str, int, int], TemporalExchange],
    dict[tuple[str, int, int], TemporalExchange],
]:
    """Load matrices from package.

    :param package: Value for `package`.
    :type package: Any
    :param value_dtype: Value for `value_dtype`.
    :type value_dtype: np.dtype
    :param index_dtype: Value for `index_dtype`.
    :type index_dtype: np.dtype
    :param debug: Value for `debug`.
    :type debug: bool
    :returns: Return value.
    :rtype: tuple[sparse.COO, sparse.COO, list[str], dict[str, int], dict[tuple[str, int, int], TemporalExchange], dict[tuple[str, int, int], TemporalExchange]]
    """
    scenario_labels: list[str] = []
    scenario_index: dict[str, int] = {}

    def get_scenario_idx(label: str) -> int:
        """Get scenario idx.

        :param label: Value for `label`.
        :type label: str
        :returns: Return value.
        :rtype: int"""
        idx = scenario_index.get(label)
        if idx is None:
            idx = len(scenario_labels)
            scenario_index[label] = idx
            scenario_labels.append(label)
        return idx

    temporal_exchanges: dict[tuple[str, int, int], TemporalExchange] = {}
    temporal_biosphere_exchanges: dict[tuple[str, int, int], TemporalExchange] = {}

    # Store blocks instead of Python lists of scalars
    A_t_blocks: list[np.ndarray] = []
    A_i_blocks: list[np.ndarray] = []
    A_j_blocks: list[np.ndarray] = []
    A_v_blocks: list[np.ndarray] = []

    B_t_blocks: list[np.ndarray] = []
    B_i_blocks: list[np.ndarray] = []
    B_j_blocks: list[np.ndarray] = []
    B_v_blocks: list[np.ndarray] = []

    max_activity_A = -1
    max_product = -1
    max_activity_B = -1
    max_flow = -1

    # Many exchanges repeat the same explicit timing. Cache parsed tuples only
    # for this load, and return fresh lists so exchanges remain independently mutable.
    pulse_cache: dict[tuple[str, bool], tuple | None] = {}

    def _parse_pulses(value: Any, *, integer: bool) -> list | None:
        if not isinstance(value, str):
            return _parse_json_number_list(value, integer=integer)
        key = (value, integer)
        if key not in pulse_cache:
            parsed = _parse_json_number_list(value, integer=integer)
            # Bound memory for packages containing many unique distributions.
            if len(pulse_cache) >= 4096:
                pulse_cache.clear()
            pulse_cache[key] = None if parsed is None else tuple(parsed)
        result = pulse_cache[key]
        return None if result is None else list(result)

    # ---- Small helper: parse TD row fields without dict construction ----
    def _parse_td_fields(
        dist: Any,
        loc: Any,
        scale: Any,
        off_min: Any,
        off_max: Any,
        amount_source: Any,
        offsets: Any,
        weights: Any,
        construction_timing: str = "",
    ) -> TemporalExchange | None:
        """parse td fields.

        :param dist: Value for `dist`.
        :type dist: Any
        :param loc: Value for `loc`.
        :type loc: Any
        :param scale: Value for `scale`.
        :type scale: Any
        :param off_min: Value for `off_min`.
        :type off_min: Any
        :param off_max: Value for `off_max`.
        :type off_max: Any
        :param amount_source: Value for `amount_source`.
        :type amount_source: Any
        :param offsets: Value for `offsets`.
        :type offsets: Any
        :param weights: Value for `weights`.
        :type weights: Any
        :returns: Return value.
        :rtype: TemporalExchange | None
        :raises ValueError: If an error occurs."""
        # distribution required
        if dist is None or pd.isna(dist) or dist == 0:
            return _undistributed_construction(construction_timing)
        if isinstance(dist, str):
            s = dist.strip()
            if s == "":
                return _undistributed_construction(construction_timing)
            try:
                dist_code = int(float(s))
            except Exception:
                return None
        else:
            # numeric (int/float)
            try:
                if np.isnan(dist):  # type: ignore[arg-type]
                    return None
            except Exception:
                pass
            try:
                dist_code = int(dist)
            except Exception:
                try:
                    dist_code = int(float(dist))
                except Exception:
                    return None

        # amount_source optional
        src = "port"
        if amount_source is not None:
            try:
                if np.isnan(amount_source):  # type: ignore[arg-type]
                    amount_source = None
            except Exception:
                pass
            ssrc = (
                str(amount_source).strip().lower() if amount_source is not None else ""
            )
            if ssrc:
                if ssrc not in {"port", "matrix"}:
                    raise ValueError(f"Unknown temporal_amount_source: {ssrc}")
                src = ssrc

        def _to_int(x: Any, default: Any = 0) -> int:
            """to int.

            :param x: Value for `x`.
            :type x: Any
            :param default: Value for `default`.
            :type default: Any
            :returns: Return value.
            :rtype: int"""
            if x is None:
                return default
            if isinstance(x, str):
                sx = x.strip()
                if sx == "":
                    return default
                try:
                    return int(float(sx))
                except Exception:
                    return default
            try:
                if np.isnan(x):  # type: ignore[arg-type]
                    return default
            except Exception:
                pass
            try:
                return int(x)
            except Exception:
                try:
                    return int(float(x))
                except Exception:
                    return default

        # loc/scale can be NaN
        def _to_float_or_none(x: Any) -> Any:
            """to float or none.

            :param x: Value for `x`.
            :type x: Any
            :returns: Return value.
            :rtype: Any"""
            if x is None:
                return None
            if isinstance(x, str):
                sx = x.strip()
                if sx == "":
                    return None
                try:
                    return float(sx)
                except Exception:
                    return None
            try:
                if np.isnan(x):  # type: ignore[arg-type]
                    return None
            except Exception:
                pass
            try:
                return float(x)
            except Exception:
                return None

        loc_value = _to_float_or_none(loc)
        off_min_value, off_max_value = resolve_temporal_offset_bounds(
            distribution=int(dist_code),
            loc=loc_value,
            offset_min=_to_int(off_min, None),
            offset_max=_to_int(off_max, None),
        )

        return TemporalExchange(
            distribution=dist_code,
            loc=loc_value,
            scale=_to_float_or_none(scale),
            offset_min=off_min_value,
            offset_max=off_max_value,
            amount_source=src,
            offsets=_parse_pulses(offsets, integer=True),
            weights=_parse_pulses(weights, integer=False),
            construction_timing=construction_timing,
        )

    # ---------- Load all A_matrix.csv ----------
    for scenario_label, res in _iter_inventory_resources(package, "A_matrix.csv"):
        t = get_scenario_idx(scenario_label)

        csv_path = _resource_abspath(package, res)
        df = _read_matrix_csv_faster(csv_path, kind="A")

        n = int(len(df))
        if n:
            act = df["index of activity"].to_numpy(dtype=np.int64, copy=False)
            prod = df["index of product"].to_numpy(dtype=np.int64, copy=False)
            val = df["value"].to_numpy(dtype=np.float64, copy=False)

            # Apply flip if present
            if "flip" in df.columns:
                flip = df["flip"].to_numpy(dtype=np.int64, copy=False)
                m = flip == 1
                if m.any():
                    val = val.copy()
                    val[m] *= -1.0

            # Block append (avoid Python scalar lists)
            A_t_blocks.append(np.full(n, t, dtype=index_dtype))
            A_i_blocks.append(act.astype(index_dtype, copy=False))
            A_j_blocks.append(prod.astype(index_dtype, copy=False))
            A_v_blocks.append(val.astype(value_dtype, copy=False))

            max_activity_A = max(max_activity_A, int(act.max()))
            max_product = max(max_product, int(prod.max()))

        # Temporal exchanges (A)
        if "temporal_distribution" in df.columns or "construction_timing" in df:
            td = (
                df["temporal_distribution"].to_numpy(copy=False)
                if "temporal_distribution" in df
                else np.zeros(len(df))
            )
            roles = df["construction_timing"] if "construction_timing" in df else None

            # The typed reader represents blank distributions as NaN. Both
            # NaN and zero mean that no temporal distribution needs parsing.
            if td.dtype.kind in ("U", "S", "O"):
                mask_td = td != ""
            else:
                mask_td = (td != 0) & ~pd.isna(td)
            if roles is not None:
                mask_td |= roles.notna().to_numpy()

            if mask_td.any():
                act_td = df.loc[mask_td, "index of activity"].to_numpy(
                    np.int64, copy=False
                )
                prod_td = df.loc[mask_td, "index of product"].to_numpy(
                    np.int64, copy=False
                )
                dist_td = td[mask_td]

                loc_td = (
                    df.loc[mask_td, "temporal_loc"].to_numpy(copy=False)
                    if "temporal_loc" in df.columns
                    else None
                )
                scale_td = (
                    df.loc[mask_td, "temporal_scale"].to_numpy(copy=False)
                    if "temporal_scale" in df.columns
                    else None
                )
                min_td = (
                    df.loc[mask_td, "temporal_min"].to_numpy(copy=False)
                    if "temporal_min" in df.columns
                    else None
                )
                max_td = (
                    df.loc[mask_td, "temporal_max"].to_numpy(copy=False)
                    if "temporal_max" in df.columns
                    else None
                )
                src_td = (
                    df.loc[mask_td, "temporal_amount_source"].to_numpy(copy=False)
                    if "temporal_amount_source" in df.columns
                    else None
                )
                offsets_td = (
                    df.loc[mask_td, "temporal_offsets"].to_numpy(copy=False)
                    if "temporal_offsets" in df.columns
                    else None
                )
                weights_td = (
                    df.loc[mask_td, "temporal_weights"].to_numpy(copy=False)
                    if "temporal_weights" in df.columns
                    else None
                )

                role_td = (
                    roles.loc[mask_td].to_numpy(copy=False)
                    if roles is not None
                    else None
                )
                for irow in range(act_td.size):
                    tex = _parse_td_fields(
                        dist_td[irow],
                        None if loc_td is None else loc_td[irow],
                        None if scale_td is None else scale_td[irow],
                        None if min_td is None else min_td[irow],
                        None if max_td is None else max_td[irow],
                        None if src_td is None else src_td[irow],
                        None if offsets_td is None else offsets_td[irow],
                        None if weights_td is None else weights_td[irow],
                        (
                            ""
                            if role_td is None
                            else _parse_construction_timing(role_td[irow])
                        ),
                    )
                    if tex is not None:
                        temporal_exchanges[
                            (scenario_label, int(act_td[irow]), int(prod_td[irow]))
                        ] = tex

    # ---------- Load all B_matrix.csv ----------
    for scenario_label, res in _iter_inventory_resources(package, "B_matrix.csv"):
        t = get_scenario_idx(scenario_label)

        csv_path = _resource_abspath(package, res)
        df = _read_matrix_csv_fast(csv_path, kind="B", inventory_only=True)

        n = int(len(df))
        if n:
            act = df["index of activity"].to_numpy(dtype=np.int64, copy=False)
            flow = df["index of biosphere flow"].to_numpy(dtype=np.int64, copy=False)
            val = df["value"].to_numpy(dtype=np.float64, copy=False)

            B_t_blocks.append(np.full(n, t, dtype=index_dtype))
            B_i_blocks.append(act.astype(index_dtype, copy=False))
            B_j_blocks.append(flow.astype(index_dtype, copy=False))
            B_v_blocks.append(val.astype(value_dtype, copy=False))

            max_activity_B = max(max_activity_B, int(act.max()))
            max_flow = max(max_flow, int(flow.max()))

        # Temporal exchanges (B)
        if "temporal_distribution" in df.columns:
            td = df["temporal_distribution"].to_numpy(copy=False)
            if td.dtype.kind in ("U", "S", "O"):
                mask_td = td != ""
            else:
                mask_td = (td != 0) & ~pd.isna(td)

            if mask_td.any():
                act_td = df.loc[mask_td, "index of activity"].to_numpy(
                    np.int64, copy=False
                )
                flow_td = df.loc[mask_td, "index of biosphere flow"].to_numpy(
                    np.int64, copy=False
                )
                dist_td = df.loc[mask_td, "temporal_distribution"].to_numpy(copy=False)

                loc_td = (
                    df.loc[mask_td, "temporal_loc"].to_numpy(copy=False)
                    if "temporal_loc" in df.columns
                    else None
                )
                scale_td = (
                    df.loc[mask_td, "temporal_scale"].to_numpy(copy=False)
                    if "temporal_scale" in df.columns
                    else None
                )
                min_td = (
                    df.loc[mask_td, "temporal_min"].to_numpy(copy=False)
                    if "temporal_min" in df.columns
                    else None
                )
                max_td = (
                    df.loc[mask_td, "temporal_max"].to_numpy(copy=False)
                    if "temporal_max" in df.columns
                    else None
                )
                src_td = (
                    df.loc[mask_td, "temporal_amount_source"].to_numpy(copy=False)
                    if "temporal_amount_source" in df.columns
                    else None
                )
                offsets_td = (
                    df.loc[mask_td, "temporal_offsets"].to_numpy(copy=False)
                    if "temporal_offsets" in df.columns
                    else None
                )
                weights_td = (
                    df.loc[mask_td, "temporal_weights"].to_numpy(copy=False)
                    if "temporal_weights" in df.columns
                    else None
                )

                for irow in range(act_td.size):
                    tex = _parse_td_fields(
                        dist_td[irow],
                        None if loc_td is None else loc_td[irow],
                        None if scale_td is None else scale_td[irow],
                        None if min_td is None else min_td[irow],
                        None if max_td is None else max_td[irow],
                        None if src_td is None else src_td[irow],
                        None if offsets_td is None else offsets_td[irow],
                        None if weights_td is None else weights_td[irow],
                    )
                    if tex is not None:
                        temporal_biosphere_exchanges[
                            (scenario_label, int(act_td[irow]), int(flow_td[irow]))
                        ] = tex

    # ---------- Deduce shapes ----------
    n_scenarios = len(scenario_labels)
    n_activities = max(max_activity_A, max_activity_B) + 1
    n_products = (max_product + 1) if max_product >= 0 else 0
    n_flows = (max_flow + 1) if max_flow >= 0 else 0

    # ---------- Concatenate blocks ----------
    def _cat(blocks: list[np.ndarray], dtype: np.dtype) -> np.ndarray:
        """cat.

        :param blocks: Value for `blocks`.
        :type blocks: list[np.ndarray]
        :param dtype: Value for `dtype`.
        :type dtype: np.dtype
        :returns: Return value.
        :rtype: np.ndarray"""
        if not blocks:
            return np.array([], dtype=dtype)
        out = np.concatenate(blocks)
        return out.astype(dtype, copy=False)

    A_t = _cat(A_t_blocks, index_dtype)
    A_i = _cat(A_i_blocks, index_dtype)
    A_j = _cat(A_j_blocks, index_dtype)
    A_v = _cat(A_v_blocks, value_dtype)

    B_t = _cat(B_t_blocks, index_dtype)
    B_i = _cat(B_i_blocks, index_dtype)
    B_j = _cat(B_j_blocks, index_dtype)
    B_v = _cat(B_v_blocks, value_dtype)

    # ---------- Build sparse 3D matrices ----------
    A = sparse.COO(
        coords=[A_t, A_i, A_j],
        data=A_v,
        shape=(n_scenarios, n_activities, n_products),
    )

    B = sparse.COO(
        coords=[B_t, B_i, B_j],
        data=B_v,
        shape=(n_scenarios, n_activities, n_flows),
    )

    if debug:
        logger.info(
            "Datapackage: loaded A shape=%s nnz=%d | B shape=%s nnz=%d | scenarios=%d | temporal_exchanges=%d | temporal_biosphere_exchanges=%d",
            getattr(A, "shape", None),
            int(getattr(A, "nnz", 0)),
            getattr(B, "shape", None),
            int(getattr(B, "nnz", 0)),
            len(scenario_labels),
            len(temporal_exchanges),
            len(temporal_biosphere_exchanges),
        )

    return (
        A,
        B,
        scenario_labels,
        scenario_index,
        temporal_exchanges,
        temporal_biosphere_exchanges,
    )


def _read_matrix_csv_faster(csv_path: str, kind: Any = "A") -> pd.DataFrame:
    """read matrix csv faster.

    :param csv_path: Value for `csv_path`.
    :type csv_path: str
    :param kind: Value for `kind`.
    :type kind: Any
    :returns: Return value.
    :rtype: pd.DataFrame"""
    if kind == "A":
        base = BASE_COLS_A
        idx2 = "index of product"
    else:
        base = BASE_COLS_B
        idx2 = "index of biosphere flow"

    header = pd.read_csv(csv_path, sep=";", nrows=0)
    cols_present = list(header.columns)

    cols_to_read = [c for c in base if c in cols_present]
    cols_to_read += [c for c in TEMPORAL_COLS if c in cols_present]

    dtype_map = {
        "index of activity": "int64",
        idx2: "int64",
        "uncertainty type": "int64",
        "negative": "int64",
        "flip": "int64",
        # floats
        "value": "float64",
        "loc": "float64",
        "scale": "float64",
        "shape": "float64",
        "minimum": "float64",
        "maximum": "float64",
        "temporal_loc": "float64",
        "temporal_scale": "float64",
        "temporal_min": "float64",  # if these are really integers, keep float64 then cast later
        "temporal_max": "float64",
        "temporal_distribution": "float64",  # blanks -> NaN
        # temporal_amount_source left as object
    }

    # only include dtype entries for existing columns
    dtype_map = {
        k: v
        for k, v in dtype_map.items()
        if k in cols_to_read and k != "temporal_amount_source"
    }

    df = pd.read_csv(
        csv_path,
        sep=";",
        usecols=cols_to_read,
        dtype=dtype_map,
        na_values=["", " "],
        keep_default_na=True,
        engine="c",
    )

    # Fill flags if missing
    for col in ("negative", "flip", "uncertainty type"):
        if col in df.columns:
            df[col] = df[col].fillna(0).astype(np.int64)

    return df


def interpolate_to_annual(
    A: sparse.COO,
    B: sparse.COO,
    scenario_labels: Sequence[str],
    value_dtype: np.dtype = np.float32,
    start_year_offset: int = -1,
    end_year_offset: int = 1,
    debug: bool = False,
) -> tuple[sparse.COO, sparse.COO, list[str], dict[str, int]]:
    """Interpolate to annual.

    :param A: Value for `A`.
    :type A: sparse.COO
    :param B: Value for `B`.
    :type B: sparse.COO
    :param scenario_labels: Value for `scenario_labels`.
    :type scenario_labels: Sequence[str]
    :param value_dtype: Value for `value_dtype`.
    :type value_dtype: np.dtype
    :param start_year_offset: Offset applied to earliest inventory year.
    :type start_year_offset: int
    :param end_year_offset: Offset applied to latest inventory year.
    :type end_year_offset: int
    :param debug: Value for `debug`.
    :type debug: bool
    :returns: Return value.
    :rtype: tuple[sparse.COO, sparse.COO, list[str], dict[str, int]]"""
    years_sorted, order = _years_and_sorted_indices(scenario_labels)

    if debug:
        logger.info("Datapackage: discovered inventory years=%s", years_sorted)

    idx_dtype = A.coords[0].dtype  # typically int32

    new_As: list[sparse.COO] = []
    new_Bs: list[sparse.COO] = []
    new_labels: list[str] = []

    # Left padding: duplicate earliest available inventory year.
    i0 = int(order[0])
    first_year = int(years_sorted[0])
    first_A = A[i0].astype(value_dtype)
    first_B = B[i0].astype(value_dtype)
    left_start = int(first_year + int(start_year_offset))
    for y in range(left_start, first_year):
        new_As.append(first_A)
        new_Bs.append(first_B)
        new_labels.append(str(y))

    # First anchor (original earliest year)
    new_As.append(first_A)
    new_Bs.append(first_B)
    new_labels.append(str(first_year))

    for k in range(len(years_sorted) - 1):
        y0 = int(years_sorted[k])
        y1 = int(years_sorted[k + 1])
        dt = y1 - y0
        if dt <= 0:
            continue

        i0 = int(order[k])
        i1 = int(order[k + 1])

        A0 = A[i0]
        A1 = A[i1]
        B0 = B[i0]
        B1 = B[i1]

        A_union = _prepare_interpolation_union(A0, A1, idx_dtype)
        B_union = _prepare_interpolation_union(B0, B1, idx_dtype)
        for y in range(y0 + 1, y1 + 1):
            w = float(y - y0) / float(dt)
            new_As.append(
                _interpolate_prepared_union(A_union, w, A0.shape, value_dtype)
            )
            new_Bs.append(
                _interpolate_prepared_union(B_union, w, B0.shape, value_dtype)
            )
            new_labels.append(str(y))

    # Right padding: duplicate latest available inventory year.
    last_year = int(years_sorted[-1])
    i_last = int(order[-1])
    last_A = A[i_last].astype(value_dtype)
    last_B = B[i_last].astype(value_dtype)
    right_end = int(last_year + int(end_year_offset))
    for y in range(last_year + 1, right_end + 1):
        new_As.append(last_A)
        new_Bs.append(last_B)
        new_labels.append(str(y))

    A_interp = sparse.stack(new_As, axis=0).astype(value_dtype)
    B_interp = sparse.stack(new_Bs, axis=0).astype(value_dtype)
    new_index = {label: i for i, label in enumerate(new_labels)}
    return A_interp, B_interp, new_labels, new_index


def _concat_or_empty(arrs: list[np.ndarray], dtype: np.dtype) -> np.ndarray:
    """concat or empty.

    :param arrs: Value for `arrs`.
    :type arrs: list[np.ndarray]
    :param dtype: Value for `dtype`.
    :type dtype: np.dtype
    :returns: Return value.
    :rtype: np.ndarray"""
    if not arrs:
        return np.array([], dtype=dtype)
    return np.concatenate(arrs).astype(dtype, copy=False)


def _interpolate_annual_slices(
    years_sorted: np.ndarray,
    A_sorted: sparse.COO,
    B_sorted: sparse.COO,
    val_dtype: np.dtype,
) -> tuple[list[sparse.COO], list[sparse.COO], list[str]]:
    """interpolate annual slices.

    :param years_sorted: Value for `years_sorted`.
    :type years_sorted: np.ndarray
    :param A_sorted: Value for `A_sorted`.
    :type A_sorted: sparse.COO
    :param B_sorted: Value for `B_sorted`.
    :type B_sorted: sparse.COO
    :param val_dtype: Value for `val_dtype`.
    :type val_dtype: np.dtype
    :returns: Return value.
    :rtype: tuple[list[sparse.COO], list[sparse.COO], list[str]]"""
    new_As = []
    new_Bs = []
    new_labels: List[str] = []

    y0 = years_sorted[0]
    A0 = A_sorted[0].astype(val_dtype)
    B0 = B_sorted[0].astype(val_dtype)

    new_As.append(A0)
    new_Bs.append(B0)
    new_labels.append(str(y0))

    for k in range(len(years_sorted) - 1):
        y0 = years_sorted[k]
        y1 = years_sorted[k + 1]
        A0 = A_sorted[k]
        A1 = A_sorted[k + 1]
        B0 = B_sorted[k]
        B1 = B_sorted[k + 1]

        dt = y1 - y0
        if dt <= 0:
            continue

        for y in range(y0 + 1, y1 + 1):
            w = val_dtype((y - y0) / dt)
            one_minus_w = val_dtype(1.0) - w

            A_y = (one_minus_w * A0 + w * A1).astype(val_dtype)
            B_y = (one_minus_w * B0 + w * B1).astype(val_dtype)

            new_As.append(A_y)
            new_Bs.append(B_y)
            new_labels.append(str(y))

    return new_As, new_Bs, new_labels


def _interp_slice_union_vectorized(
    M0: sparse.COO,
    M1: sparse.COO,
    w: float,
    idx_dtype: np.dtype,
    val_dtype: np.dtype,
) -> sparse.COO:
    """interp slice union vectorized.

    :param M0: Value for `M0`.
    :type M0: sparse.COO
    :param M1: Value for `M1`.
    :type M1: sparse.COO
    :param w: Value for `w`.
    :type w: float
    :param idx_dtype: Value for `idx_dtype`.
    :type idx_dtype: np.dtype
    :param val_dtype: Value for `val_dtype`.
    :type val_dtype: np.dtype
    :returns: Return value.
    :rtype: sparse.COO"""
    prepared = _prepare_interpolation_union(M0, M1, idx_dtype)
    return _interpolate_prepared_union(prepared, w, M0.shape, val_dtype)


def _prepare_interpolation_union(
    M0: sparse.COO, M1: sparse.COO, idx_dtype: np.dtype
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Align two anchors once for all annual weights in their interval."""
    ncols = int(M0.shape[1])
    k0 = M0.coords[0].astype(np.int64) * ncols + M0.coords[1]
    k1 = M1.coords[0].astype(np.int64) * ncols + M1.coords[1]
    ku = np.union1d(k0, k1)
    v0 = np.zeros(ku.size, dtype=np.float64)
    v1 = np.zeros(ku.size, dtype=np.float64)
    # Search the union for each input key: valid also for empty or disjoint anchors.
    v0[np.searchsorted(ku, k0)] = M0.data
    v1[np.searchsorted(ku, k1)] = M1.data
    coords = np.array([ku // ncols, ku % ncols], dtype=idx_dtype)
    return coords, v0, v1


def _interpolate_prepared_union(
    prepared: tuple[np.ndarray, np.ndarray, np.ndarray],
    w: float,
    shape: tuple[int, ...],
    val_dtype: np.dtype,
) -> sparse.COO:
    """Evaluate one year without rebuilding or sorting the anchor union."""
    coords, v0, v1 = prepared
    values = (1.0 - w) * v0 + w * v1
    nz = values != 0.0
    return sparse.COO(
        coords=coords[:, nz],
        data=values[nz].astype(val_dtype, copy=False),
        shape=shape,
        sorted=True,
        has_duplicates=False,
    )


def _load_activity_indices(package: Any) -> Dict[str, Dict[int, dict]]:
    """load activity indices.

    :param package: Value for `package`.
    :type package: Any
    :returns: Return value.
    :rtype: Dict[str, Dict[int, dict]]"""
    activity_indices: Dict[str, Dict[int, dict]] = {}

    for scenario_label, res in _iter_inventory_resources(package, "A_matrix_index.csv"):
        rows = res.read(keyed=True)

        mapping = {}
        for row in rows:
            try:
                idx = int(row["index"])
            except (KeyError, TypeError, ValueError):
                continue

            mapping[idx] = {
                "name": row.get("name"),
                "reference product": row.get("reference product"),
                "unit": row.get("unit"),
                "location": row.get("location"),
            }

            if row.get("code"):
                mapping[idx]["code"] = str(row["code"])

        activity_indices[scenario_label] = mapping

    return activity_indices


def _load_biosphere_indices(package: Any) -> Dict[str, Dict[int, dict]]:
    """load biosphere indices.

    :param package: Value for `package`.
    :type package: Any
    :returns: Return value.
    :rtype: Dict[str, Dict[int, dict]]"""
    biosphere_indices: Dict[str, Dict[int, dict]] = {}

    for scenario_label, res in _iter_inventory_resources(package, "B_matrix_index.csv"):
        rows = res.read(keyed=True)

        mapping = {}
        for row in rows:
            idx = int(row["index"])

            mapping[idx] = {
                "name": row.get("name"),
                "compartment": row.get("compartment"),
                "subcompartment": row.get("subcompartment"),
                "unit": row.get("unit"),
            }

        biosphere_indices[scenario_label] = mapping

    return biosphere_indices


def load_indices_from_package(
    package: Any,
) -> tuple[Dict[str, Dict[int, dict]], Dict[str, Dict[int, dict]]]:
    """Load indices from package.

    :param package: Value for `package`.
    :type package: Any
    :returns: Return value.
    :rtype: tuple[Dict[str, Dict[int, dict]], Dict[str, Dict[int, dict]]]"""
    activity_indices = _load_activity_indices(package)
    biosphere_indices = _load_biosphere_indices(package)
    return activity_indices, biosphere_indices


def _parse_amount_source(value: object) -> str:
    """parse amount source.

    :param value: Value for `value`.
    :type value: object
    :returns: Return value.
    :rtype: str
    :raises ValueError: If an error occurs."""
    if value is None:
        return "port"
    s = str(value).strip().lower()
    if s == "":
        return "port"
    if s in {"port", "matrix"}:
        return s
    # Be strict (recommended) or soft fallback. I recommend strict for debugging:
    raise ValueError(f"Unknown temporal_amount_source: {s}")
