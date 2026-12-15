"""Review a timed carculator workbook against a TRAILS trajectory."""

from __future__ import annotations

import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

from .importer import _read_excel


def _metadata(path: Path) -> dict | None:
    import openpyxl

    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        if "Vehicle" not in wb.sheetnames:
            return None
        rows = wb["Vehicle"].values
        if next(rows, ("",))[0] != "skip":
            return None
        if next(rows, ("",))[0] != "carculator-timed-v1":
            raise ValueError(
                "Unsupported timed vehicle format. Export the cohort again."
            )
        return json.loads("".join(row[0] for row in rows))
    finally:
        wb.close()


def read_vehicle(path: str | Path) -> dict:
    """Read the cohort evidence without changing an inventory."""
    meta = _metadata(Path(path))
    if not meta:
        raise ValueError("Export a timed vehicle workbook with its event schedule.")
    try:
        if (
            meta["version"] != 1
            or not meta["identity"]
            or not meta["events"]
            or not math.isfinite(meta["service"])
            or meta["service"] <= 0
            or meta["unit"] not in ("vkm", "pkm", "tkm")
            or meta["transport"] == meta["assembly"]
            or not meta["release"]
            or not isinstance(meta["electricity"], dict)
        ):
            raise ValueError
        for y in _years(meta):
            if type(y) is not int or not 1800 <= y <= 2400:
                raise ValueError
        payload = {k: v for k, v in meta.items() if k != "identity"}
        canonical = json.dumps(payload, sort_keys=True, allow_nan=False)
        if hashlib.sha256(canonical.encode()).hexdigest() != meta["identity"]:
            raise ValueError
    except (TypeError, ValueError, KeyError) as exc:
        raise ValueError(
            "Invalid vehicle evidence. Re-export the timed cohort."
        ) from exc
    return meta


def _years(meta: dict) -> set[int]:
    return {meta["year"]} | {e["year"] for e in meta["events"]}


def vehicle_grid(metadata: dict, years) -> dict:
    """Pad the annual inventory grid without moving out-of-coverage events."""
    dates = list(map(int, years))
    events = _years(metadata)
    return {
        "interpolation_start_year_offset": min(-1, min(events) - min(dates)),
        "interpolation_end_year_offset": max(1, max(events) - max(dates)),
    }


def _activity(row):
    return row["name"], row["location"], row["unit"], row["reference product"]


def _flow(row):
    categories = row.get("categories") or (
        row["compartment"],
        row.get("subcompartment"),
    )
    if isinstance(categories, str):
        categories = (categories,)
    sub = categories[1] if len(categories) > 1 else None
    return (row["name"], categories[0], sub or "unspecified", row["unit"])


def _key(identity):
    if len(identity) == 4:
        return tuple(identity)
    name, categories, unit = identity
    return _flow({"name": name, "categories": categories, "unit": unit})


def _profile(exchange):
    from .temporal_distributions import TemporalExchange

    if exchange.get("temporal_distribution") != 6:
        raise ValueError(f"Missing relative year shares for {exchange['name']}.")
    offsets = json.loads(exchange["temporal_offsets"])
    return TemporalExchange(
        distribution=6,
        loc=None,
        scale=None,
        offsets=offsets,
        weights=json.loads(exchange["temporal_weights"]),
        offset_min=min(offsets),
        offset_max=max(offsets),
    )


def _check_schedule(meta, activities):
    expected = defaultdict(float)
    transport, assembly = tuple(meta["transport"]), tuple(meta["assembly"])
    if transport not in activities or assembly not in activities:
        raise ValueError(
            "The export lacks the recorded transport or assembly activity."
        )
    for event in meta["events"]:
        consumer = tuple(event["consumer"])
        expected[consumer, _key(event["supplier"]), event["year"]] += event["amount"]
    actual = defaultdict(float)
    assembly_count = 0
    for key, ds in activities.items():
        productions = 0
        for exc in ds["exchanges"]:
            amount = float(exc["amount"])
            if not math.isfinite(amount):
                raise ValueError(f"Non-finite amount for {exc['name']}.")
            if exc["type"] == "production":
                if (
                    _activity(exc) != key
                    or not amount
                    or (key in (transport, assembly) and amount != 1)
                    or exc.get("temporal_distribution")
                ):
                    raise ValueError(f"Invalid reference production for {key[0]}.")
                productions += 1
                continue
            if exc["type"] not in ("technosphere", "biosphere"):
                raise ValueError(f"Unsupported exchange for {key[0]}.")
            supplier = _flow(exc) if exc["type"] == "biosphere" else _activity(exc)
            if key == transport and supplier == assembly:
                if exc.get("temporal_distribution"):
                    raise ValueError("Transport-to-assembly link must be undated.")
                assembly_count += amount * meta["service"]
            elif key in (assembly, transport):
                profile = _profile(exc)
                scale = meta["service"] if key == transport else 1
                for offset, weight in zip(
                    profile.offsets, profile.weights, strict=True
                ):
                    actual[key, supplier, meta["year"] + offset] += (
                        amount * weight * scale
                    )
            elif exc.get("temporal_distribution"):
                raise ValueError(f"Unexpected additional timing on {key[0]}.")
        if productions != 1:
            raise ValueError(f"Expected one production exchange for {key[0]}.")
    if not math.isclose(assembly_count, 1, rel_tol=1e-6):
        raise ValueError("Lifetime transport must require exactly one assembly.")
    for triple in expected.keys() | actual.keys():
        if not math.isclose(
            expected[triple], actual[triple], rel_tol=1e-6, abs_tol=1e-12
        ):
            _, supplier, year = triple
            raise ValueError(
                f"Event mismatch for {supplier[0]} in {year}. Re-export the cohort."
            )


def _append(matrix, shape, entries):
    """Merge sorted private rows linearly without sorting the package matrices."""
    import numpy as np
    import sparse

    items = sorted((k, v) for k, v in entries.items() if v)
    dtype = np.result_type(matrix.coords.dtype, np.int32)
    coords = np.empty((3, matrix.nnz + len(items)), dtype=dtype)
    values = np.empty(coords.shape[1], dtype=matrix.dtype)
    stops = np.searchsorted(matrix.coords[0], np.arange(1, shape[0] + 1))
    start = cursor = n = 0
    for t, end in enumerate(stops):
        stop = cursor + end - start
        coords[:, cursor:stop] = matrix.coords[:, start:end]
        values[cursor:stop] = matrix.data[start:end]
        start, cursor = end, stop
        while n < len(items) and items[n][0][0] == t:
            coords[:, cursor], values[cursor] = items[n]
            cursor += 1
            n += 1
    return sparse.COO(coords, values, shape=shape, sorted=True, has_duplicates=False)


def _inventory_dates(meta, labels):
    years = sorted(map(int, labels))
    dates, outside = {}, []
    for y in sorted(_years(meta)):
        left = max((d for d in years if d <= y), default=years[0])
        right = min((d for d in years if d >= y), default=years[-1])
        dates[str(y)] = sorted({left, right})
        if y < years[0] or y > years[-1]:
            outside.append(y)
    return dates, outside


def _description(key):
    return {"name": key[0], "location": key[1], "unit": key[2], "product": key[3]}


def _source_events(meta, activities):
    """Propagate dated demand through the private supporting inventory."""
    pending = [
        (tuple(e["consumer"]), _key(e["supplier"]), e["year"])
        for e in meta["events"]
        if e["amount"]
    ]
    sources = defaultdict(lambda: defaultdict(set))
    expanded = set()
    while pending:
        consumer, key, year = pending.pop()
        if key not in activities:
            sources[key][consumer].add(year)
            continue
        if (key, year) in expanded:
            continue
        expanded.add((key, year))
        for exc in activities[key]["exchanges"]:
            if exc["type"] == "production":
                continue
            if not exc.get("generation", {}).get(year, exc["amount"]):
                continue
            target = _flow(exc) if exc["type"] == "biosphere" else _activity(exc)
            pending.append((key, target, year))
    return sources


def _resolve(engine, targets, dates, replacements):
    """Check only the supplier's own interpolation endpoints."""
    indices = engine.activity_indices
    labels = sorted({y for pair in dates.values() for y in pair})
    products = defaultdict(list)
    counts = {}
    for y in labels:
        counts[y] = Counter()
        for i, row in indices[str(y)].items():
            key = _activity(row)
            code = row.get("code")
            products[y, key[2:]].append((int(i), key, code))
            counts[y][key] += 1
            counts[y][key, code] += 1

    links, issues, resolved = {}, [], []
    for target, consumers in sorted(targets.items()):
        sources = [
            {"consumer": list(c), "events": sorted(events)}
            for c, events in sorted(consumers.items())
        ]
        years = sorted(
            {
                y
                for events in consumers.values()
                for event in events
                for y in dates[str(event)]
            }
        )
        key = hashlib.sha256(json.dumps(target).encode()).hexdigest()
        candidates = {}
        exact = []
        for col, info, code in products[years[0], target[2:]]:
            for y in years:
                row = indices[str(y)].get(col)
                if (
                    not row
                    or _activity(row) != info
                    or row.get("code") != code
                    or counts[y][info, code] != 1
                    or (not code and counts[y][info] != 1)
                ):
                    break
            else:
                candidate = _description(info)
                if code:
                    candidate["code"] = code
                candidates[col] = candidate
                if info == target:
                    exact.append(col)
        expected = _description(target)
        failed = [y for y in years if counts[y][target] != 1]
        if not failed and len(exact) == 1:
            col = exact[0]
        elif replacements.get(key) in candidates:
            col = replacements[key]
        else:
            issues.append(
                {
                    "key": key,
                    "expected": expected,
                    "sources": sources,
                    "years": failed or years,
                    "candidates": [dict(index=i, **c) for i, c in candidates.items()],
                }
            )
            continue
        links[target] = col
        resolved.append(
            {
                "key": key,
                "index": col,
                "expected": expected,
                "actual": candidates[col],
                "sources": sources,
                "years": years,
            }
        )
    return links, issues, resolved


def _foreground_digest(activities):
    """Identify normalized physical exchanges before policy substitution."""
    rows = []
    for key, ds in activities.items():
        for e in ds["exchanges"]:
            target = _flow(e) if e["type"] == "biosphere" else _activity(e)
            timing = []
            if e.get("temporal_distribution"):
                profile = _profile(e)
                timing = sorted(zip(profile.offsets, profile.weights, strict=True))
            rows.append((key, e["type"], target, float(e["amount"]), timing))
    return hashlib.sha256(
        json.dumps(sorted(rows), allow_nan=False).encode()
    ).hexdigest()


def _check_source(engine, release, provenance):
    descriptor = engine.package.descriptor
    errors = []
    for key, external, expected in (
        ("ecoinvent_version", "source_version", release),
        ("system_model", "system_model", "cutoff"),
    ):
        values = (
            descriptor.get(key),
            descriptor.get(key.replace("_", " ")),
            provenance.get(external),
        )
        if {str(v) for v in values if v is not None} != {expected}:
            errors.append(
                f"Verify the package {key.replace('_',' ')}. Expected {expected}."
            )
    return errors


def _digest(engine, path, options):
    # Bind approvals to this workbook, package contents and reviewed settings.
    checksum = hashlib.sha256(Path(path).read_bytes())
    checksum.update(json.dumps(engine.package.descriptor, sort_keys=True).encode())
    checksum.update(json.dumps(options, sort_keys=True).encode())
    for matrix in (engine.A, engine.B):
        for coord in matrix.coords:
            checksum.update(coord.tobytes())
        checksum.update(matrix.data)
    return checksum.hexdigest()


def _supply(meta, activities, electricity):
    """Substitute only carculator's own generation shares or inclusive grid."""
    available = {
        "premise": "",
        "annual": "Annual shares are missing.",
        "fixed": "The original lifetime mix is missing.",
    }
    mix = meta["electricity"]
    if not mix:
        if any(
            "electricity supply for" in key[0].lower()
            or (key[2] == "kilowatt hour" and "electricity" in key[3].lower())
            for key in activities
        ):
            available["premise"] = (
                "Missing foreground electricity evidence. Export the cohort again."
            )
        return available
    market = tuple(mix["market"])
    ds = activities[market]
    suppliers = list(map(tuple, mix["suppliers"]))
    loss = float(mix["loss"])
    if (
        not math.isfinite(loss)
        or loss < 1
        or len(suppliers) != len(mix["technologies"])
    ):
        raise ValueError("Review the electricity technology list and loss factor.")

    def valid(shares):
        return (
            len(shares) == len(suppliers)
            and all(math.isfinite(x) and x >= 0 for x in shares)
            and math.isclose(math.fsum(shares), 1, rel_tol=1e-6)
        )

    need = sorted(_years(meta))
    annual = mix.get("annual", {})
    fixed = mix.get("fixed", [])
    if all(valid(annual.get(str(y), [])) for y in need):
        available["annual"] = ""
    if valid(fixed):
        expected, actual = defaultdict(float), defaultdict(float)
        for supplier, share in zip(suppliers, fixed, strict=True):
            expected[supplier] += share * loss
        for exc in ds["exchanges"]:
            if exc["type"] == "technosphere":
                actual[_activity(exc)] += float(exc["amount"])
        if all(
            math.isclose(actual[k], v, rel_tol=1e-6, abs_tol=1e-12)
            for k, v in expected.items()
        ):
            available["fixed"] = ""
        else:
            available["fixed"] = available["annual"] = (
                "The recorded generator shares differ from the workbook. Export again."
            )
    if electricity == "premise":
        ds["exchanges"] = [e for e in ds["exchanges"] if e["type"] == "production"]
        ds["exchanges"].append(
            dict(
                name="market for electricity, low voltage",
                location=market[1],
                unit="kilowatt hour",
                amount=1.0,
                type="technosphere",
                **{"reference product": "electricity, low voltage"},
            )
        )
    elif electricity == "annual" and not available["annual"]:
        # Keep the network, SF6 and other foreground exchanges exactly once.
        ds["exchanges"] = [
            e
            for e in ds["exchanges"]
            if e["type"] != "technosphere" or _activity(e) not in suppliers
        ]
        for i, (name, loc, unit, prod) in enumerate(suppliers):
            ds["exchanges"].append(
                dict(
                    name=name,
                    location=loc,
                    unit=unit,
                    type="technosphere",
                    amount=0.0,
                    generation={y: annual[str(y)][i] * loss for y in need},
                    **{"reference product": prod},
                )
            )
    return available


def _delivered(meta, activities, amount):
    """Trace event demand through fuel preparation to kWh before grid losses."""
    import numpy as np
    from scipy.sparse import dok_matrix
    from scipy.sparse.linalg import spsolve

    if not meta["electricity"]:
        return {}
    market = tuple(meta["electricity"]["market"])
    # The schedule already contains transport and assembly requirements.
    roots = {tuple(meta["transport"]), tuple(meta["assembly"])}
    support = [key for key in activities if key not in roots]
    index = {key: i for i, key in enumerate(support)}
    matrix = dok_matrix((len(index), len(index)), dtype=float)
    for key, i in index.items():
        if key == market:
            matrix[i, i] = 1
            continue
        for exc in activities[key]["exchanges"]:
            if exc["type"] == "production":
                matrix[i, i] += float(exc["amount"])
            elif exc["type"] == "technosphere" and _activity(exc) in index:
                matrix[i, index[_activity(exc)]] -= float(exc["amount"])
    demand = np.zeros(len(index))
    demand[index[market]] = 1
    kwh = spsolve(matrix.tocsr(), demand)
    if not np.isfinite(kwh).all():
        raise ValueError("Cannot trace electricity through the vehicle foreground.")
    annual = defaultdict(float)
    for event in meta["events"]:
        supplier = _key(event["supplier"])
        if supplier in index and kwh[index[supplier]]:
            annual[str(event["year"])] += float(kwh[index[supplier]]) * (
                event["amount"] * amount / meta["service"]
            )
    return dict(sorted(annual.items()))


def _coverage(engine, methods, quantities, *, assessed):
    """Match exactly as TRAILS does, counting explicit zero factors as valid."""
    from .lcia import get_lcia_methods

    if not methods:
        return {}, []
    factors = get_lcia_methods(methods, ei_version=engine.ei_version)
    package = engine.biosphere_indices[engine.template_labels[0]]
    identities = {_flow(e)[:3] for e in package.values()}
    results, blockers = {}, []
    for method in methods:
        entries = factors.get(method, {})
        missing = [
            {
                "name": name,
                "compartment": comp,
                "subcompartment": sub,
                "unit": unit,
                "amount": amount,
            }
            for (name, comp, sub, unit), amount in quantities.items()
            if (name, comp, sub) not in entries
        ]
        matched = len(quantities) - len(missing)
        if not matched and (assessed or identities.isdisjoint(entries)):
            blockers.append(
                f"No characterization factors apply for {method}. Change the impact category."
            )
        results[method] = {
            "scope": "assessed inventory" if assessed else "direct vehicle flows",
            "matched": matched,
            "unmatched": missing,
        }
    return results, blockers


def inventory_coverage(engine, inventory, methods):
    """Report coverage after summing the dated inventory over activities."""
    import numpy as np

    values = inventory.transpose("flow", "year").data
    if hasattr(values, "compute"):
        values = values.compute(scheduler="synchronous")

    def vector(a):
        return a.todense() if hasattr(a, "todense") else np.asarray(a)

    active = vector(abs(values).sum(axis=1))
    totals = vector(values.sum(axis=1))
    flows = engine.biosphere_indices[engine.template_labels[0]]
    quantities = {
        _flow(flows[int(idx)]): float(totals[i])
        for i, idx in enumerate(inventory.coords["flow"].values)
        if active[i]
    }
    coverage, errors = _coverage(engine, methods, quantities, assessed=True)
    if errors:
        raise ValueError(" ".join(errors))
    return coverage


def _flow_count(engine):
    # Package indices may reserve trailing flows with no non-zero matrix entries.
    return max(
        engine.B.shape[2],
        1 + max(max(index, default=-1) for index in engine.biosphere_indices.values()),
    )


def _prepare(
    engine,
    path,
    *,
    electricity,
    methods,
    replacements=None,
    nearest=False,
    amount=1.0,
    provenance=None,
):
    requested_amount = float(amount)
    meta = read_vehicle(path)
    datasets = _read_excel(Path(path))
    activities = {_activity(row): row for row in datasets}
    if len(activities) != len(datasets):
        raise ValueError("Duplicate foreground activities. Export one vehicle cohort.")
    _check_schedule(meta, activities)
    foreground = _foreground_digest(activities)
    n, m = engine.A.shape[1], _flow_count(engine)
    if any(max(index, default=-1) >= n for index in engine.activity_indices.values()):
        raise ValueError("A package activity lacks a corresponding matrix row.")
    private = {k: n + i for i, k in enumerate(activities)}
    labels = engine.template_labels
    flows = {_flow(v): i for i, v in engine.biosphere_indices[labels[0]].items()}
    new_flows = {}
    units = {flow[:3]: flow[3] for flow in flows}
    tech, bio = defaultdict(float), defaultdict(float)
    tech_profiles, bio_profiles = {}, {}
    blockers = _check_source(engine, meta["release"], provenance or {})
    if not math.isfinite(requested_amount) or requested_amount <= 0:
        blockers.append("Choose a positive finite service amount.")
    if engine.ei_version != meta["release"]:
        blockers.append("Use the same exact ecoinvent release as the vehicle export.")
    available = _supply(meta, activities, electricity)
    if not electricity or available.get(electricity, True):
        blockers.append(
            available.get(electricity, "Select a supported electricity supply.")
        )
    dates, outside = _inventory_dates(meta, labels)
    if outside and nearest is not True:
        blockers.append("Review dates outside coverage or select a wider package.")
    if not _years(meta).issubset(set(engine.years_int)):
        blockers.append(
            "Load annual data with vehicle_grid to retain every event date."
        )
    sources = _source_events(meta, activities)
    targets = {
        target: sources[target]
        for ds in activities.values()
        for exc in ds["exchanges"]
        if exc["type"] == "technosphere" and (target := _activity(exc)) in sources
    }
    links, issues, resolved = _resolve(engine, targets, dates, replacements or {})
    if issues:
        blockers.append(f"Resolve {len(issues)} missing or ambiguous suppliers.")
    for key, ds in activities.items():
        row = private[key]
        for exc in ds["exchanges"]:
            amount = float(exc["amount"])
            if exc["type"] == "biosphere":
                flow = _flow(exc)
                if units.setdefault(flow[:3], flow[3]) != flow[3]:
                    raise ValueError(f"Check the unit for {flow[0]} in {flow[1]}.")
                if flow not in flows:
                    flows[flow] = m + len(new_flows)
                    name, comp, sub, unit = flow
                    new_flows[flows[flow]] = {
                        "name": name,
                        "compartment": comp,
                        "subcompartment": sub,
                        "unit": unit,
                    }
                col = flows[flow]
                if col not in new_flows and any(
                    col not in engine.biosphere_indices[str(y)]
                    or _flow(engine.biosphere_indices[str(y)][col]) != flow
                    for event in sources[flow][key]
                    for y in dates[str(event)]
                ):
                    raise ValueError(
                        f"Check {flow[0]} and its unit across the package years."
                    )
                entries, profiles = bio, bio_profiles
            else:
                target = _activity(exc)
                col = private.get(target)
                if col is None:
                    col = links.get(target)
                    if col is None:
                        continue
                if exc["type"] == "technosphere":
                    amount = -amount
                entries, profiles = tech, tech_profiles
            if exc.get("temporal_distribution"):
                profile = _profile(exc)
                # A matrix cell can carry only one timing distribution.
                if profiles.get((labels[0], row, col), profile) != profile:
                    blockers.append(
                        f"Conflicting timing for {exc['name']} in {key[0]}. "
                        "Select distinct suppliers or export the cohort again."
                    )
                for label in labels:
                    profiles[label, row, col] = profile
            generation = exc.get("generation")
            for y, t in engine.scenario_index.items():
                # Only dates with vehicle demand need generation shares.
                entries[t, row, col] += (
                    -generation.get(int(y), 0) if generation else amount
                )
    direct = defaultdict(float)
    for event in meta["events"]:
        if len(event["supplier"]) == 3:
            direct[_key(event["supplier"])] += (
                event["amount"] * requested_amount / meta["service"]
            )
    coverage, errors = _coverage(engine, methods, direct, assessed=False)
    blockers.extend(errors)
    token = _digest(
        engine,
        path,
        [
            resolved,
            provenance,
            foreground,
            electricity,
            methods,
            nearest,
            requested_amount,
            replacements or {},
            engine.ei_version,
        ],
    )
    report = {
        "metadata": meta,
        "foregroundDigest": foreground,
        "year": meta["year"],
        "provider_index": private[tuple(meta["transport"])],
        "assembly_index": private[tuple(meta["assembly"])],
        "blockers": blockers,
        "token": token,
        "amount": requested_amount,
        "outside": outside,
        "dates": dates,
        "issues": issues,
        "resolved": resolved,
        "coverage": coverage,
        "available": available,
        "delivered": _delivered(meta, activities, requested_amount),
        "electricity": electricity,
    }
    new_acts = {
        i: dict(name=k[0], location=k[1], unit=k[2], **{"reference product": k[3]})
        for k, i in private.items()
    }
    return report, new_acts, new_flows, tech, bio, tech_profiles, bio_profiles


def review_vehicle(engine, path, **options):
    """Return a JSON-compatible preview without modifying the package."""
    return _prepare(engine, path, **options)[0]


def import_vehicle(engine, path, *, token, **options):
    """Attach one approved cohort to this engine and return its demand identity."""
    from copy import deepcopy

    from .importer import _clear_matrix_caches

    selected = (
        hashlib.sha256(Path(path).read_bytes()).hexdigest(),
        json.dumps(options, sort_keys=True),
    )
    applied = getattr(engine, "_vehicle_report", None)
    if applied:
        if applied["token"] == token and selected == engine._vehicle_selection:
            return deepcopy(applied)
        raise ValueError("Open a fresh TRAILS engine for another vehicle.")
    report, acts, flows, tech, bio, tds, bds = _prepare(engine, path, **options)
    if token != report["token"]:
        raise ValueError("Inputs changed. Review the timed inventory again.")
    if report["blockers"]:
        raise ValueError(" ".join(report["blockers"]))
    count = engine.A.shape[0]
    n = engine.A.shape[1] + len(acts)
    m = _flow_count(engine) + len(flows)
    a = _append(engine.A, (count, n, n), tech)
    b = _append(engine.B, (count, n, m), bio)
    engine._invalidate_calculation_results(close_inventory=True)
    engine.graph = None
    engine.A, engine.B = a, b
    engine.activity_indices = {
        k: {**v, **acts} for k, v in engine.activity_indices.items()
    }
    engine.biosphere_indices = {
        k: {**v, **flows} for k, v in engine.biosphere_indices.items()
    }
    engine.temporal_technosphere_exchanges.update(tds)
    engine.temporal_biosphere_exchanges.update(bds)
    _clear_matrix_caches(engine)
    engine._vehicle_report = deepcopy(report)
    engine._vehicle_selection = selected
    return report
