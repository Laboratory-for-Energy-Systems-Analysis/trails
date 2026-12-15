"""Public timed workbook import and end-to-end assessment checks."""

import json
import sys
from hashlib import sha256

import numpy as np
import openpyxl
import pytest

from trails import Trails

PROOF = {"source_version": "3.12", "system_model": "cutoff"}


@pytest.fixture(autouse=True)
def real_excel_reader(monkeypatch):
    # Earlier generic importer tests install a stub directly in sys.modules.
    for name in ("bw2io", "bw2io.importers", "bw2io.importers.excel"):
        if name in sys.modules and not hasattr(sys.modules[name], "__file__"):
            monkeypatch.delitem(sys.modules, name)


def seal(book):
    cell = book["Vehicle"]["A3"]
    meta = json.loads(cell.value)
    meta.pop("identity", None)
    checksum = sha256(json.dumps(meta, sort_keys=True).encode()).hexdigest()
    cell.value = json.dumps(dict(meta, identity=checksum))


def write_book(path, *, vehicle=True, weights="0.75,0.25", resolution="Y"):
    book = openpyxl.Workbook()
    sheet = book.active
    sheet.append(["Database", "Independent"])
    sheet.append([])
    assembly = [
        "battery electric vehicle, production",
        "GLO",
        "unit",
        "battery electric vehicle",
    ]
    transport = ["transport, independent", "GLO", "kilometer", "transport"]
    columns = [
        "name",
        "amount",
        "database",
        "reference product",
        "type",
        "location",
        "unit",
        "categories",
        "temporal_distribution",
        "date",
        "value",
        "resolution",
    ]
    for name, loc, unit, product in (assembly, transport):
        sheet.append(["Activity", name])
        sheet.append(["location", loc])
        sheet.append(["unit", unit])
        sheet.append(["reference product", product])
        sheet.append(["Exchanges"])
        sheet.append(columns)
        sheet.append([name, 1, "Independent", product, "production", loc, unit])
        if name == transport[0]:
            sheet.append(
                [
                    assembly[0],
                    0.01,
                    "Independent",
                    assembly[3],
                    "technosphere",
                    "GLO",
                    "unit",
                ]
            )
            sheet.append(
                [
                    "Carbon dioxide, fossil",
                    0.1,
                    "biosphere3",
                    None,
                    "biosphere",
                    None,
                    "kilogram",
                    "air::unspecified",
                    "relative",
                    "0,1",
                    "0.5,0.5",
                    "Y",
                ]
            )
        else:
            sheet.append(
                [
                    "Carbon dioxide, fossil",
                    -8,
                    "biosphere3",
                    None,
                    "biosphere",
                    None,
                    "kilogram",
                    "air::unspecified",
                    "relative",
                    "-2,17",
                    weights,
                    resolution,
                ]
            )
        sheet.append([])
    if vehicle:
        evidence = book.create_sheet("Vehicle")
        evidence.append(["skip"])
        evidence.append(["carculator-timed-v1"])
        events = [
            {
                "year": y,
                "stage": stage,
                "consumer": consumer,
                "supplier": ["Carbon dioxide, fossil", ["air"], "kilogram"],
                "amount": amount,
                "unit": "kilogram",
            }
            for y, stage, consumer, amount in [
                (2023, "manufacturing", assembly, -6),
                (2042, "replacement", assembly, -2),
                (2025, "use", transport, 5),
                (2026, "use", transport, 5),
            ]
        ]
        evidence.append(
            [
                json.dumps(
                    {
                        "version": 1,
                        "vehicle": "car",
                        "year": 2025,
                        "country": "GLO",
                        "identity": "test",
                        "unit": "vkm",
                        "service": 100,
                        "release": "3.12",
                        "distance": 100,
                        "assembly": assembly,
                        "transport": transport,
                        "events": events,
                        "electricity": {},
                    }
                )
            ]
        )
    if "Vehicle" in book.sheetnames:
        seal(book)
    book.save(path)
    return path


def test_relative_inventory(tmp_path, example_package):
    path = write_book(tmp_path / "relative.xlsx", vehicle=False)
    with Trails(example_package, cache_interpolation=False) as engine:
        engine.import_excel_inventory(path)
        profile = engine.temporal_biosphere_exchanges["2020", 0, 0]
        assert list(profile.offsets) == [-2, 17]
        assert list(profile.weights) == [0.75, 0.25]
        assert engine.B[engine.scenario_index["2025"], 0, 0] == -8


def test_vehicle_evidence(tmp_path):
    from trails.vehicle import read_vehicle, vehicle_grid

    path = write_book(tmp_path / "vehicle.xlsx")
    meta = read_vehicle(path)
    assert meta["year"] == 2025 and meta["service"] == 100
    assert vehicle_grid(meta, [2025, 2040]) == {
        "interpolation_start_year_offset": -2,
        "interpolation_end_year_offset": 2,
    }
    with pytest.raises(ValueError, match="timed"):
        read_vehicle(write_book(path, vehicle=False))


@pytest.mark.parametrize(
    "weights,resolution", [("0.3,0.3", "Y"), ("1", "Y"), ("0.75,0.25", "M")]
)
def test_reject_invalid_offsets(tmp_path, example_package, weights, resolution):
    path = write_book(
        tmp_path / "bad.xlsx", vehicle=False, weights=weights, resolution=resolution
    )
    with (
        Trails(example_package, cache_interpolation=False) as engine,
        pytest.raises(ValueError, match="whole years"),
    ):
        engine.import_excel_inventory(path)


def test_vehicle_isolated_and_repeatable(tmp_path, example_package):
    from trails.vehicle import import_vehicle, review_vehicle

    path = write_book(tmp_path / "vehicle.xlsx")
    with Trails(example_package, cache_interpolation=False) as engine:
        for index in engine.activity_indices.values():
            for i, unit in enumerate(("kilometer", "kilogram")):
                index[i] = dict(
                    name="transport, independent",
                    location="GLO",
                    unit=unit,
                    **{"reference product": "transport"},
                )
        before_a = engine.A.todense()
        before_b = engine.B.todense()

        def control():
            # An unrelated package demand for the identically named product.
            t = engine.scenario_index["2025"]
            a = engine.A[t].todense()
            demand = np.zeros(len(a))
            demand[0] = 1
            return np.linalg.solve(a.T, demand) @ engine.B[t].todense()

        original = control()
        with pytest.raises(ValueError, match="review_vehicle"):
            engine.import_excel_inventory(path)
        options = {"provenance": PROOF, "electricity": "premise", "methods": []}
        report = review_vehicle(engine, path, **options)
        assert report["blockers"] == []
        assert engine.A.shape == before_a.shape
        for _ in range(2):
            used = import_vehicle(engine, path, token=report["token"], **options)
            assert used["provider_index"] >= 17
            assert engine.A.shape[1] == 19
            np.testing.assert_array_equal(engine.A.todense()[:, :17, :17], before_a)
            np.testing.assert_array_equal(engine.B.todense()[:, :17], before_b)
            np.testing.assert_allclose(control(), original)
            for idx in engine.activity_indices.values():
                assert idx[0] == idx[used["provider_index"]]
                assert idx[1]["unit"] == "kilogram"


def test_calculate_timed_cohort(example_package, tmp_path):
    from trails import get_lcia_method_names
    from trails.vehicle import import_vehicle, review_vehicle

    path = write_book(tmp_path / "vehicle.xlsx")
    method = next(
        m
        for m in get_lcia_method_names("3.12")
        if m.startswith("CML v4.8 2016 - climate change -")
    )
    kwargs = {
        "provenance": PROOF,
        "electricity": "premise",
        "methods": [method],
        "amount": 100,
    }
    with Trails(example_package, cache_interpolation=False) as e:
        rev = review_vehicle(e, path, **kwargs)
        v = import_vehicle(e, path, token=rev["token"], **kwargs)
        e.temporal_routing(
            start_year=v["year"],
            start_act_idx=v["provider_index"],
            amount=100,
            adaptive_methods=[method],
            adaptive_use_cache=False,
            show_progress=False,
            attribute_to_roots=False,
        )
        e.lci(show_progress=False, attribute_to_roots=False)
        impacts = e.lcia(methods=[method], show_progress=False)
        for y, v in {2023: -6, 2025: 5, 2026: 5, 2042: -2}.items():
            assert float(impacts.sel(year=y).sum().data.todense()) == pytest.approx(v)
        assert float(impacts.sum().data.todense()) == pytest.approx(2)


def test_expired_review_and_coverage(example_package, tmp_path):
    from trails.vehicle import import_vehicle, review_vehicle

    path = write_book(tmp_path / "vehicle.xlsx")
    options = {"provenance": PROOF, "electricity": "premise", "methods": []}
    with Trails(example_package, cache_interpolation=False) as engine:
        engine.template_labels = ["2025", "2040"]
        engine.activity_indices = {
            y: engine.activity_indices["2020"] for y in engine.template_labels
        }
        engine.biosphere_indices = {
            y: engine.biosphere_indices["2020"] for y in engine.template_labels
        }
        rev = review_vehicle(engine, path, **options)
        assert rev["outside"] == [2023, 2042]
        assert rev["blockers"]
        approved = review_vehicle(engine, path, nearest=True, **options)
        assert not approved["blockers"]
        assert approved["dates"]["2023"] == [2025]
        assert approved["dates"]["2042"] == [2040]
        assert approved["dates"]["2026"] == [2025, 2040]
        with pytest.raises(ValueError, match="changed"):
            import_vehicle(
                engine, path, token=approved["token"], nearest=True, amount=2, **options
            )


def electricity_book(path):
    write_book(path)
    book = openpyxl.load_workbook(path)
    s = book.active
    root = ["supply", "GLO", "kilowatt hour", "electricity, low voltage"]
    gen = [
        [name, "GLO", "kilowatt hour", "electricity, high voltage"]
        for name in ("wind", "coal")
    ]
    s.append(
        [
            root[0],
            0.3,
            "Independent",
            root[3],
            "technosphere",
            "GLO",
            root[2],
            None,
            "relative",
            "0,1",
            "0.5,0.5",
            "Y",
        ]
    )
    s.append([])
    s.append(["Activity", root[0]])
    for k, v in zip(["location", "unit", "reference product"], root[1:]):
        s.append([k, v])
    s.append(["Exchanges"])
    s.append(
        ["name", "amount", "database", "reference product", "type", "location", "unit"]
    )
    s.append([root[0], 1, "Independent", root[3], "production", "GLO", root[2]])
    for n, x in enumerate(gen):
        s.append(
            [x[0], (0.275, 0.825)[n], "ecoinvent", x[3], "technosphere", "GLO", x[2]]
        )
    s.append(
        ["grid construction", 0.07, "ecoinvent", "grid", "technosphere", "GLO", "unit"]
    )
    meta = json.loads(book["Vehicle"]["A3"].value)
    for y in (2025, 2026):
        meta["events"].append(
            {
                "year": y,
                "stage": "use",
                "consumer": meta["transport"],
                "supplier": root,
                "amount": 15,
                "unit": root[2],
            }
        )
    meta["electricity"] = {
        "market": root,
        "suppliers": gen,
        "technologies": ["wind", "coal"],
        "annual": {
            str(y): [1.0, 0.0] if y <= 2025 else [0.0, 1.0] for y in range(2023, 2043)
        },
        "fixed": [0.25, 0.75],
        "loss": 1.1,
    }
    book["Vehicle"]["A3"] = json.dumps(meta)
    if "Vehicle" in book.sheetnames:
        seal(book)
    book.save(path)
    return path


@pytest.fixture
def electricity_engine(example_package):
    with Trails(example_package, cache_interpolation=False) as e:
        for indices in e.activity_indices.values():
            for idx, name, product, unit in [
                (5, "wind", "electricity, high voltage", "kilowatt hour"),
                (7, "coal", "electricity, high voltage", "kilowatt hour"),
                (
                    1,
                    "market for electricity, low voltage",
                    "electricity, low voltage",
                    "kilowatt hour",
                ),
                (6, "grid construction", "grid", "unit"),
            ]:
                indices[idx] = dict(
                    name=name,
                    location="GLO",
                    unit=unit,
                    **{"reference product": product},
                )
        yield e


@pytest.mark.parametrize("policy", ["premise", "annual", "fixed"])
def test_generation_mix(tmp_path, electricity_engine, policy):
    from trails.vehicle import import_vehicle, review_vehicle

    engine = electricity_engine
    path = electricity_book(tmp_path / "grid.xlsx")
    kw = {"provenance": PROOF, "electricity": policy, "methods": []}
    report = review_vehicle(engine, path, **kw)
    assert not report["blockers"]
    r = import_vehicle(engine, path, token=report["token"], **kw)
    root = r["provider_index"]
    market = 19
    for year in [2025, 2026]:
        a = engine.A[engine.scenario_index[str(year)]].todense()
        assert a[root, market] == pytest.approx(-0.3)
        supply = a[market]
        if policy == "premise":
            assert supply[1] == -1 and supply[5] == supply[7] == supply[6] == 0
        else:
            assert supply[6] == pytest.approx(-0.07)
            assert supply[1] == 0
            wind = 0.25 if policy == "fixed" else int(year == 2025)
            assert supply[5] == pytest.approx(-1.1 * wind)
            assert supply[7] == pytest.approx(-1.1 * (1 - wind))


def test_characterization_coverage(tmp_path, example_package, monkeypatch):
    import xarray as xr

    from trails.vehicle import inventory_coverage, review_vehicle

    method_file = tmp_path / "methods.json"
    method_file.write_text(
        json.dumps(
            [
                {
                    "name": ["zero"],
                    "exchanges": [
                        {
                            "name": "Carbon dioxide, fossil",
                            "categories": ["air"],
                            "amount": 0,
                        }
                    ],
                },
                {"name": ["absent"], "exchanges": []},
            ]
        )
    )
    monkeypatch.setenv("TRAILS_LCIA_EI312_JSON", str(method_file))
    path = write_book(tmp_path / "vehicle.xlsx")
    with Trails(example_package, cache_interpolation=False) as engine:
        review = review_vehicle(
            engine, path, electricity="premise", methods=["zero", "absent"]
        )
        assert review["coverage"]["zero"]["matched"] == 1
        assert review["blockers"] and "absent" in str(review["blockers"])
        array = xr.DataArray(
            [[1, 2], [2, -7]],
            dims=["flow", "year"],
            coords={"flow": [0, 1], "year": [2025, 2026]},
        )
        result = inventory_coverage(engine, array, ["zero"])["zero"]
        assert result["matched"] == 1 and result["unmatched"][0]["amount"] == -5
        with pytest.raises(ValueError, match="absent"):
            inventory_coverage(engine, array, ["absent"])


def test_provider_missing_at_one_date(tmp_path, electricity_engine):
    from trails.vehicle import import_vehicle, review_vehicle

    engine = electricity_engine
    path = electricity_book(tmp_path / "grid.xlsx")
    opts = {"provenance": PROOF, "electricity": "fixed", "methods": []}
    engine.activity_indices["2050"] = dict(engine.activity_indices["2050"])
    del engine.activity_indices["2050"][5]
    report = review_vehicle(engine, path, **opts)
    assert report["blockers"]
    (issue,) = report["issues"]
    assert issue["expected"]["name"] == "wind" and issue["years"] == [2050]
    assert {candidate["index"] for candidate in issue["candidates"]} == {7}
    with pytest.raises(ValueError, match="changed"):
        import_vehicle(
            engine, path, token=report["token"], replacements={issue["key"]: 7}, **opts
        )
    approved = review_vehicle(engine, path, replacements={issue["key"]: 7}, **opts)
    assert not approved["blockers"]


def test_tampered_schedule(tmp_path):
    from trails.vehicle import read_vehicle

    path = write_book(tmp_path / "vehicle.xlsx")
    book = openpyxl.load_workbook(path)
    meta = json.loads(book["Vehicle"]["A3"].value)
    meta["service"] = 200
    book["Vehicle"]["A3"] = json.dumps(meta)
    book.save(path)
    with pytest.raises(ValueError, match="evidence"):
        read_vehicle(path)


def test_reject_changed_applied_policy(tmp_path, electricity_engine):
    from trails.vehicle import import_vehicle, review_vehicle

    path = electricity_book(tmp_path / "vehicle.xlsx")
    opts = {"provenance": PROOF, "electricity": "premise", "methods": []}
    r = review_vehicle(electricity_engine, path, **opts)
    import_vehicle(electricity_engine, path, token=r["token"], **opts)
    with pytest.raises(ValueError, match="fresh"):
        import_vehicle(
            electricity_engine, path, token=r["token"], electricity="annual", methods=[]
        )


def test_flow_unit_conflict(tmp_path, example_package):
    from trails.vehicle import review_vehicle

    path = write_book(tmp_path / "vehicle.xlsx")
    with Trails(example_package, cache_interpolation=False) as e:
        for idx in e.biosphere_indices.values():
            idx[0] = {**idx[0], "unit": "gram"}
        with pytest.raises(ValueError, match="unit"):
            review_vehicle(e, path, electricity="premise", methods=[])


def test_assembly_timing_survives_adaptive_screening(example_package, tmp_path):
    from trails import get_lcia_method_names
    from trails.vehicle import import_vehicle, review_vehicle

    path = write_book(tmp_path / "vehicle.xlsx")
    book = openpyxl.load_workbook(path)
    s = book.active
    s.insert_rows(10)
    for idx, value in enumerate(
        [
            "gasoline production",
            1,
            "ecoinvent",
            "gasoline",
            "technosphere",
            "GLO",
            "kilogram",
            None,
            "relative",
            "-2",
            "1",
            "Y",
        ],
        1,
    ):
        s.cell(10, idx).value = value
    meta = json.loads(book["Vehicle"]["A3"].value)
    meta["events"].append(
        {
            "year": 2023,
            "stage": "manufacturing",
            "consumer": meta["assembly"],
            "supplier": ["gasoline production", "GLO", "kilogram", "gasoline"],
            "unit": "kilogram",
            "amount": 1,
        }
    )
    book["Vehicle"]["A3"] = json.dumps(meta)
    seal(book)
    book.save(path)
    method = next(
        m
        for m in get_lcia_method_names("3.12")
        if m.startswith("CML v4.8 2016 - climate change -")
    )
    kw = {
        "provenance": PROOF,
        "electricity": "premise",
        "methods": [method],
        "amount": 100,
    }
    with Trails(example_package, cache_interpolation=False) as e:
        rev = review_vehicle(e, path, **kw)
        v = import_vehicle(e, path, token=rev["token"], **kw)
        e.temporal_routing(
            start_year=v["year"],
            start_act_idx=v["provider_index"],
            amount=100,
            adaptive_methods=[method],
            adaptive_relative_score_cutoff=100,
            adaptive_use_cache=False,
            show_progress=False,
            attribute_to_roots=False,
        )
        assert any(
            row["act_idx"] == 11 and row["year"] == 2023
            for _, row in e.graph.nodes(data=True)
        )


def test_reserved_flow_indices_are_preserved(example_package, tmp_path):
    from trails.vehicle import import_vehicle, review_vehicle

    path = write_book(tmp_path / "vehicle.xlsx")
    kw = {"provenance": PROOF, "electricity": "premise", "methods": []}
    with Trails(example_package, cache_interpolation=False) as engine:
        for indices in engine.biosphere_indices.values():
            indices[2] = dict(indices[0], name="Unused trailing flow")
        review = review_vehicle(engine, path, **kw)
        import_vehicle(engine, path, token=review["token"], **kw)
        assert engine.B.shape[2] == 3
        assert engine.biosphere_indices["2020"][2]["name"] == "Unused trailing flow"


def test_inconsistent_generation_evidence(tmp_path, electricity_engine):
    from trails.vehicle import review_vehicle

    path = electricity_book(tmp_path / "electricity.xlsx")
    book = openpyxl.load_workbook(path)
    for row in book.active:
        if row[0].value == "wind":
            row[1].value = 1
    book.save(path)
    report = review_vehicle(electricity_engine, path, electricity="fixed", methods=[])
    assert "generator" in report["available"]["fixed"]
    assert report["blockers"]


def test_missing_annual_mix_is_not_reconstructed(tmp_path, electricity_engine):
    from trails.vehicle import review_vehicle

    path = electricity_book(tmp_path / "electricity.xlsx")
    book = openpyxl.load_workbook(path)
    meta = json.loads(book["Vehicle"]["A3"].value)
    meta["electricity"]["annual"].pop("2025")
    book["Vehicle"]["A3"] = json.dumps(meta)
    seal(book)
    book.save(path)
    report = review_vehicle(electricity_engine, path, electricity="annual", methods=[])
    assert report["available"]["annual"] and not report["available"]["fixed"]
    assert report["blockers"]


def test_reject_merging_incompatible_timing(tmp_path, example_package):
    from trails.vehicle import review_vehicle

    path = write_book(tmp_path / "vehicle.xlsx")
    book = openpyxl.load_workbook(path)
    # A second independently timed exchange points to the same matrix entry.
    sheet = book.active
    row = list(sheet.iter_rows(values_only=True))[-1]
    assert row[0] == "Carbon dioxide, fossil"
    sheet.append([row[0], 0.05, *row[2:9], "0", "1", "Y"])
    meta = json.loads(book["Vehicle"]["A3"].value)
    meta["events"][2]["amount"] += 5
    book["Vehicle"]["A3"] = json.dumps(meta)
    seal(book)
    book.save(path)
    with Trails(example_package, cache_interpolation=False) as e:
        review = review_vehicle(e, path, electricity="premise", methods=[])
        assert "timing" in str(review["blockers"])


def test_provider_ambiguous_on_one_date(tmp_path, electricity_engine):
    from trails.vehicle import review_vehicle

    path = electricity_book(tmp_path / "grid.xlsx")
    indices = electricity_engine.activity_indices
    indices["2050"] = dict(indices["2050"])
    indices["2050"][9] = dict(indices["2050"][5])
    opts = {"provenance": PROOF, "electricity": "fixed", "methods": []}
    review = review_vehicle(electricity_engine, path, **opts)
    assert review["blockers"]
    (issue,) = review["issues"]
    assert issue["years"] == [2050]
    reviewed = review_vehicle(
        electricity_engine, path, replacements={issue["key"]: 5}, **opts
    )
    assert reviewed["blockers"]
    for i in indices.values():
        i[5] = dict(i[5], code="wind01")
    indices["2050"][9] = dict(indices["2050"][9], code="wind02")
    review = review_vehicle(electricity_engine, path, **opts)
    (issue,) = review["issues"]
    assert "wind01" in {row.get("code") for row in issue["candidates"]}
    approved = review_vehicle(
        electricity_engine, path, replacements={issue["key"]: 5}, **opts
    )
    assert not approved["blockers"]


def test_nested_delivered_energy_by_year(tmp_path, electricity_engine):
    from trails.vehicle import import_vehicle, review_vehicle

    path = electricity_book(tmp_path / "compression.xlsx")
    book = openpyxl.load_workbook(path)
    sheet = book.active
    compressor = ["compression", "GLO", "kilogram", "hydrogen"]
    for row in sheet:
        if row[0].value == "supply" and row[4].value == "technosphere":
            row[0].value, row[6].value, row[3].value = (
                compressor[0],
                compressor[2],
                compressor[3],
            )
    sheet.append([])
    sheet.append(["Activity", compressor[0]])
    for k, v in zip(["location", "unit", "reference product"], compressor[1:]):
        sheet.append([k, v])
    sheet.append(["Exchanges"])
    sheet.append(
        ["name", "amount", "database", "reference product", "type", "location", "unit"]
    )
    sheet.append(
        ["compression", 2, "Independent", "hydrogen", "production", "GLO", "kilogram"]
    )
    sheet.append(
        [
            "supply",
            6,
            "Independent",
            "electricity, low voltage",
            "technosphere",
            "GLO",
            "kilowatt hour",
        ]
    )
    meta = json.loads(book["Vehicle"]["A3"].value)
    for event in meta["events"][-2:]:
        event.update(supplier=compressor, unit=compressor[2])
    book["Vehicle"]["A3"] = json.dumps(meta)
    seal(book)
    book.save(path)
    opts = {"provenance": PROOF, "electricity": "annual", "methods": [], "amount": 2}
    r = review_vehicle(electricity_engine, path, **opts)
    used = import_vehicle(electricity_engine, path, token=r["token"], **opts)
    # 0.15 kg annually per vkm × 2 vkm × (6 kWh / 2 kg), before grid losses.
    assert (
        r["delivered"] == used["delivered"] == pytest.approx({"2025": 0.9, "2026": 0.9})
    )


def test_provider_needed_only_for_use(tmp_path, electricity_engine):
    from trails.vehicle import review_vehicle

    path = electricity_book(tmp_path / "e.xlsx")
    e = electricity_engine
    e.template_labels = ["2020", "2030", "2050"]
    for x in [e.activity_indices, e.biosphere_indices]:
        x["2030"] = dict(x["2020"])
    del e.activity_indices["2050"][5]
    rev = review_vehicle(e, path, electricity="fixed", methods=[], provenance=PROOF)
    assert not rev["blockers"]
    wind = next(x for x in rev["resolved"] if x["expected"]["name"] == "wind")
    assert wind["years"] == [2020, 2030]
    assert wind["sources"][0]["events"] == [2025, 2026]


def test_require_evidence(tmp_path, electricity_engine):
    from trails.vehicle import review_vehicle

    path = electricity_book(tmp_path / "e.xlsx")
    opts = {"methods": [], "electricity": "premise"}
    engine = electricity_engine
    assert review_vehicle(engine, path, **opts)["blockers"]
    from types import SimpleNamespace

    engine.package = SimpleNamespace(
        descriptor={"ecoinvent_version": "3.12", "system_model": "cutoff"}
    )
    assert not review_vehicle(engine, path, **opts)["blockers"]
    engine.package.descriptor["system_model"] = "consequential"
    assert review_vehicle(engine, path, provenance=PROOF, **opts)["blockers"]
    engine.package.descriptor.update(system_model="cutoff", ecoinvent_version="3.11")
    assert review_vehicle(engine, path, provenance=PROOF, **opts)["blockers"]


def test_original_foreground_digest(tmp_path, electricity_engine):
    from trails.vehicle import review_vehicle

    path = electricity_book(tmp_path / "e.xlsx")

    def check(policy):
        return review_vehicle(
            electricity_engine, path, electricity=policy, methods=[], provenance=PROOF
        )

    digest = check("premise")["foregroundDigest"]
    book = openpyxl.load_workbook(path)
    book.save(path)
    assert digest == check("fixed")["foregroundDigest"]
    for row in book.active:
        if row[0].value == "grid construction":
            row[1].value = 2
    book.save(path)
    assert check("premise")["foregroundDigest"] != digest
    meta = json.loads(book["Vehicle"]["A3"].value)
    meta["electricity"] = {}
    book["Vehicle"]["A3"] = json.dumps(meta)
    seal(book)
    book.save(path)
    assert check("premise")["blockers"]
