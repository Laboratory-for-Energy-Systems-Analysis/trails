User Guide
==========

This guide covers the main workflows in TRAILS: loading data packages, running
temporal LCA, and interpreting results.

Data packages
-------------

TRAILS expects a Frictionless data package (``datapackage.json``) with
scenario-indexed technosphere and biosphere matrices plus index metadata.
Packages produced by ``premise`` are supported out of the box.

Key components include:

* **Technosphere matrix** (``A``): exchanges between activities/products
* **Biosphere matrix** (``B``): biosphere flows per activity
* **Activity indices**: metadata for activities (name, location, unit)
* **Biosphere indices**: metadata for flows (name, compartment, unit)
* **Temporal exchanges** (optional): distribution metadata for delayed flows

Construction timing
~~~~~~~~~~~~~~~~~~~

Data packages can add a ``construction_timing`` column to ``A_matrix.csv``.
Use ``dated`` with explicit empirical offsets and weights to assign a build
year to a construction exchange. Use ``pass_through`` on a supplier link to
carry that build year forward, and ``zero_fleet`` to mark a snapshot with an
explicitly empty fleet.

Annual interpolation blends construction weights by calendar build year.
TRAILS retains build years through the year of use and normalizes the
remaining weights. When one snapshot has an explicitly empty fleet, TRAILS
uses the available build years from the other snapshot. If the interpolated
matrix has construction demand before the first available build year, TRAILS
assigns that construction to the year of use.

Loading TRAILS
--------------

.. code-block:: python

    from datapackage import Package
    from trails import Trails, get_lcia_method_names

    package = Package("path/to/datapackage.json")
    EI_VERSION = "3.12"
    method = get_lcia_method_names(ei_version=EI_VERSION)[0]

    # interpolate_annual=True expands scenario slices to annual resolution.
    # Default annual bounds are [min_year-1, max_year+1].
    trails = Trails(
        package,
        interpolate_annual=True,
        ei_version=EI_VERSION,
    )

    # Optional: widen interpolation bounds for endpoint duplication
    # trails = Trails(
    #     package,
    #     interpolate_annual=True,
    #     interpolation_start_year_offset=-20,
    #     interpolation_end_year_offset=20,
    #     ei_version=EI_VERSION,
    # )

After initialization, you can access scenario labels and metadata:

.. code-block:: python

    print(trails.scenario_labels)
    activity_indices = next(iter(trails.activity_indices.values()))
    print(list(activity_indices.items())[:5])

Interpolation boundary behavior:

* Between provided inventory years, TRAILS uses linear interpolation.
* Before the earliest year and after the latest year, TRAILS duplicates the
  nearest endpoint year according to
  ``interpolation_start_year_offset`` / ``interpolation_end_year_offset``.

Selecting activities
--------------------

Activities are referenced by integer indices from the metadata. A typical
workflow is to select an activity and store the index for repeated calls:

.. code-block:: python

    activity_indices = next(iter(trails.activity_indices.values()))
    start_act_idx = next(iter(activity_indices.keys()))

For real data packages, ``search_activity`` is usually more convenient. Name,
reference-product, and location filters can be used independently or together;
when combined, all filters must match:

.. code-block:: python

    from trails import search_activity

    matches = search_activity(
        trails,
        name="electricity production",
        reference_product="electricity, high voltage",
        location="CH",
    )
    print(matches)

Matching is case-insensitive and uses substrings by default. Use
``match="exact"`` for exact matching and ``scenario_label="2030"`` to restrict
the search to one scenario metadata slice. ``query`` is a positional alias for
``name``. Biosphere searches use ``kind="biosphere"`` and do not accept
reference-product or location filters.

Running temporal LCA
--------------------

The primary workflow follows bw2calc: build the routing graph, calculate one
temporal inventory with ``lci()``, and characterize it with one or more
``lcia()`` calls.

.. code-block:: python

    # Run temporal routing (builds the traversal graph).
    # By default this uses adaptive routing with a relative cutoff of 1e-4.
    trails.temporal_routing(
        start_year=2030,
        start_act_idx=start_act_idx,
        amount=1.0,
        min_amount=1e-18,
        show_progress=True,
        debug=False,
        attribute_to_roots=True,
        adaptive_methods=[method],
    )

    # Build and retain the uncharacterized temporal inventory
    trails.lci(
        solver_mode="iterative",
        iterative_rtol=1e-3,
    )

    # Characterize without rerunning the linear systems
    scores = trails.lcia(methods=[method])

Constructor ``methods`` are optional defaults for ``lcia()``. Call-level
methods override them. Adaptive routing methods are configured independently
with ``adaptive_methods``.

For large root-attributed direct or iterative calculations,
``inventory_backend="auto"`` selects factorized storage when the predicted
eager allocation exceeds ``inventory_memory_budget`` (256 MiB by default).
Small calculations remain eager COO; other large calculations dynamically
promote to disk-backed sparse Dask blocks. The public results remain
``xarray.DataArray`` objects with the same dimensions and coordinates. TRAILS'
FaIR, EDGES, and plotting helpers process the lazy storage sequentially.

Use ``inventory_backend="chunked"`` to force this representation or
``inventory_backend="coo"`` to request the legacy eager form; an unsafe eager
request raises before allocation. ``inventory_store`` selects a user-managed
backing directory. Otherwise, call ``trails.close()`` to remove the managed
temporary store. Guarded ``materialize_inventory()`` and
``materialize_characterized_inventory()`` helpers are available when an eager
COO is genuinely required.

The automatically selected factorized backend writes annual activity-by-root
supply matrices and keeps ordinary biosphere multiplication lazy. Ported
temporal exchanges are stored as compact offset/weight kernels and applied
lazily as well. Only matrix-sourced temporal exchanges and direct biosphere
corrections use the explicit chunked sparse store. Set
``inventory_backend="factorized"`` to force this backend regardless of the
size estimate.

Adaptive score-potential routing
--------------------------------

For deep temporalized systems, a fixed ``max_depth`` can expand many branches
whose eventual contribution is negligible. Adaptive routing lets TRAILS use
static LCIA activity scores as a screening estimate before deciding whether a
child branch should be routed explicitly. When ``max_depth`` is omitted and
explicit regular ``adaptive_methods`` are supplied, TRAILS uses
``max_depth=None`` and ``adaptive_relative_score_cutoff=1e-4``.

.. code-block:: python

    trails.temporal_routing(
        start_year=2030,
        start_act_idx=start_act_idx,
        amount=1.0,
        max_depth=None,
        min_amount=1e-18,
        adaptive_methods=[method],
        adaptive_relative_score_cutoff=1e-4,
        adaptive_min_depth=1,
    )
    trails.lci()
    trails.lcia(methods=[method])

The relative cutoff is multiplied by the functional unit's static score
potential. In the example above, branches are stopped once their estimated
static potential is at most ``1e-4`` of the functional unit potential.

Routing modes
~~~~~~~~~~~~~

There are four common routing configurations:

**1. Default adaptive routing**
    Use this for normal regular-LCIA workflows. ``temporal_routing()`` defaults
    to ``max_depth=None`` and ``adaptive_relative_score_cutoff=1e-4`` when
    explicit regular ``adaptive_methods`` are supplied.

    .. code-block:: python

        trails.temporal_routing(
            start_year=2030,
            start_act_idx=start_act_idx,
            adaptive_methods=[method],
        )

**2. Adaptive routing with another relative cutoff**
    Use a smaller value for stricter routing and a larger value for looser
    routing.

    .. code-block:: python

        trails.temporal_routing(
            start_year=2030,
            start_act_idx=start_act_idx,
            adaptive_methods=[method],
            adaptive_relative_score_cutoff=1e-5,
        )

**3. Adaptive routing with a hard depth cap**
    Use this when branches should be pruned by score potential but never routed
    beyond a fixed graph depth.

    .. code-block:: python

        trails.temporal_routing(
            start_year=2030,
            start_act_idx=start_act_idx,
            max_depth=5,
            adaptive_methods=[method],
            adaptive_relative_score_cutoff=1e-4,
        )

**4. Fixed-depth routing**
    Use this when you want the older depth-based behavior. Passing an integer
    ``max_depth`` without an adaptive relative cutoff disables adaptive pruning.

    .. code-block:: python

        trails.temporal_routing(
            start_year=2030,
            start_act_idx=start_act_idx,
            max_depth=3,
        )

Important behavior:

* Adaptive pruning only changes graph expansion. Stopped branches are stored as
  frontier demands and still enter the year-wise matrix solve in ``lci()``.
* Passing an integer ``max_depth`` without an adaptive cutoff selects
  fixed-depth routing. You can also combine an adaptive relative cutoff with a
  finite ``max_depth`` to keep a hard cap.
* Adaptive routing uses explicit regular ``adaptive_methods``. EDGES methods
  cannot currently be used for adaptive screening.
* Static activity scores are cached by default. Set
  ``adaptive_use_cache=False`` for tests or diagnostics that should recompute
  the screening intensities.
* For multi-method screening, TRAILS uses the maximum absolute potential across
  the selected methods, so a branch is retained if it is relevant for any
  screening indicator.

Importing Excel inventories
---------------------------

You can import user-provided inventories from Excel using ``bw2io``. When you
omit ``year`` and ``scenario_label``, the exchanges are applied to all template
years and interpolated across annual years.

.. code-block:: python

    from trails import Trails

    trails = Trails(package)
    trails.import_excel_inventory("path/to/inventory.xlsx")

    # Target a single scenario slice instead
    trails.import_excel_inventory("path/to/inventory.xlsx", year=2020)

The method modifies the ``Trails`` instance and returns ``None``. Import counts
and target scenario indices are available afterward in
``trails.import_diagnostics``.

Timed carculator vehicles
~~~~~~~~~~~~~~~~~~~~~~~~~

Select one vehicle configuration and first operating year in carculator.
Export a timed Brightway Excel workbook. An ordinary static workbook lacks
the schedule needed for this assessment. The vehicle importer keeps the
transport service, assembly and supporting activities separate from existing
package providers, even when their names match.

Use a fresh TRAILS instance with one verified Premise trajectory. Check the
source ecoinvent release and system model against the vehicle export before
running. If the package descriptor omits these fields, supply ``provenance``
from the verified build record. The example uses the source version and
system model from that record. A conflicting declaration blocks import.
Supply the actual source inventory years in ``years``. The grid can
extend beyond them to retain event dates. Review any such dates and choose
a wider package or explicitly accept the nearest background with
``nearest=True``.

.. code-block:: python

    from trails import Trails
    from trails.vehicle import (
        import_vehicle, inventory_coverage, read_vehicle, review_vehicle, vehicle_grid
    )

    path = "vehicle.xlsx"
    cohort = read_vehicle(path)
    options = dict(
        amount=1, electricity="premise", methods=[method],
        provenance={"source_version": release, "system_model": system_model},
    )
    with Trails(package, ei_version=release, **vehicle_grid(cohort, years)) as engine:
        review = review_vehicle(engine, path, **options)
        if review["blockers"]:
            raise ValueError(review["blockers"], review["issues"])
        run = import_vehicle(engine, path, token=review["token"], **options)
        engine.temporal_routing(
            start_year=run["year"], start_act_idx=run["provider_index"],
            amount=run["amount"], adaptive_methods=[method],
            adaptive_use_cache=False, attribute_to_roots=False,
        )
        inventory = engine.lci(attribute_to_roots=False)
        scores = engine.lcia(methods=[method])
        coverage = inventory_coverage(engine, inventory.sum("activity"), [method])

The amount uses the exported service unit. For a whole vehicle, request
``cohort["service"]``. Choose ``premise`` for the package's low-voltage
electricity market, ``annual`` for carculator's yearly generation shares, or
``fixed`` for the original lifetime-average mix. Both carculator options use
the dated suppliers in the package. A missing annual series cannot be
reconstructed from an average. Inspect ``run["delivered"]`` for the
electricity delivered to the vehicle foreground in each demand year, in
kWh before grid losses. This includes electricity for fuel preparation
and compression.

Inspect ``issues`` for unresolved providers. Each entry lists the supporting
activities that need the supplier and the event years involved. Check the
provider name, product, unit, geography and code where available. Indistinguishable
candidates require a corrected package. Pass approved choices as a
``replacements`` mapping from issue keys to candidate indices. Repeat review
when changing any choice. The ``foregroundDigest`` identifies the original
exchanges and their timing before the electricity choice is applied. The review
checks direct vehicle emissions. After the calculation, inspect
``inventory_coverage`` for uncharacterized flows in the full inventory,
including upstream emissions. Impact years can differ from vehicle event
years.

Example inventory: ``examples/lci-pass_cars.xlsx``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This file demonstrates the ``bw2io`` Excel format that TRAILS expects:

* **Activity section** (top of the sheet): key/value pairs that define the
  activity being imported.
* **Exchanges section** (table starting after the ``Exchanges`` row): each row
  is an exchange linked to the activity.

Activity section fields (column A = field name, column B = value):

* ``Activity``: activity name (string).
* ``reference product``: reference product (string).
* ``location``: location code (string).
* ``unit``: activity unit (string).
* Additional fields (e.g., ``lifetime [km]``, ``average age [year]``) are
  allowed and preserved as metadata.

Exchange table columns (from the header row):

* ``name``: exchange name (string).
* ``amount``: base exchange amount (float). Used when no year-specific columns
  are provided.
* **Year-specific columns** (e.g., ``2020``, ``2040``, ``2060``):
  optional numeric columns used as **year-specific amounts**. TRAILS writes
  these values into the corresponding years in the A/B matrices and then
  linearly interpolates between them for intermediate years. For years outside
  the provided range, the nearest endpoint value is used (clamped).
* ``location``: exchange location (string). Required for technosphere/production
  linking.
* ``categories``: biosphere categories (tuple or ``compartment/subcompartment``).
* ``unit``: exchange unit (string).
* ``type``: exchange type: ``production``, ``technosphere``, or ``biosphere``.
* ``reference product``: required for technosphere/production exchanges.
* ``temporal_distribution``: integer code for the temporal distribution.
* ``temporal_loc``: location parameter (mean/median/mode depending on distribution).
* ``temporal_scale``: scale parameter (e.g., stddev/sigma).
* ``temporal_min`` / ``temporal_max``: integer offsets defining the support.
* ``temporal_offsets``: JSON list of integer offsets (used by discrete empirical).
* ``temporal_weights``: JSON list of pulse weights (used by discrete empirical).
* ``temporal_amount_source``: either ``port`` or ``matrix``:
  ``port`` applies the **ported exchange amount** over time; ``matrix`` uses
  the **matrix-stored values** in other years.
* ``comment``: optional notes.

TRAILS-specific temporal fields
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The temporal columns correspond directly to ``TemporalExchange``:

* ``temporal_distribution``: distribution code (1=discrete, 2=lognormal,
  3=normal, 4=uniform, 5=triangular, 6=discrete empirical).
* ``temporal_loc`` and ``temporal_scale``: distribution parameters.
* ``temporal_min`` and ``temporal_max``: inclusive integer offsets.
* ``temporal_offsets`` and ``temporal_weights``:
  JSON-list pulse definitions for ``distribution=6``. Example:
  ``[0, 5, 12]`` and ``[0.5, 0.3, 0.2]``.
* ``temporal_amount_source``:
  - ``port``: uses the exchange amount for all years (ported value).
  - ``matrix``: uses the matrix values for the selected years.

Temporal distributions
----------------------

Temporal distributions control how exchanges are spread across impact years.
In the main temporal workflow, ``temporal_routing`` and ``lci`` use temporal
exchange distributions by default:

.. code-block:: python

    trails.temporal_routing(
        start_year=2030,
        start_act_idx=start_act_idx,
        min_amount=1e-18,
        adaptive_methods=[method],
    )
    trails.lci()
    trails.lcia(methods=[method])

For a non-temporal baseline in a single year, use ``trails.static_lca(...)``:

.. code-block:: python

    trails.static_lca(
        year=2030,
        act_idx=start_act_idx,
        methods=[method],
        amount=1.0,
    )
    static_scores = trails.static_score

``static_lca()`` updates ``trails.static_score`` and returns ``None``. With
multiple methods, scores follow the requested method order. If a temporal
inventory and characterized inventory already exist, the static calculation
restores them before returning.

Plotting results
----------------

Use ``plot_temporal_scores`` to visualize the time series and contribution by
first-level suppliers:

.. code-block:: python

    from trails import plot_temporal_scores

    fig = plot_temporal_scores(
        trails,
        method_label=method,
        stacked=True,
        show_cumulative_axis=True,
    )
    fig.show()

Use ``plot_adaptive_sankey`` to inspect the explicit graph created by adaptive
``temporal_routing``:

.. code-block:: python

    from trails import plot_adaptive_sankey

    fig = plot_adaptive_sankey(
        trails,
        method=method,
        branch_visual_cutoff=0.001,
        max_sankey_links=0,
        output_path="adaptive_sankey.html",
    )
    fig.show()

The Sankey links represent routed graph edges weighted by the child node's
adaptive score potential. Nodes are placed by routing depth and year, labels
are shown on hover, and optional right/bottom density panels summarize impact
density over time and depth. Matrix-solved frontier demands remain part of the
final LCA results, but only explicitly routed edges are displayed in the
Sankey.

The same helper is available on a ``Trails`` instance:

.. code-block:: python

    fig = trails.plot_adaptive_sankey(method=method)

Interpreting outputs
--------------------

Impact time series are available from ``trails.scores`` after ``lcia()``.
``trails.inventory`` is available after ``lci()``, and regular LCIA also exposes
``trails.characterized_inventory``.

Troubleshooting and diagnostics
-------------------------------

* If a requested year is not available in the data package, TRAILS will snap to
  the nearest available year and emit a warning.
* Set ``debug=True`` to enable detailed logging and retain additional
  diagnostics on the Trails instance.
* Advanced performance tuning:

  - For FaIR perturbation parallelism, use
    ``run_fair_delta_rf(..., per_species_workers=<int>)``.
  - For TD biosphere accumulation buffering, set
    ``trails._bio_inventory_flush_nnz`` before calling ``lci``.
    Default is ``2_000_000``. This is an advanced/private knob.


FaIR_ radiative forcing
-----------------------

TRAILS integrates with the FaIR_ climate model to convert time-resolved
inventories into radiative forcing and temperature anomalies. The workflow runs
a baseline FaIR_ scenario from the bundled REMIND/FaIR_ emissions data, then
performs per-species perturbation runs derived from the Trails inventory.
Positive and negative emissions are treated separately to preserve long-lived
CO2 tails for both uptake and release. Results are allocated to root activities
using cumulative signed emissions for each (flow, root) pair, and summarized
across all FaIR_ configurations as quantiles (2.5, 25, 50, 75, 97.5).

.. _FaIR: https://github.com/OMS-NetZero/FAIR

.. code-block:: python

    from trails.fair_rf import run_fair_delta_rf

    # Ensure an inventory with root attribution is available
    trails.lci()

    rf = run_fair_delta_rf(
        trails,
        scenario="REMIND|SSP2-PkBudg650",
        # defaults shown explicitly:
        per_species_runs=True,
        per_species_workers=None,  # auto: up to 2 optimized workers, otherwise 4
    )

The outputs are stored on:

* ``trails.instant_radiative_forcing`` with dims ``(quantile, year, flow, root activity)``
* ``trails.delta_temperature`` with dims ``(quantile, year, flow, root activity)``

Notes:

* ``run_fair_delta_rf`` requires ``trails.inventory`` with a
  ``root activity`` dimension. Run ``lci()`` first.
* ``scenario`` must match a scenario label present in the emissions CSV used by
  ``run_fair_delta_rf``.
* If ``config_name`` and ``config_names`` are omitted, TRAILS evaluates all
  available FaIR configurations and stores quantiles across the ensemble.

The optimized per-species path introduced in 1.1.1 applies across LCA
inventories and scenarios. Selection depends on model settings and
perturbation timing. State reuse and species compaction require FaIR
2.2.4, a non-prescribed temperature, the ``leach2021`` methane method,
and no inverse greenhouse-gas calculation or EESC coupling. Other
versions and unsupported configurations retain the full calculation path.
Perturbations beginning before the shared checkpoint retain their full
historical simulation.

Automatic parallelism uses up to two workers for this optimized path
and up to four otherwise, also limited by CPU count and the number of
perturbations. Set ``per_species_workers`` explicitly to override this
selection. The configured ensemble, output years, signed emissions and
removals, and flow/root attribution are preserved. The reported DACCS
benchmark speedup is specific to that workload; other cases can benefit
by different amounts.

Visualization helpers default to the 50th quantile:

.. code-block:: python

    from trails import plot_rf, plot_temp

    plot_rf(trails, year_range=(2000, 2100))
    plot_temp(trails, year_range=(2000, 2100))

Fixed-window CO2 pulse equivalents
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``run_fair_co2_pulse_equivalents`` expresses the integrated radiative forcing
and temperature response of the full temporal inventory as the mass of a known
CO2 pulse in the same background scenario. It runs the baseline, the baseline
plus the inventory, and the baseline plus the reference pulse. Ratios are
calculated for each FaIR configuration before reporting ensemble quantiles.

.. code-block:: python

    from trails.fair_rf import run_fair_co2_pulse_equivalents

    pulse_result = run_fair_co2_pulse_equivalents(
        trails,
        scenario="REMIND|SSP2-PkBudg1000",
        reference_pulse_year=2035,
        window_start=2026,
        window_end=2065,
        reference_pulse_mass_kg=1.0e9,  # numerical reference pulse: 1 Mt
    )

    integrated_rf = pulse_result["co2_pulse_equivalent"]["integrated_rf"]
    median_equivalent_kg = integrated_rf["median"]

A negative equivalent denotes net cooling relative to the background over the
selected window. The reference pulse mass is a numerical calibration and does
not set the final equivalent.

For a system whose inventory scales linearly, the ratio can be inverted to ask
how much gross DACCS is required to match a target CO2-removal pulse:

.. code-block:: python

    target_equivalent_kg = 1_000.0  # 1 tonne CO2
    modelled_daccs_kg = 20.0e9      # gross capture represented by the inventory

    required_daccs_kg = (
        target_equivalent_kg
        * modelled_daccs_kg
        / abs(median_equivalent_kg)
    )

This equivalence depends on the background scenario, pulse year, assessment
window, timing of the life-cycle inventory, and FaIR configuration ensemble. It
is not a physical storage efficiency or a GWP100 result. To compare with a
one-tonne removal today, set ``reference_pulse_year`` to the current year; moving
the pulse changes how many years of its response fall inside the window.
