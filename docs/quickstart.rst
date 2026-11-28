Quickstart
==========

This quickstart shows how to load a Frictionless data package, run a temporal
LCA, and plot impact scores over time.

Install
-------

TRAILS requires Python 3.12 or later.

.. code-block:: bash

    pip install trails-lca

The PyPI and conda distributions are named ``trails-lca``; the Python import
package remains ``trails``.

You can also install from conda:

.. code-block:: bash

    conda install -c conda-forge -c romainsacchi trails-lca

Solver note: TRAILS relies on fast sparse solvers for large LCAs. Install the
recommended solver for your platform (see the README) to avoid slow SciPy
fallbacks.

Run a temporal LCA
------------------

.. code-block:: python

    from datapackage import Package

    from trails import (
        Trails,
        get_lcia_method_names,
        plot_temporal_scores,
        plot_adaptive_sankey,
    )

    # Load a Frictionless data package exported by premise (or compatible tooling)
    package = Package("path/to/datapackage.json")

    # Choose an LCIA method bundled with TRAILS. Trails defaults to 3.12.
    EI_VERSION = "3.12"
    method = get_lcia_method_names(ei_version=EI_VERSION)[0]

    # Initialize TRAILS (annual interpolation is optional).
    # Default interpolation bounds are [min_year-1, max_year+1], where
    # out-of-range years duplicate the nearest endpoint inventory.
    trails = Trails(
        package,
        interpolate_annual=True,
        ei_version=EI_VERSION,
    )

    # Optional: widen interpolation bounds (e.g., +/-20 years)
    # trails = Trails(
    #     package,
    #     interpolate_annual=True,
    #     interpolation_start_year_offset=-20,
    #     interpolation_end_year_offset=20,
    #     ei_version=EI_VERSION,
    # )

    # Pick an activity index from the metadata
    activity_indices = next(iter(trails.activity_indices.values()))
    start_act_idx = next(iter(activity_indices.keys()))

    # Run temporal routing (builds the traversal graph).
    # By default this uses adaptive routing with a relative cutoff of 1e-4.
    trails.temporal_routing(
        start_year=2030,
        start_act_idx=start_act_idx,
        min_amount=1e-18,
        adaptive_methods=[method],
    )

    # Build one temporal inventory
    trails.lci(
        solver_mode="iterative",
        iterative_rtol=1e-3,
    )

    # Characterize it without repeating the annual solves
    scores = trails.lcia(
        methods=[method],
    )

    # Plot temporal impact scores
    fig = plot_temporal_scores(trails, method_label=method)
    fig.show()

    # Plot the explicit adaptive routed graph as a depth/year Sankey
    sankey = plot_adaptive_sankey(
        trails,
        method=method,
        branch_visual_cutoff=0.001,
    )
    sankey.show()

When ``max_depth`` is omitted, adaptive routing is selected and explicit regular
``adaptive_methods`` are required. To make the default criterion explicit:

.. code-block:: python

    trails.temporal_routing(
        start_year=2030,
        start_act_idx=start_act_idx,
        max_depth=None,
        adaptive_methods=[method],
        adaptive_relative_score_cutoff=1e-4,
    )

Branches below the cutoff remain in the matrix-solved frontier, so they are
still included in the final LCA.

The routed graph can be inspected with ``plot_adaptive_sankey``:

.. code-block:: python

    fig = trails.plot_adaptive_sankey(
        method=method,
        branch_visual_cutoff=0.001,
        max_sankey_links=0,
        output_path="adaptive_sankey.html",
    )
    fig.show()

This figure uses only explicit routed graph edges. Link widths are based on
adaptive routing score potential; nodes are positioned by routing depth and
calendar year. Frontier branches that are not explicitly expanded are still
included in ``lci()`` through the matrix solve, but they are not drawn as
downstream Sankey paths.

To run fixed-depth routing instead, pass an integer ``max_depth`` and omit both
``adaptive_methods`` and the adaptive relative cutoff.

What you get
------------

Temporal results are stored on the Trails instance. ``lci()`` always retains
``trails.inventory``. ``lcia(methods=[...])`` stores impact results on
``trails.scores`` and, for regular methods, exposes
``trails.characterized_inventory``. Repeated ``lcia()`` calls reuse the same
inventory.

Stored inventories use ``inventory_backend="auto"`` by default. Small results
remain eager sparse COO arrays. Eligible large, root-attributed direct or
iterative results automatically use factorized storage: annual supply matrices,
biosphere coefficients, and temporal kernels are retained on disk and exposed
lazily as bounded sparse Dask blocks. Other large results use the chunked sparse
backend. All backends preserve the same xarray dimensions and coordinates. The
default working-memory budget is 256 MiB. Managed files are removed by
``trails.close()``; guarded materialization helpers raise before an eager result
would exceed the configured budget.


Find an activity
----------------

``search_activity`` can combine name, reference-product, and location filters:

.. code-block:: python

    from trails import search_activity

    matches = search_activity(
        trails,
        name="electricity production",
        reference_product="electricity, high voltage",
        location="CH",
    )
    print(matches)  # select start_act_idx from the index column

The filters use case-insensitive substring matching by default. Pass
``match="exact"`` for exact matches or ``scenario_label="2030"`` to search one
metadata slice.


Importing Excel inventories
---------------------------

You can import user-provided inventories from Excel using ``bw2io``. When you
omit ``year`` and ``scenario_label``, the exchanges are applied to all template
years and interpolated across annual years.

Sign conventions for Excel imports:

- Technosphere exchanges are sign-flipped on import (positive becomes negative, and vice versa).
- Production and biosphere exchanges are stored as-is.

.. code-block:: python

    from trails import Trails

    trails = Trails(package)
    trails.import_excel_inventory("path/to/inventory.xlsx")

    # Target a single scenario slice instead
    trails.import_excel_inventory("path/to/inventory.xlsx", year=2020)

The method mutates ``trails`` and returns ``None``. Inspect
``trails.import_diagnostics`` for import counts and target scenario indices.

Excel column meanings (from the exchanges table):

* ``name``: exchange name.
* ``amount``: base exchange amount (used when no year-specific columns exist).
* **Year-specific columns** (e.g., ``2020``, ``2040``): optional numeric columns
  that set year-specific amounts. TRAILS writes these values into the matching
  years and linearly interpolates between them; years outside the provided range
  are clamped to the nearest endpoint.
* ``location``: exchange location (required for technosphere/production).
* ``categories``: biosphere categories (tuple or ``compartment/subcompartment``).
* ``unit``: exchange unit.
* ``type``: ``production``, ``technosphere``, or ``biosphere``.
* ``reference product``: required for technosphere/production exchanges.
* ``temporal_distribution``: temporal distribution code.
* ``temporal_loc`` / ``temporal_scale``: distribution parameters.
* ``temporal_min`` / ``temporal_max``: integer offset bounds.
* ``temporal_offsets`` / ``temporal_weights``: JSON lists used for
  ``temporal_distribution=6`` (discrete empirical), e.g.
  ``[0, 5, 12]`` and ``[0.5, 0.3, 0.2]``.
* ``temporal_amount_source``: ``port`` (ported amount) or ``matrix`` (use matrix values).
* ``comment``: optional notes.


FaIR_ radiative forcing
-----------------------

After running a temporal LCA, you can translate the inventory into radiative
forcing and temperature anomalies using the FaIR_ climate model. This uses a
baseline IAMC scenario and per-species perturbations derived from the Trails
inventory. Outputs are aggregated across all FaIR_ configurations and stored as
quantiles (2.5, 25, 50, 75, 97.5).

.. code-block:: python

    from trails.fair_rf import run_fair_delta_rf

    # Ensure an inventory with root attribution is available
    trails.lci()

    rf = run_fair_delta_rf(
        trails,
        scenario="REMIND|SSP2-PkBudg650",
        # defaults shown explicitly:
        per_species_runs=True,
        per_species_workers=None,  # auto: min(4, cpu_count, n_work_items)
    )

The resulting outputs are stored on the Trails instance:

* ``trails.instant_radiative_forcing`` with dims ``(quantile, year, flow, root activity)``
* ``trails.delta_temperature`` with dims ``(quantile, year, flow, root activity)``

Notes:

* ``run_fair_delta_rf`` requires ``trails.inventory`` with a
  ``root activity`` dimension. Run ``lci()`` first.
* ``scenario`` must match a scenario label present in the emissions CSV used by
  ``run_fair_delta_rf``.
* If ``config_name`` and ``config_names`` are omitted, TRAILS evaluates all
  available FaIR configurations and stores quantiles across the ensemble.

You can visualize these with the built-in plotting helpers (defaults to the 50th
quantile):

.. _FaIR: https://github.com/OMS-NetZero/FAIR

.. code-block:: python

    from trails import plot_rf, plot_temp

    plot_rf(trails, year_range=(2000, 2100))
    plot_temp(trails, year_range=(2000, 2100))

For fixed-window comparisons with a CO2 removal pulse, use
``run_fair_co2_pulse_equivalents``:

.. code-block:: python

    from trails.fair_rf import run_fair_co2_pulse_equivalents

    pulse_result = run_fair_co2_pulse_equivalents(
        trails,
        scenario="REMIND|SSP2-PkBudg1000",
        reference_pulse_year=2035,
        window_start=2026,
        window_end=2065,
        reference_pulse_mass_kg=1.0e9,
    )
    integrated_rf = pulse_result["co2_pulse_equivalent"]["integrated_rf"]

A negative pulse equivalent denotes net cooling over the selected window. See
the user guide for interpretation and for the inverse calculation that converts
an RF-equivalent removal target into a required gross DACCS amount.
