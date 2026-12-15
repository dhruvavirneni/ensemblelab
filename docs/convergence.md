# Convergence
* incomplete documentation section...just contains rough notes

## Central question: How does increasing conformer sampling affect the structural and energetic characterization of a molecule, and how can those changes help determine optimized conformer sampling sizes in ensemble analysis?
 * other stuff i'm wondering: in a given Ensemble with n conformer sample size, will all metrics converge relatively at the same n?

## Raw goals
Investigate how many conformers are needed to adequately characterize a molecule's conformational ensemble, and whether that number can be predicted from the molecule's properties. The first stage is to study how ensemble-level metrics change as the number of generated conformers increases. Starting with a set of molecules spanning different sizes and levels of structural complexity, I will generate conformational ensembles at progressively larger sampling sizes, optimize their geometries, and standardize the resulting structures and energies for consistent comparison.

Ensemble wide metrics worth calculating/investing convergence on:
 * relative energy distribution: (for each conformer, calculate energy relative to lowest energy conformer) --> good for comparing conformational stability
 * boltzmann populations: assign each conformer a statistical weight based on its energy and a chosen temperature, then normalize the weights into estimated populations --> tells us which conformers contribute most to population weighted ensemble
 * conformational entropy and effective ensemble size: calculate Shannon entropy to measure how 'spread out' the ensemble is --> whether an ensemble is dominated by a few conformers or distribute across many...remember to calculate populations at cluster level too
    * according to google: calculating populations at the conformer cluster level is necessary because Shannon entropy is highly sensitive to how states are divided. If your ensemble contains many near-duplicate structures, treating them as distinct conformers artificially inflates the entropy $H$ and distorts the effective ensemble size ($N_{eff}$)
 * torsional state diversity: track distribution of torsions around rotatable bonds --> which internal rotations account for conformational variations
  * can track by simply tracking dihedral angles around given bonds, or assigning torsions to their 'discrete states'(gauche+, gauche-, anti) **investigate if one will be easier for later ML use cases**
 * radius of gyration
  * how spread out atoms are around conformer's center of mass --> whether ensemble is more compact or extended --> output mean, std, range, etc.
 * ensemble molecular properties: solvent accessible surface area, dipole moment, etc...intramolecular hbonds --> whether conformational changes affect properties beyond solely geometry

 * another cool thing (suggested by AI): cluster discovery rate: num of newly discovered clusters per additional batch of conformers --> could complement minimum energy and structural convergence curves


For each sampling size, I will calculate metrics such as minimum energy, pairwise RMSD, structural clustering, and other measures of conformational diversity. Plotting these metrics against the number of conformers should reveal how quickly each stabilizes and whether additional sampling continues to uncover meaningful structural or energetic differences. Since different metrics may converge at different rates, I will investigate how to define both metric-specific convergence points and an overall sampling size that satisfies the chosen criteria.


## pipeline + plan
 1. define experiement 
    * pick molecule of choice, sampling size tests, random seeds, optimization settings, etc.
 2. generate conformers
    * generate large reference pool in Ensemble...use same random seed to generate ensembles with different nconformers
 3. optimize and standardize conformers
    * consistent optimization, deduplication, etc.
 4. analyze each sampling size
 5. quantify convergence per sample size
    * measure metric changes between sample sizes (metrics to look at listed above)
 6. train ML model with generated dataset of multiple molecules, having run this analysis
 7. test ML model, using molecule input and other quick molecular metrics like logP, etc. etc. as parameters and outputting optimal n (sample size) for effectively using this molecule for ensemble analysis
 8. possibly build a web app interface that maintains records of ML analyses conducted and runs new ones to output n if an inputted molecule hasn't been analyzed by anyone yet (much later)

# Package layout

* `ensemblelab.analysis` holds every metric that describes a conformer or an ensemble (energies, populations, entropy, geometry, torsions). These functions accept an `Ensemble` and an optional ordered subset of its conformers; they have no notion of sample size, subsets drawn for a study, or repeated draws.
* `ensemblelab.convergence` holds only the sampling-convergence machinery, which calls `analysis`. Currently that is `ensemblelab.convergence.sampling` (see [Subsampling study engine](#subsampling-study-engine)).
* `ensemblelab.convergence.energies`, `.populations`, `.entropy`, `.geometry`, and `.torsions` are deprecated re-exports of the `analysis` functions below and will be removed in 0.5.0.

# Ensemble-wide analysis modules (to be tracked by convergenced analysis)
## Conformer Energies

### Metric identity and scope

* **Metric:** Per-conformer relative energy and ensemble energy distribution/statistics.
* **Implementation:** `ensemblelab.analysis.energies.analyze_energies`.
* **Scope:** One supplied `Ensemble`, or an ordered subset of its conformers. This function analyzes energies only; it does not calculate Boltzmann populations, entropy, cluster statistics, plots, or convergence criteria.
* **Purpose in convergence runs:** Re-run the analysis on successive ensemble prefixes or subsets to obtain comparable minimum-energy and distribution summaries. A stable minimum is only one convergence signal and does not establish adequate conformational-space coverage.

### Inputs and reproducibility

* `ensemble` (required): Existing `Ensemble` object. By default, all conformers are analyzed in `ensemble.conformers` order.
* `conformers` (optional): Ordered sequence of the identical `Conformer` objects in that ensemble. It enables subset or prefix calculations without copying energy arrays. Duplicate IDs or objects not owned by the ensemble raise `ValueError`.
* Conformer IDs come from `Conformer.id`. `conformer_index` is the zero-based position in the full source ensemble, including for subset analysis.
* No parallel explicit energy sequence is accepted, so there is no separate energy-array length to reconcile.
* Analysis is read-only and performs no rounding. Run, molecule, sampling-size, optimizer, and configuration identifiers remain experiment-layer metadata.

### Definitions and statistical convention

For each valid conformer $i$, relative energy is calculated against the minimum valid energy in the analyzed records:

$$\Delta E_i = E_i - \min_j(E_j)$$

The result includes minimum, maximum, range, arithmetic mean, median, population standard deviation, mean relative energy, and median relative energy. The population standard deviation uses denominator $n$ (equivalent to `statistics.pstdev`); it is zero for one valid energy. Equal energies therefore have zero relative energy and zero range.

### Units and energy validity

* Energies and energy-derived statistics are in **kcal/mol**, the unit assigned by EnsembleLab's optimization backends.
* Finite numeric energies must explicitly declare `energy_unit` as `kcal/mol` (case and whitespace normalized). Unit conversion is not performed. A finite energy with a missing or unsupported unit raises `ValueError`, preventing unitless or mixed-unit calculations.
* `None`, non-numeric, and non-finite values are retained as the original per-conformer `energy`, marked `energy_valid=False`, assigned `relative_energy=None`, counted in `n_invalid_energies`, and excluded from all statistics.
* If no energies are valid, statistics are `None`. For an empty ensemble, records are empty, both energy counts are zero, and statistics are `None`.

### Output schema

The function returns a dictionary with two keys:

* `conformers`: ordered list of records with `conformer_id`, `conformer_index`, original `energy`, `relative_energy`, and `energy_valid`.
* `summary`: one record with `n_conformers`, `n_valid_energies`, `n_invalid_energies`, `energy_min`, `energy_max`, `energy_range`, `energy_mean`, `energy_median`, `energy_std`, `relative_energy_mean`, `relative_energy_median`, and `energy_units`.

The lists and mappings are DataFrame/CSV-compatible. Missing values remain `None` in Python and serialize as blank CSV fields; `energy_valid` and the invalid count distinguish these from numeric zero. Preserve the conformer records as the detailed table and the summary as a separate ensemble-level row/table when aggregating datasets.

### Known limits

Only explicitly declared kcal/mol energies are analyzed. Other units require a deliberate, documented conversion layer before calling this function. This module makes no claim that the minimum energy, or any other single metric, demonstrates sufficient sampling.

## Boltzmann Conformer Populations

### Metric identity and scope

* **Metric:** Energy-derived conformer weights, normalized populations, population entropy, and conformer-level effective ensemble size.
* **Implementation:** `ensemblelab.analysis.populations.analyze_populations`.
* **Scope:** One `Ensemble`, or an optional ordered subset of its conformers. This does not calculate cluster-level populations, geometry, torsions, or convergence criteria.
* **Interpretation:** These are Boltzmann estimates from the supplied conformer energies, not necessarily experimentally accurate solution populations. Effective size counts weighted conformer records, not distinct structural states.

### Inputs and reproducibility

* `ensemble` (required): Existing `Ensemble`; source conformer order and IDs are preserved.
* `temperature` (optional): Positive finite temperature in kelvin; defaults to **298.15 K**, matching the existing clustering convention. The actual value is always returned as `temperature_K`.
* `conformers` (optional keyword): Ordered subset of the identical conformer objects held by the ensemble. Source indices refer to positions in the full ensemble. Energy validity, ownership, relative energies, and units follow `analyze_energies`.
* The implementation records the Boltzmann constant as `boltzmann_constant_kcal_mol_K = 0.00198720425864083` and reports energy units as `kcal/mol`.

### Definitions and statistical convention

Weights use the minimum-shifted energy to improve numerical stability:

$$w_i = \exp\left(-\frac{E_i-E_{\min}}{k_B T}\right), \qquad p_i = \frac{w_i}{\sum_{j \in V} w_j}$$

Here $V$ is the set of valid-energy conformers in the analyzed selection. The denominator excludes invalid energies. Entropy uses natural logarithms and is reported in nats; effective ensemble size is its exponential:

$$H = -\sum_{i \in V,\ p_i>0} p_i \ln(p_i), \qquad N_{\mathrm{eff}} = \exp(H)$$

Zero weights from floating-point underflow are retained as valid zero populations and omitted from the $p_i\ln(p_i)$ sum. The minimum-energy conformer retains weight 1, so normalization remains defined whenever at least one valid energy exists. Equal statistical degeneracy is assumed; no degeneracy factor is represented in the current model.

### Output schema and invalid-energy policy

The result is a mapping with `conformers` and `summary`:

* Each ordered conformer record carries the energy-analysis fields `conformer_id`, `conformer_index`, `energy`, `relative_energy`, and `energy_valid`, plus `boltzmann_weight`, `population`, and `population_valid`.
* The summary contains `temperature_K`, `n_conformers`, `n_valid_energies`, `n_invalid_energies`, `population_sum`, `max_population`, `effective_ensemble_size`, `population_entropy`, `population_entropy_units`, `energy_units`, and `boltzmann_constant_kcal_mol_K`.
* `None`, nonnumeric, and non-finite energies follow the energy-analysis invalid-value policy: they remain traceable in the records, have `population_valid=False` and missing (`None`) weights/populations, are excluded from normalization, and contribute to `n_invalid_energies`. Finite energies with missing or unsupported units raise `ValueError`; units are not converted.
* For empty selections or selections with no valid energies, counts and temperature are returned, while population statistics are `None`. For one valid conformer, population and weight are 1, entropy is 0, and effective size is 1.
* Conformer records are CSV-compatible; invalid weights/populations serialize as blank fields and are disambiguated from valid zero populations by `population_valid`.

### Assumptions and limitations

Ordinary Boltzmann weighting of optimized conformer energies assumes equal degeneracy and does not automatically account for conformational entropy, vibrational contributions, solvent effects, sampling incompleteness, or duplicate representations of a physical state. Cluster-level populations and entropy are a separate analysis; do not interpret conformer-level effective size as a count of distinct states. Population stability alone does not establish adequate sampling.

## Conformer and Cluster Entropy

### Metric identity and scope

* **Metric:** Shannon entropy and effective ensemble size from conformer populations, compared with entropy and effective size after aggregating populations by structural cluster.
* **Implementation:** `ensemblelab.analysis.ensemble_entropy.analyze_entropy`, using the reusable `ensemblelab.analysis.entropy.entropy_statistics` function. (`analyze_entropy` lives in its own module because it depends on `analysis.clusters`, which imports `analysis.entropy`.)
* **Population source:** Boltzmann populations from `ensemblelab.analysis.populations.analyze_populations`; no separate entropy-specific weighting implementation is used.
* **Scope:** One `Ensemble` or an ordered conformer subset. This analysis does not generate a new clustering algorithm, population model, or convergence curve.

### Inputs and clustering provenance

* `ensemble` (required): Existing EnsembleLab ensemble.
* `temperature` (optional): Positive finite kelvin temperature passed to Boltzmann population analysis; defaults to 298.15 K and is returned in the summary.
* `conformers` (optional keyword): Ordered subset of ensemble-owned conformers. Existing energy/population selection and full-ensemble conformer indices are preserved.
* `basins` (optional): Existing `Basin` assignments from `analysis.clusters`. If omitted, `cluster_basins` is called using the configured `rmsd_threshold` (default 0.75 Å) and temperature. Supplied assignments are not changed or regenerated.
* Generated basins use RDKit `GetBestRMS` (symmetry-aware best fit) over **all atoms, including hydrogens**, computed on a copy of the molecule (input coordinates are not moved). A conformer joins a basin when its RMSD to the basin representative is strictly `< rmsd_threshold`. Hydrogen rotations (e.g. OH) can therefore split near-identical heavy-atom geometries into separate basins. This differs from `RMSDFilter(heavy_atoms_only=True)` (see Filtering), which uses `<= cutoff` over heavy atoms.
* Automatically generated assignments report method `greedy_best_fit_rmsd`, distance `RDKit best-fit RMSD`, and `rmsd_threshold_A`. Supplied basins report `provided_basin_assignments`; the `Basin` API does not retain the generating method or cutoff, so these are reported as unavailable rather than inferred.

### Definitions and normalization

For normalized probabilities $p_i$, entropy uses natural logarithms and is measured in nats. Effective size is the exponential of entropy:

$$H = -\sum_{i:p_i>0} p_i\ln(p_i), \qquad N_{\mathrm{eff}}=\exp(H)$$

Terms at exactly zero probability contribute zero (`0 ln 0 = 0`). `analysis.entropy.entropy_statistics` accepts only finite, nonnegative, already-normalized probabilities (sum within numerical tolerance); it rejects invalid or unnormalized input. Empty input produces missing entropy and effective size. Boltzmann conformer populations are already normalized over valid-energy conformers by the population API.

Cluster probability is the sum of the populations of valid member conformers. Cluster entropy is calculated from those aggregated values only when basin membership is a complete, non-overlapping partition of all selected conformers. Invalid conformer populations remain missing and are not treated as zero; clusters with no valid population have `cluster_population=None`. A valid cluster with an underflowed population of zero is retained and has zero entropy contribution. If assignments omit, overlap, or include a conformer outside the analyzed selection, cluster entropy and contributions are unavailable; conformer entropy remains calculable from valid populations.

### Output schema

The result has `conformers`, `clusters`, and `summary` records:

* Per-conformer records preserve energy-analysis and population-analysis fields, add `cluster_id` when uniquely assigned, and retain `None` for unassigned or ambiguous IDs.
* Per-cluster records contain `cluster_id`, `n_conformers`, `n_valid_populations`, `cluster_population`, and `cluster_entropy_contribution`. Join members through `cluster_id` in the per-conformer records. Per-cluster effective-size contribution is intentionally omitted: effective size is nonlinear and has no additive cluster contribution.
* The summary includes conformer/cluster counts and valid-population counts; conformer and cluster entropy/effective size; `population_source`; `temperature_K`; energy/entropy units; clustering method, distance, and cutoff metadata; assignment completeness/availability; and invalid/unassigned conformer counts.
* `conformer_entropy` can be calculated even if cluster assignments are incomplete. `cluster_entropy` and `cluster_effective_size` are `None` if assignment is incomplete or no valid populations exist. For an empty ensemble, records are empty and entropy values are `None`.

### Interpretation and limitations

Conformer-level entropy can be inflated by redundant near-duplicate structures. `RMSDFilter` can remove such duplicates before analysis (lowest-energy representative kept, removed IDs and their matches recorded in history), but deduplication is not yet part of the convergence workflow; whether and how to apply it to sampling-size subsets is an open design decision. Cluster entropy is conditional on the clustering algorithm, distance metric, cutoff, and population model; it is not an absolute measure independent of those choices. Neither quantity alone establishes sampling completeness or should be interpreted as physical thermodynamic conformational entropy without the necessary statistical-mechanical assumptions. Boltzmann populations inherit the limitations documented above.

## Structural Geometry

### Metric identity and definitions

* **Metrics:** Mass-weighted radius of gyration and solvent-accessible surface area (SASA), calculated independently for each conformer.
* **Implementation:** `ensemblelab.analysis.geometry.analyze_geometry`.
* **Radius of gyration:** RDKit `Descriptors3D.RadiusOfGyration` with atomic-mass weighting (`useAtomicMasses=True`). It is reported in angstroms and uses every atom in the molecular graph; explicit hydrogens are included. The value describes mass distribution about the center of mass, not a complete measure of shape or conformational diversity.
* **SASA:** RDKit FreeSASA with Lee-Richards surface calculation, a 1.4 angstrom probe, and RDKit periodic-table van der Waals radii (`GetRvdw`) supplied as the atomic radii. Results are reported in square angstroms. All atoms represented in the molecular graph are included, including explicit hydrogens. Radii are element-based and are not adjusted for charge, bonding state, or solvent-specific chemistry.

### Inputs, records, and missing values

The function accepts an `Ensemble` and an optional ordered subset of the identical conformer objects owned by it. Default order is the ensemble's order; each output `conformer_index` is the position in the full source ensemble. Coordinates are read from each conformer's ASE `Atoms` object and copied into a private RDKit molecule for calculation. Atom count and atomic-number order must agree with the ensemble molecule. The analysis does not mutate either input coordinate representation.

Per-conformer rows include `conformer_id`, `conformer_index`, metric value (`radius_of_gyration_A` or `sasa_A2`), a metric-specific validity flag and status, and an error field. A missing, non-finite, or topology-incompatible coordinate set invalidates both calculations for that conformer. A failure or non-finite result for one metric does not invalidate the other metric. If the RDKit installation does not provide FreeSASA, SASA values are `None`, `sasa_valid` is false, and `sasa_status` is `unavailable`; no approximation is substituted. Summary counts still include those SASA records as invalid, and `sasa_available` distinguishes the unavailable implementation from calculation failures.

The summary reports total and metric-specific valid/invalid conformer counts, mean, median, population standard deviation, minimum, maximum, range, units, and method settings. Statistics exclude invalid values and are `None` if no valid result exists. Standard deviation uses denominator *n* (`ddof=0`) and is zero for a single valid conformer. Empty ensembles return empty conformer records, zero counts, and missing (`None`) statistics. Per-conformer records are CSV-compatible; missing values remain blank rather than being replaced by zero.

### Additional descriptors and limitations

`ensemblelab.analysis.geometry` also provides per-conformer functions with the signature `(molecule, conformer) -> float`: `radius_of_gyration` (identical to the `radius_of_gyration_A` field above), `asphericity` and `eccentricity` (RDKit `Descriptors3D`, read from the RDKit conformer with the same ID), and `max_distance` (largest interatomic distance from ASE coordinates, angstroms). They are the default descriptors of the subsampling study. `analyze_geometry` does not report asphericity or eccentricity; their specific research use and comparison with these metrics is not yet established. Radius of gyration and SASA are not convergence criteria and neither independently establishes ensemble diversity or adequate sampling.

## Torsional Diversity

### Eligible torsions and angles

* **Implementation:** `ensemblelab.analysis.torsions.analyze_torsions`. The older `Torsion`, `find_heavy_atom_torsions`, and `torsion_angles` helpers remain in the same module, unchanged.
* A torsion is defined around an acyclic single bond between two heavy atoms, where each central atom has at least one other heavy-atom neighbor. Bonds within rings and terminal heavy-atom bonds are excluded. Amide/ester C–N and C–O single bonds are excluded when the carbon is double-bonded to oxygen. Acyclic single-bond linkages between ring systems remain eligible.
* The outer atom on either side is the lowest-index heavy-atom neighbor other than the opposite central atom. The four indices are from `ensemble.molecule`; IDs are `torsion_<lower-central-index>_<higher-central-index>`. Thus each central bond has one deterministic representative dihedral even where more than one outer atom could be chosen.
* RDKit `rdMolTransforms.GetDihedralDeg` calculates angles in degrees from each conformer’s ASE coordinates copied into a private RDKit molecule. Angles are normalized to `[-180, 180)`. Atom count and atomic-number order must match the ensemble molecular graph. The input ASE and RDKit coordinates are not changed.

### Circular statistics and state bins

The circular mean is `atan2(mean(sin(angle)), mean(cos(angle)))`, normalized to `[-180, 180)`. Circular resultant length is the magnitude of the mean unit vector (bounded to `[0, 1]`), and circular variance is `1 - resultant_length`. The mean is undefined (`None`) when resultant length is at most `1e-12`; the resultant and variance remain available when observations exist.

Torsional-state coverage uses configurable `state_bin_edges_deg`, which must be strictly increasing and span exactly -180 through 180. The default is twelve equal-width 30-degree angular bins. Bins are left-closed/right-open; an exact interior boundary belongs to the bin beginning at that boundary, and +180° normalizes to -180°. Bin IDs, boundaries, and convention are returned in the result. These generic bins are descriptors of observed angular coverage, not chemically equivalent states or equal-energy basins.

### Output and missing observations

The result contains `conformers` (one row for each selected conformer/torsion pair), `torsions` (one record per eligible central bond), and `summary`. Observation rows include source conformer ID/index, torsion ID, central bond, four atom indices, `angle_deg`, validity/status/error, and state-bin ID. Torsion summaries provide valid-observation count, circular mean/resultant/variance, occupied-state count and IDs, state coverage, and bin definitions. Aggregate state counts sum over torsions with at least one valid observation; mean occupied states and mean state coverage likewise exclude torsions without observations. For an empty ensemble, eligible torsions remain represented but their observation counts are zero and statistics/coverage are `None`. Molecules with no eligible torsions return empty torsion and observation lists, zero total occupied states, and `None` aggregate means.

Missing or non-finite coordinates, atom-mapping mismatch, and individual RDKit dihedral failures produce `None` angles and explicit error/status fields; successful observations are retained. A valid 0° angle is distinct from a missing angle. Circular means may be undefined for widely distributed angles. State-bin counts are only one view of torsional sampling and do not imply thermodynamic populations, equal-energy states, conformational diversity completeness, or convergence.

# Subsampling study engine

* **Implementation:** `ensemblelab.convergence.sampling` (requires pandas: `pip install -e ".[study]"`). Moved from `experiments/sampling_convergence/convergence_study.ipynb` without changing results (bit-identical to the notebook functions on the same pool). A slow regression test in `tests/convergence/test_sampling.py` (about 8 minutes) reproduces `experiments/sampling_convergence/results/convergence_study.csv` from the committed cached pools in `experiments/sampling_convergence/convergence/`.
* `load_or_build_pool(name, smiles, pool_size, optimizers, cache_dir)` generates `pool_size` conformers, optimizes them with `HierarchicalOptimizer(optimizers)`, and pickles the result to `pool_cache_path(...)`: `{cache_dir}/{name}_{pool_size}_{methods}_{smiles_hash}_seed{seed}.pkl`, where `smiles_hash` is the first 8 hex digits of the SHA-256 of the RDKit canonical SMILES and `seed` is the ETKDG seed of `generate()` (42). After unpickling, RDKit coordinates are rewritten from the ASE positions (the source of truth), because RDKit's default pickle stores coordinates as float32; without this, asphericity and eccentricity would differ by about 1e-8 between fresh and cached pools. A cached pool whose recorded canonical SMILES does not match raises `ValueError`. The key does not include optimizer settings other than `method`.
* `conformer_table(pool, descriptors=None)` is built on `ensemblelab.io.to_dataframe` and returns one row per pool conformer (index `id`) with `energy` and one column per descriptor. `descriptors` maps names to `(molecule, conformer) -> float` callables; the default `DEFAULT_CONFORMER_DESCRIPTORS` is radius of gyration, asphericity, eccentricity, and max distance.
* `subset_metrics(pool, table, subset_ids, e_ref, temperature=298.15, window=3.0, dedup_cutoff=0.5)` wraps the subset as an `Ensemble`, removes near-duplicates with `RMSDFilter(cutoff=dedup_cutoff, heavy_atoms_only=True)`, recomputes Boltzmann populations within the deduplicated subset (relative to the subset minimum), and returns population-weighted descriptor averages plus `lowest_energy_rel` (kcal/mol relative to `e_ref`), `top_population`, `n_effective`, and `n_within_3kcal` (count within `window` kcal/mol; the name is fixed).
* `subsample_study(name, pool, table, sample_sizes=(5, 10, 25, 50, 100, 250, 500), n_draws=10, seed=0, *, temperature, window, dedup_cutoff)` evaluates `n_draws` random subsets (without replacement, `np.random.default_rng(seed)`) at each size below the pool size and one at the full pool, returning a long table with columns `molecule`, `N`, `draw`, `metric`, `value`.
* The full pool is a reference, not ground truth. The engine produces metric-versus-N curves only; convergence criteria are not part of it.
