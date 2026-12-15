# Research Log

# Entry 1

## Goal: Initialize file structure and clarify project pipeline + start basin analysis

## What I tried:
- Shannon entropy derived from Boltzmann population
## Problems:
- Issues with keeping track of conformer list from initial state to filtered, unique, etc.
- Must be streamlined 
## Decisions:
- Opted to use functional methods to separate all pipeline steps
- Pipeline found in testing.ipynb developed in notebook was adapted for this study
- Used Shannon entropy as the next obvious step from conformer Boltzmann population calculations
## Observations:

## Questions:
- Boltzmann distribution → how should it properly be visualized and used in flexibility metrics?

## Next Steps:
- Implement basin clustering analysis
- Population analysis
- Torsional analysis


# Entry 2

## Goal: Add basin clustering analysis

## What I tried:
- Replacing unique_conformers initialization with basin compilation logic (based on RMSD)
- Takes ‘template’ molecules and groups based on other conformers’ similarities to them, then evaluates total populations of each basin group
## Problems:
None
## Decisions:
- Decided to keep unique conformer list to maintain functionality of entropy calculations and following implementations
## Observations:
- Flexible molecules have more basins with relatively lower populations (not a new observation, but proven by testing current iteration of implementation) 
- RMSD Threshold affects basin sizes, lower threshold leads to more narrow basins, and larger one leads to less, broader ones
## Questions:

## Next Steps:
- Torsion analysis
- Migrate to separate file function framework
- Solvent interaction additions



# Entry 3
## Goal(s): create basin heatmap visualization

## What I tried:

## Problems:
Initial project focus was overly broad, must move to a slightly more specific one that addresses computational chemistry’s capabilities in this analysis rather than direct insights on conformational dynamics themselves
## Decisions:
Narrowed scope of analysis
From “how do solvent environments affect conformational landscapes” to “Can ensemble level conformational metrics quantify solvent induced conformational collapse in flexible organic molecules?”
Addresses that we know that solvent polarity leads to different conformer dynamics, however, can we build a metric that can effectively quantify this change with computational methods?
## Observations:

## Questions:

## Next Steps:
Torsional analysis



# Entry 4
## Goal(s): Implement torsional analysis

## What I tried:
Torsion assignment algorithm, identifying ‘important’ torsions (via find_heavy_atom_torsions()) for molecule and evaluating torsion angles at those bonds for each basin representative conformer

Visualization: plotted angle distributions for each important torsion
## Problems:

## Decisions:
Left torsion naming as a coded system, but looking to implement classification later (backbone, functional group, etc.)
## Observations:
Testing with butyl butyrate (CCCC(=O)OCCCC) in vacuum (no solvents implemented yet), torsion angle distribution across each important torsion remains varied in spread
- Ex. torsion_3_2_3_5_6 demonstrates low/no flexibility in vacuum, with all angles across basins being equivalent (180°=-180°); meanwhile, torsion_4_3_5_6_7 demonstrates higher variability, indicating a more flexible bond

![torsion distribution graphs for butyl butyrate](../data/figures/image.png)

## Questions:

## Next Steps:
Solvent environment addition
Outsource notebook to structured system with API implementation; analysis begins



potential topic:
Catalysis / reaction mechanisms

This might be my favorite domain for you to investigate.

The key object isn't merely a conformer.

It's:

the ensemble of geometries from which chemistry actually happens.

You could eventually get into questions involving:

conformational gating
competing reaction pathways
transition-state accessibility
catalyst flexibility
dynamic effects

And suddenly EnsembleLab's conformational analysis becomes directly relevant to chemical reactivity.

# Entry 5
## Goal(s): Move the convergence study engine into the library and check it reproduces the committed results

## What I tried:
- Moved the notebook's study functions into `ensemblelab.convergence.sampling` and added a regression test against `convergence_study.csv` (now `experiments/sampling_convergence/results/convergence_study.csv`; rtol 1e-10).

## Problems:
- The regression test failed, and so did the unchanged notebook code: asphericity and eccentricity of benzoic acid and decanol differed from the CSV by up to about 2e-8 (absolute). Every other metric, and all of n-octanol, matched.
- Cause: RDKit's default pickle stores conformer coordinates as float32, while ASE `Atoms` keep float64. After loading a cached pool the two differ by up to about 2e-7 Å. Asphericity and eccentricity read RDKit coordinates; radius of gyration and max distance read ASE coordinates.
- The committed CSV mixed both precisions: the benzoic acid and decanol rows were computed from in-memory (float64) pools in the run that first built them, and the n-octanol rows from its already-cached (float32) pool. Restoring float64 RDKit coordinates reproduced the benzoic acid and decanol rows bit-for-bit.

## Decisions:
- ASE positions are the source of truth. `load_or_build_pool` now rewrites RDKit coordinates from ASE (`sync_rdkit_from_atoms`) after unpickling, so fresh and cached pools give identical results.
- Regenerated `convergence_study.csv` from the committed cached pools (not rebuilt) with the notebook settings (N = 5 to 500, 10 draws, seed 0, 298.15 K, 3.0 kcal/mol window, 0.5 Å heavy-atom dedup). The figures were not regenerated.

## Observations:
- 122 of 1464 values changed, all n-octanol asphericity (61) and eccentricity (61); max absolute change 6.0e-9, max relative change 7.4e-9. Benzoic acid and decanol rows are unchanged. These changes are far below the 1% convergence tolerance, so the converged-N conclusions are unaffected.

## Next Steps:
- Hand-written convergence criteria module (`convergence/criteria.py`).
