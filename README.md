# The evolution of recombination suppression and chromosomal inversions depends on the ecological basis of selection

This repository contains the SLiM simulation scripts (version 5) used in the manuscript *"The evolution of recombination suppression and chromosomal inversions depends on the ecological basis of selection"*.

## Repository contents

| Script | Description |
| :--- | :--- |
| `BaselineCode_Cluster_RecombinaitonSupression_DominanceSwitch.slim` | Baseline model investigating the evolution of recombination suppression using cis-recombination modifiers and inversions (turning INVERSIONS T/F). |
| `BaselineCode_inversions.slim` | Model investigating the emergence and evolution of chromosomal inversions under physical linkage, also providing examples. |
| `BaselineCode_DeleteriousMutations_Biallelic.slim` | Model investigating the accumulation of deleterious mutations in the presence of chromosomal inversions, with biallelic background loci. |

The simulations can be run from the command line or interactively using SLiMgui. On SLiMgui there are several plots. 

## Running the simulations

The main simulation parameters are supplied through the command line using the `-d` option in SLiM.

### Example to run on terminal

```bash
slim \
    -d FST=0.1 \
    -d EST=0.0 \
    -d varAttackRate=1.0 \
    -d gammaFactor=3.0 \
    -d replicationNumber=1 \
    BaselineCode_Cluster_RecombinaitonSupression_DominanceSwitch.slim
```

## Simulation parameters

### Main parameters: within `initialize`

| Parameter | Description |
| :--- | :--- |
| `FST` | Expected genetic differentiation among demes under neutrality. Determines the dispersal rate. |
| `EST` | Spatial differentiation in resource availability, ranging from 0 (homogeneous resource distributions) to 1 (complete spatial segregation of resources). |
| `varAttackRate` | Variance of the Gaussian resource utilisation function, controlling the degree of ecological specialisation. |
| `gammaFactor` | Parameter controlling genetic redundancy. |
| `replicationNumber` or `replicateNumber` | Replicate identifier, used as the random number generator seed. |

## Simulation outputs

Simulation outputs are stored as plain text (`.dat`) files. File names
include the replicate identifier and the main simulation parameters to
facilitate the identification and processing of independent simulations.

The scripts contain functions for extracting information on:

- Phenotypic distributions.
- Genetic architecture and allelic effects.
- Recombination rates along the chromosome.
- Linkage disequilibrium.
- Chromosomal inversion frequencies, positions and lengths.
- Genetic differentiation.
- Genetic dominance.
- Accumulation of deleterious mutations and genetic load.

The output functions can be enabled or disabled in the
`Analysis and outputting` section of each script. One can comment lines in/out for the various information. 

The script `BaselineCode_inversions.slim` also contains additional output
paths in the section labelled `Extracting example`, which should be
modified accordingly.
