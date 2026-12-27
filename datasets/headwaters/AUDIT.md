# Headwaters 1 in numbers

The [case lists](README.md#files) count receptor–query pairs. A single query complex can supply several cross-docks and one redocking control. The group count measures protein diversity more directly than the number of pairs.

| Split | Cross-docks | Groups | Redocks | Groups | Total | Unique PDB entries |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Training](train.csv) | 3,521 | 92 | 948 | 145 | 4,469 | 986 |
| [Validation](validation.csv) | 366 | 22 | 241 | 41 | 607 | 241 |
| [Release test](test.csv) | 600 | 33 | 385 | 94 | 985 | 385 |

## How concentrated is each split?

| Split | UniProt accessions | Ligand parents | Nonempty scaffolds | Cross-dock queries | Cross-docks from the largest group |
| --- | ---: | ---: | ---: | ---: | ---: |
| Training | 239 | 909 | 759 | 690 | 454/3,521 (12.9%) |
| Validation | 69 | 224 | 191 | 155 | 77/366 (21.0%) |
| Release test | 118 | 345 | 252 | 239 | 424/600 (70.7%) |

Count each protein group equally for the primary cross-docking comparison. Also report the ordinary case rate and both family-bootstrap intervals. Keep the redocking control separate. [Scoring procedure](../../docs/headwaters.md#score-validation)

## Repeated files

These counts use exact SHA-256 digests of the packaged bytes. No input or label recurs in a different split. No label appears as an input. Within a split each combination of receptor and starting conformer occurs once.

| Split | Receptors | Starting conformers | Boxes | Distinct pose labels |
| --- | ---: | ---: | ---: | ---: |
| Training | 971 | 919 | 970 | 4,464 |
| Validation | 241 | 226 | 241 | 607 |
| Release test | 385 | 351 | 385 | 985 |

Training has 5 more cases than distinct pose labels. A transferred pose can have the same coordinates in two receptor files. Count these as separate docking tasks within a single protein group.

## Cross-validation inside training

For each column in [folds.csv](folds.csv), fit on the training rows marked `fit` and evaluate on `check`. Exclude `purge` in that fold. Every row appears in `check` exactly once.

| Fold | Fit | Check | Purged | Check groups | Maximum Tanimoto between fit and check |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 3,552 | 915 | 2 | 30 | 0.5135 |
| 2 | 3,517 | 916 | 36 | 29 | 0.5135 |
| 3 | 3,567 | 895 | 7 | 30 | 0.5254 |
| 4 | 3,606 | 852 | 11 | 30 | 0.4815 |
| 5 | 3,554 | 891 | 24 | 30 | 0.5254 |

## Historical additions

Each of the [3,612 earlier cases](legacy.csv) has a recorded disposition. The 2,094 original cases and 840 companion cases remain historical comparisons. Only the additions below could qualify for training.

| Source | Considered | Passed first screen | Prepared | Physically valid | Training | Quarantined |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PoseX-CD | 463 | 35 | 31 | 28 | 19 | 444 |
| Tide | 37 | 11 | 11 | 9 | 8 | 29 |
| Wierbowski | 178 | 32 | 30 | 15 | 6 | 172 |

The combined and expanded historical panels contain training cases. Keep them out of new release comparisons.

## Quality control

Of 259,015 entries in the source index, 14,751 qualified for the initial screen. We retrieved 3,676 structures and 3,280 chemical component definitions. The alignment checks covered 3,107 unique protein sequences and 6,252 chains near a binding site.

| Reference poses | Tested | Passed | Failed |
| --- | ---: | ---: | ---: |
| Native crystals | 3,406 | 3,240 | 166 |
| Transferred to another receptor | 32,695 | 19,213 | 13,482 |
| Historical additions | 72 | 52 | 20 |

These checks apply to the reference labels before assigning roles. They measure whether an example qualifies for the study. They do not measure a docking engine.

## Crystal and transfer quality

The first table shows medians over distinct PDB entries, counting a structure once however many pairs it supplies. RSCC measures agreement with the electron density. Both tables exclude historical additions, which use different preparation rules.

| Split | PDB entries | Resolution (Å) | R-free | Ligand RSCC | Pocket RSCC | Heavy atoms | Rotatable bonds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Training | 948 | 2.00 | 0.235 | 0.948 | 0.946 | 28 | 5 |
| Validation | 241 | 2.09 | 0.237 | 0.944 | 0.950 | 28 | 5 |
| Release test | 385 | 1.90 | 0.227 | 0.954 | 0.951 | 26 | 5 |

For each cross-dock we compare the query ligand with the different ligand that defined its search box. Close analogues may occur within a pair. The separation rule below applies across splits. The site RMSD measures the protein backbone fit used to transfer the pose. It is independent of any docking prediction.

| Split | Cross-docks | Median site RMSD (Å) | Median Tanimoto | Pairs with Tanimoto ≥0.60 |
| --- | ---: | ---: | ---: | ---: |
| Training | 3,488 | 0.325 | 0.220 | 377 (10.8%) |
| Validation | 366 | 0.267 | 0.384 | 86 (23.5%) |
| Release test | 600 | 0.230 | 0.388 | 123 (20.5%) |

## Cross-split overlap

The historical benchmark combines originals and companions. Validation and test also exclude matches to all 678 additions. Each similarity maximum comes from an exhaustive comparison of distinct Morgan fingerprints. The exclusion threshold is 0.60.

| Comparison | Shared PDBs | Shared accessions | Sequence links | Pocket links | Shared scaffolds | Fingerprint pairs | Maximum Tanimoto | Shared Pfam IDs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Training vs. validation | 0 | 0 | 0 | 0 | 0 | 203,616 | 0.5114 | 0 |
| Training vs. release test | 0 | 0 | 0 | 0 | 0 | 313,605 | 0.5745 | 0 |
| Validation vs. release test | 0 | 0 | 0 | 0 | 0 | 77,280 | 0.5000 | 0 |
| Training vs. benchmark | 0 | 0 | 0 | 0 | 0 | 1,275,327 | 0.5946 | 47 |
| Validation vs. benchmark | 0 | 0 | 0 | 0 | 0 | 314,272 | 0.5811 | 19 |
| Release test vs. benchmark | 0 | 0 | 0 | 0 | 0 | 484,035 | 0.5938 | 28 |
| Validation vs. additions | 0 | 0 | 0 | 0 | 0 | 77,728 | 0.5606 | 5 |
| Release test vs. additions | 0 | 0 | 0 | 0 | 0 | 119,715 | 0.5875 | 7 |

Pfam IDs group the three new splits. A shared domain with an older benchmark is reported separately. Every comparison also checks the 30% and 50% sequence clusters, ligand parents and connectivity. [All counts and mapping gaps](audit.json).

The counts cover mapped annotations. The original and companion panels contain 49 entries without a mapped accession and 8 without 30% cluster assignments. The omitted sequences correspond to retired identifiers. We also screen their registered replacements or aliases.

## Earlier exposure

The [prior inventories](prior.json) cover both the PDB candidate list and all historical benchmark structures. A roster or cache entry signals possible exposure. It does not establish that a model used it.

| Inventory | Unique entries | In PDB candidate pool | In historical panels |
| --- | ---: | ---: | ---: |
| cross dock cache | 12,789 | 1,745 | 191 |
| cross dock roster | 10,587 | 1,579 | 1 |
| crystallographic training | 9,197 | 1,869 | 318 |
| legacy redocking | 2,580 | 409 | 123 |
| other preparation | 1,333 | 129 | 65 |
| pdbbind 2020 PL | 19,037 | 1,472 | 838 |

The union includes 911 training and 225 validation structures. The release test shares **0** PDB entries with these inventories. Other sources may exist.

Run `bash headwaters.sh check --replay` to regenerate the split decisions, case lists and this report.

Suite identifier `bc1d315902ae4caef67ed0b11ab57e1c795e4d9db3906d08d08d50fe04bbf10a`
