# Data and evaluation

[Results by dataset](../results/OVERVIEW.md) · [Timing](../results/TIMING.md) · [GPU comparison](../results/GPU.md)

| Task | Start here |
|---|---|
| Train a new model and select it on validation | [Headwaters development kit](headwaters.md#start-with-the-development-kit) |
| Check training, validation and test independence | [Split rules](../datasets/headwaters/README.md#leakage-controls) and [overlap counts](../datasets/headwaters/AUDIT.md) |
| Evaluate a frozen candidate | [Custodian procedure](headwaters.md#evaluate-a-frozen-release) |
| Test the five CPU configurations on one case | [Reproduction guide](reproduce.md) |
| Run the full CPU comparison | [Eight main panels and two companion studies](suite.md) |
| Isolate the CPU worker from the reference data | [Pack the docking inputs](suite.md#send-only-the-docking-inputs) |
| Check ligand identity, starting geometry and pocket locations | [Dataset checks](../results/QUALITY.md) and [alternative Astex boxes](sites.md) |
| Check the scorer independently of search | [Replay of the saved poses](replay.md) |
| Check that each invocation used the expected arguments | [Current execution records](../results/matched/README.md) and [earlier audits](../results/audits/README.md) |
| Understand the 38 corrected measurements | [Repairs and rescoring](../datasets/corrections/README.md) |
| Find the source datasets and usage terms | [Data sources](../datasets/README.md) |
| Identify the 2,094 original cases | [Case list](../datasets/original/cohorts.csv) and [methods](../datasets/original/README.md) |
| Rebuild the 678 additional cross-docks | [Expansion guide](../datasets/added/README.md) |
| Check pocket selection and alignment | [PoseX](posex.md) and [Tide](tide.md) |
| Check for repeated inputs and retired PDB codes | [Case selection](../datasets/metadata/README.md) and [effects on recovery](../results/UNIQUE.md) |
| Score a first pose | [Evaluation protocol](protocol.md) |
| Recompute results from per-case records | [Leaderboard](../results/README.md) |

The [current measurements](../results/matched/README.md) have one CSV per panel and one row per attempt, with the same schema throughout.

The earlier CPU records use two formats. [CPU outcomes](../results/records/cpu-original.csv) cover Astex, PoseBusters, Wierbowski, Tide and the two CPU GNINA configurations on PoseX. The [independent-pocket records](../results/records/posex-independent.csv) supply the other three CPU configurations and the six GPU runs on the same PoseX cases. The added [PoseX](../results/records/posex-added.csv), [Wierbowski](../results/records/wierbowski-added.csv) and [Tide](../results/records/tide-added.csv) files each contain all five CPU configurations.

Use the case identifier within its dataset to join predictions. Treat a missing prediction as a miss. A missing record in a purportedly complete results file is a data error.
