# Historical installation notes for test01 on macOS arm64

This record describes the environment used before the repository split. For the current environment and rebuild instructions, see the [README](../README.md).

The original installation used Mamba 2.5.0 with strict channel priority for conda-forge and bioconda. The solver could not install the full tool set in a single transaction. The core assembly tools were installed first, then each additional tool was checked against the installed versions. Local solver and installation logs are in `logs/test01/`.

| Tool or group | Installation and validation record |
|---|---|
| Tools run on test01 | FastQC, SeqKit, fastp, NanoPlot, SPAdes, Flye, Unicycler and QUAST. BLAST was used for the reference control and minimap2 for junction checks. |
| Additional tools installed | Polypolish, hifiasm, Bakta, FastANI, MLST, AMRFinderPlus, geNomad, DefenseFinder, IQ-TREE, MOB-suite and Panaroo. These tools were installed for future work. Their optional databases were not downloaded and they were not run on this sample during the installation check. |
| QUAST | The ARM Conda build required an unavailable older Boost version. QUAST 5.3.0 was installed from upstream source and verified in reference-free mode. On the tested macOS and Python combination, QUAST automatically limited itself to one thread. |
| CheckM2 | The initial solve with all dependencies frozen failed. CheckM2 1.1.0 was later installed with Python 3.12.16 and DIAMOND 2.2.9 by switching TensorFlow to 2.19.1. After correcting four callback names, completeness and contamination matched the published values for all three official test genomes. scikit-learn 1.9.1 warned when loading a scaler saved with 1.6.1. See `logs/test01/checkm2-install.log` and `logs/test01/checkm2-macos-testrun.log`. [macOS setup](../README.md#checkm2-database-and-macos-compatibility) |
| Medaka | Candidate builds conflicted with NumPy, Python or samtools. A matching model for the sample's early 2D basecaller could not be verified. |
| Prokka and PADLOC | Native packages lacked compatible Prokka dependencies, including tbl2asn-forever. Available PADLOC builds also depended on compatible HMMER and Prokka packages. |
| RGI | Some builds required a specific BLAST version. Others depended on older DIAMOND or bamtools releases. |

The installation logs record exact package versions. MOB-suite and Panaroo were installed together with existing package versions frozen. All installation changes were confined to the project environment.
