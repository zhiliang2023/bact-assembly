# bact-assembly

Assemble and evaluate bacterial isolate genomes from raw sequencing reads. **Find the final FASTA files in `results/04_complete_genome/`.** Hybrid assemblies use the sample name, such as `test01.fasta`. A run with a single forced k-mer size includes that value in the filename, such as `test01_k127.fasta`.

## Prepare samples and install the environment

Place FASTQ files in `data/raw/` and enter one row per isolate in the local sample sheet (`data/meta/samples.tsv`). Use `r1` and `r2` for paired short reads, `ont` for Nanopore reads, and `hifi` for PacBio HiFi reads. Paths are relative to `data/raw/`. Leave unused platform columns empty. Flye also requires the estimated genome size in `genome_size_bp`. For Nanopore, specify `flye_read_type`. The public example is *Escherichia coli* C-1 (`test01`). [Example reads](https://zenodo.org/records/940733)

Start from the [public sample sheet](examples/samples.tsv). Run once from the repository root, then edit the local tables for your study.

```bash
mkdir -p data/raw data/meta refs/databases
cp -n examples/samples.tsv data/meta/
```

Git ignores local inputs in `data/` and local documents in `docs/`. Keep downloaded databases in `refs/databases/`. Git ignores reference files under `refs/` unless explicitly listed in `.gitignore`. The sample sheet resolves `control_ref` relative to `refs/`. The public test01 read checksums are in [examples/test01.md5](examples/test01.md5).

Run these commands from the repository root. The Python 3.12 environment installs QUAST from a checksum-verified upstream source archive. The first installation requires network access.

```bash
mamba env create -f envs/environment.yml
conda activate bact-assembly
```

## Choose a workflow

Replace `sample02` with your sample ID. Each workflow evaluates and exports its final assembly.

| Reads or comparison | Command | Example output |
|---|---|---|
| Illumina paired-end | `bash workflows/spades.sh sample02` | `sample02.spades.fasta` |
| Nanopore | `bash workflows/flye.sh sample02 ont` | `sample02.flye.fasta` |
| PacBio HiFi | `bash workflows/flye.sh sample02 hifi` | `sample02.flye_hifi.fasta` |
| Illumina + Nanopore | `bash workflows/unicycler.sh sample02` | `sample02.fasta` |
| Compare the automatically selected k with the next larger candidate | `bash workflows/unicycler_auto_next1.sh sample02` | `sample02.fasta` and, if a larger candidate exists, `sample02_k<K>.fasta` |

By default, fastp trims short reads before assembly. Long reads go directly into assembly after quality assessment. Set thread counts, the SPAdes memory budget and tool options in the [analysis configuration](config/analysis.sh). Set directory locations in the [path configuration](config/paths.sh).

## Retrieve and review results

- **Final sequences** retain the assembler's contigs and identifiers. For SPAdes, the exported file is a copy of `contigs.fasta`. Check the evaluation evidence before treating an assembly as closed. Both `test01` hybrid assemblies include the PhiX control, so select the target sequences before annotation.
- **Supporting evidence** is organized by sample under `results/`. Look in `01_qc/<sample>/` for read quality, `02_assembly/<sample>/` for native assembly graphs, and `03_evaluation/<sample>/` for QUAST results, summaries and junction evidence where available. For a k-mer comparison, review `contigs.tsv` and `differences.tsv` in the sample's `unicycler_auto_next1/` evaluation directory before choosing an assembly.
- **Existing assemblies** can be evaluated or exported directly. Re-exporting identical content is safe. Archive a previous delivery before replacing it with different content under the same name. Workflows reuse eligible steps with matching completion records. To reassemble a historical sample that lacks a matching record, use a separate results directory.

```bash
bash scripts/evaluation/evaluate.sh test01 unicycler
python scripts/assembly/export_genome.py results/02_assembly/test01/unicycler results/04_complete_genome
```

### CheckM2 database and macOS compatibility

To estimate completeness and contamination separately, prepare the CheckM2 database. For a fresh installation, download it with `checkm2 database --download --path refs/databases`. On macOS, activate the project environment and run these commands from the repository root.

```bash
python envs/fix_checkm2_macos.py
checkm2 database --setdblocation refs/databases/CheckM2_database/uniref100.KO.1.dmnd
checkm2 testrun --threads 4
```

## License

Original code and documentation are available under the [MIT License](LICENSE). Third-party software and publications retain their original licenses. The k-mer comparison helper imports Unicycler modules distributed under [GPL-3.0-or-later](https://github.com/rrwick/Unicycler/blob/main/LICENSE).
