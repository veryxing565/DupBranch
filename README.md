# DupBranch

Trace gene duplications from an ancestral node to a living species. DupBranch combines OrthoFinder gene trees with gene order across genomes to classify events as whole-genome (WGD), tandem, proximal, segmental or transposed duplications. A gene can retain several events and types.

## Install with Conda

Download the [source ZIP](https://github.com/veryxing565/DupBranch/archive/refs/heads/main.zip), extract it and open a terminal in the folder containing `environment.yml`.

```bash
conda env create -f environment.yml
conda activate dupbranch
```

Conda installs Python, NumPy and the local package. No separate OrthoFinder installation is needed to read existing results.

## Quick start

Try the included example first. The last command shows two events for gene A1.

```bash
dupbranch build demo/Results_demo demo/GFF --wgd N1
dupbranch search --gene A1
```

For your data, use a rooted OrthoFinder results directory and one `Species.gff3` per species. Match species names and use one protein per gene. Replace the example paths, node and species below.

```bash
dupbranch map Results_Jan01
dupbranch build Results_Jan01 annotations --after N0 -o study
dupbranch search study --species Brassica_oleracea
```

Use `--wgd NODE` only for a known WGD on the branch entering NODE. The prior fills eligible unresolved events on that branch by default. Add `--wgd-prior off` to require independent evidence.

Open `summary.tsv` for species counts or `results.tsv` for individual events. Search uses the saved database. For gene sets, use `dupbranch search study --set genes.txt` with one ID per line. Add `--family-test ordinary` when selecting whole families.

[User guide](docs/manual.md) · [MIT license](LICENSE)
