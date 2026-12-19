# DupBranch user guide

Run commands from the repository root after [installation](../README.md). Use a new output directory for each build.

## Map the tree

`dupbranch map` accepts an OrthoFinder results directory, a labeled Newick species tree, a DupBranch run directory or a DupBranch database. It prints a text tree by default. Use `-o tree.svg` for a black-and-white tree with node and species names only. Use `--node N2` to select a subtree. Branch lengths show topology only. The original node names are preserved.

## Build a catalog

Supply an OrthoFinder results directory and a GFF3 directory. The following paths are relative to the OrthoFinder directory.

| File | Purpose |
| --- | --- |
| `Species_Tree/SpeciesTree_rooted_node_labels.txt` | Rooted species tree with named internal nodes |
| `Gene_Duplication_Events/Duplications.tsv` | Duplication splits and support |
| `Orthogroups/Orthogroups.tsv` | Orthogroup membership |
| `Resolved_Gene_Trees/Resolved_Gene_Trees.txt` | Resolved trees. Separate tree files ending in `.txt` in the same directory are also supported. |
| `Orthogroups/Orthogroups_UnassignedGenes.tsv` | Optional unassigned genes |

Use one representative protein per gene when running OrthoFinder. Match species names across inputs. Give each species a file named `Species.gff3`, `Species.gff` or `Species.longest.gff3`, optionally compressed with `.gz`. Include gene features with IDs. DupBranch uses `ID`, `Parent`, `locus_tag`, `gene_id`, `protein_id` and `transcript_id` for mapping. Ambiguous mappings, duplicate proteins and missing required trees cause errors. Empty split sides and splits inconsistent with the resolved tree are excluded.

### Branches and evidence

- The default build covers the full tree. `--after N2` includes branches descending from N2 and excludes the branch entering N2. A full build allows you to narrow the range with `search --after` later.
- `--wgd N10` registers the branch entering N10. Repeat the flag for separate branches. Alternatively, use `--wgd-controls` with TSV fields `branch_id` and `reference`. A branch ID has the form `N6->N10`.
- `--wgd-prior on` is the default. On a registered branch it assigns WGD to eligible events lacking diagnostic positional evidence and conflicting evidence. `--wgd-prior off` disables this inference and retains WGD calls with independent support. A path without a registered WGD branch has no WGD enrichment test.
- By default, gene order is measured within each GFF sequence. A sequence name alone cannot establish chromosome completeness. Use `--chromosomes` with TSV fields `species`, `seqid` and `chromosome` for all species to exclude unplaced sequences from positional inference.
- `--correspondences` accepts an optional AWGDS table with `node`, `passes`, `left_target`, `right_target`, `left_chromosome_1`, `left_chromosome_2`, `right_chromosome_1`, `right_chromosome_2` and `common_events`. Chromosome IDs must match the input. Only passing records on registered branches are used.
- `--min-support 0.5` sets the minimum event support. `--gap 10` sets the maximum number of intervening genes for proximal pairs and within-side arrays. `--window 10` sets the neighbor search radius.
- For comparison runs, `--single SPECIES` masks positional and outgroup evidence from other genomes. Developers can use `--input DIR` to read the legacy normalized input format and `--keep-work` to retain intermediate tables.

DupBranch checks the resolved gene-tree split and retention of both copy groups on the assigned species-tree branch. On an internal branch, both groups must occur in two immediate descendant lineages. It then evaluates arrays on each side, separation between groups, ordered collinearity, chromosome correspondence and outgroup direction. Each species contributes at most one vote. Immediate descendant lineages receive equal budgets. A reference with an occupied donor and an empty recipient gives full transposition evidence. A call inferred from multiple incomplete references spends half a vote. Direct directions take priority within each split. A conflict among equally strong donors remains unresolved. The confidence discount affects competing classes without removing isolated partial calls. The program links genes to events using direct evidence, nested duplications and evidence from other species.

Each OrthoFinder family split defines a source event. Normalized data can preserve an existing cross-family `event_id`. Many family events may reflect one genome doubling. Counting WGD-labeled events does not count independent genome doublings.

### Output files

| File | Contents |
| --- | --- |
| `summary.tsv` | One row of counts per species |
| `results.tsv` | A portable table of gene-event links with fields for manual review |
| `dupbranch.sqlite` | A query database with input checksums and run settings |

Use `--split-table` to replace the large table with separate `results/Species.tsv` files. The program refuses to overwrite an existing directory. Intermediate files are removed after a successful build unless `--keep-work` is enabled.

In the summary, `duplicated` counts genes with at least one supported event and `multiple` counts genes with more than one. `no_type`, `partial` and `complete` count genes with none, some or all of their events classified. Each type counts distinct genes. Types can overlap. `prior_only` counts genes whose WGD assignment depends entirely on the prior. `events` and `unclassified_events` count distinct event IDs per species. A shared ancestral event can occur in several species totals.

## Search existing results

Search reads DupBranch results directly. OrthoFinder files and annotations are only needed to build a new catalog. Both search modes print to standard output. Use `--detail` for full evidence or `--tsv` for tab-separated output that you can redirect to a file.

| Input | How it is read |
| --- | --- |
| Build directory or `dupbranch.sqlite` | Original calls in the read-only database. Edits to a neighboring TSV are ignored. |
| Standalone `results.tsv` or one complete species table | Original rows and any reviews in the table, loaded in memory. The file can be moved or renamed. |
| `--review edits.tsv` | Apply event-level edits in memory. Required columns are `event` and `review_type`. The `note` column is optional. |

`summary.tsv` is a report for reading. It lacks the links required for a query. The older `genes.tsv` and `events.tsv` files also lack these links when used individually.

~~~bash
dupbranch build --from-run spiders_old -o spiders
dupbranch build --from-run spiders_old --split-table -o by_species
dupbranch search spiders --gene Ptep005076 --detail
dupbranch search spiders --review edits.tsv --set candidates.txt
dupbranch search reviewed.tsv --set candidates.txt --background tested.txt
dupbranch search reviewed.tsv --set candidates.txt --controls other_genes.txt
~~~

`build --from-run` exports review tables from an existing 0.7 database. The source run stays unchanged.

### Review a copy of the results table

Keep the header and all rows for the species of interest. Preserve IDs as text and save the file as UTF-8 tab-separated text. You can sort rows. Edit only `review_type` and `note`. Use `--split-table` for large catalogs.

Each row represents a gene and an event. A gene without a supported event has a placeholder row with an empty `event`. Reviews cannot add new events. The `type` field records the gene assignment under the build settings. The `event_type` field records the event assignment before the WGD prior is applied.

Enter the decision once on any row with the event ID. It applies to all linked members of that event in the query, including targets, controls and members with uncertain assignments. Other events involving the same gene keep their own calls. You cannot remove a single member with an event-level review.

| `review_type` | Action |
| --- | --- |
| Leave blank | Keep the automatic assignment. A note alone adds an annotation. |
| `wgd` | Assign whole-genome duplication on a registered branch. |
| `tandem` | Assign tandem duplication. |
| `proximal` | Assign proximal duplication. |
| `segmental` | Assign segmental duplication. |
| `transposed` | Assign transposed duplication. |
| `unclassified` | Keep the event and clear its type, even if the prior is on. |
| `reject` | Remove this event from the query. A gene with no remaining events leaves the duplicated background. |

Review labels are case-insensitive. Manual decisions take precedence over the prior. Conflicting reviews, duplicate links, incomplete species records and invalid labels produce errors. Search never writes reviews to the database or updates the original `summary.tsv`.

### Read a gene history

Use `--gene` with a gene ID or an OrthoFinder sequence ID. Specify `--species` for ambiguous IDs. The compact view gives the branch, type, evidence and event ID. The detail view adds every traversed branch, orthogroup, gene-tree node, split side and supporting information. Voting species may disagree. Events on the same branch are ordered only where nesting supports that order. A missing record does not prove that a duplication never occurred.

### Define the target set and background

Use UTF-8 text files with one ID per line and no header. Empty lines and lines starting with `#` are skipped. Repeated IDs and aliases of the same gene count once. Unknown IDs, mixed species or an empty comparison group produce errors.

- `--set` selects genes from one species. By default, the background consists of genes tested by OrthoFinder with a supported duplication on the path. This includes genes with unclassified duplications. Legacy normalized inputs without a `tested` field assume all mapped genes were tested.
- `--background` supplies the tested genes for the analysis. Include all eligible targets. Alternatively, `--controls` supplies only comparison genes, disjoint from the target set. The two flags are mutually exclusive.
- `--unit gene` counts each gene once per type across its full history. `--unit family` counts an orthogroup once if any eligible member has the type. This sensitivity check excludes genes without a unique orthogroup and families spanning both the target set and remaining background.
- By default, the compact view uses the stored WGD prior setting and flags conclusions that change under the alternative setting. Where eligible events exist, `--detail` or `--tsv` shows both settings. Supply `--wgd-prior on` or `--wgd-prior off` to select one.

## Interpret the enrichment results

The compact table reports hits in the eligible targets (A) and full background (B), including A. The remainder R consists of B minus A. Let n and r be the sizes of A and R. Let x and y count hits for the type in A and R, respectively.

~~~text
odds(h, s) = (h + 0.5) / (s - h + 0.5)
C          = log2(odds(x, n) / odds(x + y, n + r))
C_rest     = log2(odds(x, n) / odds(y, r))

                  Hit    No observed hit
Targets A           x        n - x
Remainder R         y        r - y
~~~

C compares the target set to the full background. C = 1 means twice the smoothed odds. C_rest compares the targets to the disjoint remainder. They can differ appreciably when the targets make up much of the background. Positive values indicate higher odds and negative values indicate lower odds. A conflict with the raw direction is flagged as `sparse`. With all hits or no hits, the effect is unavailable and the test uses P = 1.

A two-sided Fisher exact test uses raw counts from the two disjoint groups. The 0.5 adjustment applies only to the effect estimates. Benjamini-Hochberg correction applies across tested types within each species, gene set, counting unit and prior setting. The FDR column shows the adjusted P value. A star in the detailed view indicates a consistent observed direction with q < 0.05. Analyses of several sets or species may require a broader correction.

Family dependence, annotation differences and selection bias can affect inference. Different significance results in two species do not establish a difference between lineages. DupBranch keeps unclassified events distinct from positional observations and transposed duplications.

### Assess unclassified events

The detailed and TSV views show a sensitivity analysis for each type. `u_set` and `u_rest` count additional eligible units that could receive the type. Existing hits cannot be counted twice. A member with an uncertain link to a classified event can receive only that event's type. An unclassified event can receive any eligible type. WGD requires a registered branch.

- The lower bound assigns every possible additional hit to R and none to A. The upper bound does the reverse. These are conservative outer bounds. Shared events can make some combinations impossible.
- `Tip C` is the smallest number of extra hits needed to reach or cross zero under those bounds. For example, `A+3` means three extra target hits and `rest+5` means five extra remainder hits. `stable` means the available additions cannot reverse C.
- `higher_all` and `lower_all` mean that both effect measures and the raw direction agree throughout the range. `uncertain` means the direction is not guaranteed. `unchanged` means no unresolved unit can add a hit.
- These bounds apply to recorded unresolved assignments. They do not estimate confidence intervals, test significance under every assignment or account for missed duplications, incorrect calls or misplaced branches. Examine WGD prior sensitivity separately.

### Whole-family target sets

The Conda environment includes NumPy. For a pip-only installation use `python -m pip install ".[match]"`. The original search and build commands do not require NumPy.

```bash
dupbranch search RUN --set target.txt --background background.txt --species Brassica_rapa --family-test ordinary
dupbranch search RUN --set target.txt --background background.txt --species Brassica_rapa --family-test matched --wgd-prior off --tsv
```

For CAFE5, target.txt should contain all current members of terminal significantly expanded orthogroups. background.txt should contain all genes represented in tested families for that species, including targets. Both queries retain genes with at least one supported duplication in the requested interval. A tested gene with no historical label stays in the denominator if it has a supported event. The legacy Fisher option treats genes as independent. Use the family test for orthogroup-selected sets. It rejects partially selected eligible families instead of silently treating members as independent. The command works with a catalog or a portable table. It prints to stdout.

Ordinary compares with the full eligible background. Matched standardizes to the distribution of current family size and earliest duplication position in the selected set. It excludes strata without comparison families. This changes the scientific question and may remove real expansion-related signals. The two designs can be reported together. Use --tsv for sensitivity fields. The search q is corrected within one species and prior view. Adjust separately when testing across species.

EI is a smoothed log2 odds ratio. A positive sign indicates enrichment. An Enriched or Depleted label in compact family output requires q below 0.05. An asterisk means that unresolved memberships can erase the raw rate contrast in a worst case. Output is conditional on recorded events and does not prove adaptation.

## Species summary

Run `dupbranch search RUN --species NAME` using the exact name in summary.tsv.
Each event is counted once on the path after the start node. The Genes column
counts distinct genes per type from their own assignments. A gene may occur in
several rows. A classified event can have genes whose copy assignment is uncertain.
Unclassified genes have at least one unresolved assignment. Genes with no assigned
type have no classified assignments at all. Use --detail for prior and multiple
event counts, or --tsv for numeric output. Use --after to shorten the path.
Gene-set EI is the log2 odds ratio (C in Fisher exports). Expected is the
background percentage, weighted by target strata when matching. Family tests
print the saved prior mode by default. Use --detail or --tsv to inspect both
modes where applicable, or --wgd-prior to select one.
