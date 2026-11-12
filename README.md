# BranchLoom

Builds maximum-likelihood trees from DNA (GTR) or protein (LG) alignments with gamma rate classes, a BIONJ start tree, NNI and SPR search, and duplicate collapse.

| Fact | Value |
| --- | --- |
| Category | phylo |
| Built by | GPT-6.1 Sol (xhigh) |
| Source | C++; 621 lines of code |

Rank 9 of 24 in the phylo Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 76.0 | 82.4 |
| Quality | 95.0 | 94.3 |
| Speed | 0.0 | 36.5 |

## How it works

![BranchLoom, phylo, 14 stages: Encode the alignment; Set DNA rates; Set protein rates; Set gamma rates; Fit pair distances; Join nearest clusters; Score weighted site patterns; Fit branch lengths; Assign site rate categories; Score local rearrangements; Improve adjacent splits; Prune and regraft subtrees; Perturb and reoptimise; Validate and write the tree](docs/flow.svg)

*Figure 1. How BranchLoom works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

The program reads an aligned FASTA, collapses identical sequences, and treats the data as protein when it finds amino-acid letters.
DNA uses GTR with fitted exchangeabilities and frequencies, and protein uses the published LG exchangeabilities and frequencies.
Four discrete gamma categories model rate variation, and the shape is fitted by golden-section search.
Pairwise distances maximize the likelihood over a grid on up to 4,000 DNA or 8,000 protein sites, and BIONJ with distance variances builds the start tree.
Likelihoods use Felsenstein pruning with cached directional messages, and branch lengths use safeguarded Newton steps.
The search alternates NNI, five-branch NNI, SPR with radius 3 to 5 plus distant targets from ancestral-state profiles, and weak-edge perturbation.
For large inputs it assigns each site its most probable gamma category, then checks the tree against the full mixture likelihood.
The search stops at a wall-clock budget.

## Design compared with established tools

![BranchLoom ranks 9 of 24 in phylo (Combined 76.0, SOTA baseline 82.4). It uses 13 ontology methods; 1 are outside the reference library (1 published in field).](docs/ontology.svg)

*Figure 2. BranchLoom beside the established phylo tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to BranchLoom. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for phylo.

### Run it on your own data

You need a multiple sequence alignment of DNA sequences or of protein sequences as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `msa.fasta` | The alignment as FASTA text, not compressed. All sequences have the same length, and `-` marks a gap. Each header line holds only the sequence name, and each name occurs once. |

The command is the same for DNA and for protein: the tool tells the two apart itself.
The benchmark alignments were simulated: 500 to 10,000 sequences, a few hundred to about 41,000 columns, and no letters other than the four bases or the twenty amino acids.
Alignments of real sequences, ambiguity codes such as `N` or `X`, and other sizes are untested.
If the headers of your alignment carry a description after the name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' alignment.fasta > msa.fasta
```

Build the tool once:

```bash
(cd phylo-branchloom/tool && bash build.sh)
```

Run the tool with three arguments: the alignment, the output file and the number of threads.

```bash
bash phylo-branchloom/tool/run.sh msa.fasta tree.nwk 8
```

`tree.nwk` holds one tree in Newick format, with branch lengths and the sequence names of the alignment.
The tree is unrooted and fully resolved.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `58cf743a5ad1aa5789a3dad1ead6088ebf49d43ff3505dfcdaa1b9ec69f70527`.
Catalog key: `phylo/agent/gpt-6.1-sol/58cf743a5ad1aa5789a3dad1ead6088ebf49d43ff3505dfcdaa1b9ec69f70527`.

Code overlap with established packages: 3.0%.


## License

See [LICENSE](LICENSE).
