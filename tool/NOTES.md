# Maximum-likelihood tree builder

`./build.sh` builds the C++17/OpenMP executable locally. `./run.sh <msa.fasta> <out.nwk> <threads>` performs inference. No downloads, Python packages, bioinformatics executables, external model files, or GPU are required. All inference code is an independent implementation in `main.cpp`.

## Models and likelihood

DNA uses GTR with fitted exchangeabilities, stationary frequencies, and gamma shape. Proteins use the published LG exchangeability matrix and LG equilibrium frequencies, with fitted gamma shape. Four equiprobable gamma categories use the conditional mean rate in each bin. The gamma shape is bounded to [0.06, 12]. Ordinary optimized edges are bounded to [1e-6, 8] expected substitutions per site. Gaps and ambiguous residues are missing observations.

The reversible rate matrix is normalized to mean rate one and diagonalized with an independently implemented symmetric Jacobi eigensolver. Felsenstein pruning uses conditional likelihood vectors in floats, with separate double-precision log scaling for each site and category. Branch contractions, log likelihoods, and first and second derivatives use doubles. Safeguarded Newton steps optimize branch lengths. Model parameters use bounded log-coordinate searches, alternating with branch optimization. Exchangeability updates jointly rescale branch lengths to avoid a redundant global rate-scale penalty.

There are two search modes. The full four-category mixture is always used for initial fitting and final validation. The early path fits up to 700 DNA or 500 protein columns, performs two NNI passes, refits gamma shape, and estimates rate probabilities using every input column. It requires at least 200 distinct sequences, confident posteriors, representation of all four categories, and a memory check. On sufficiently informative alignments, per-site posterior rate probabilities are very concentrated. If their mean maximum exceeds 0.995 and all categories are represented, the main search uses the most probable gamma category at every input column. These assignments are refreshed after topology/model changes. This is a classification-likelihood approximation to G4, retaining among-site rate variation while reducing likelihood storage and arithmetic by approximately fourfold. The resulting tree/model tuple is checked against the starting tuple with the complete G4 mixture over every input column. Low-confidence cases retain four-category pruning throughout.

For alignments too large to cache in four-category form, initial model fitting uses a deterministic, evenly spaced site sample. Subsequent assigned-category search uses the entire alignment when it fits the memory bound. Final G4 refinement streams contiguous blocks of at most 2,048 columns, so it evaluates every column without holding the entire G4 cache in RAM. It scores NNI alternatives, checks batches against the full alignment likelihood, and accepts damped branch-length updates only after a complete likelihood check. Gamma shape is also checked on the complete alignment. This is a heuristic ML search, with no claim of finding the global optimum.

## Starting trees and topology search

Pairwise evolutionary distances maximize a reversible-model likelihood on observed overlap. The first distance calculation integrates a continuous gamma distribution; an optional second starting tree uses the fitted discrete G4 model. Distances use up to 4,000 DNA or 8,000 protein columns, spread evenly across the alignment. A log-spaced distance grid and local interpolation accelerate pair optimization. Coverage-adjusted distance variances feed a BIONJ reduction. Up to 1,600 active clusters use a global NJ criterion search; larger problems use reciprocal row minima, followed by the exact smaller reduction.

Long alignments interleave bounded fast-NNI runs with five-branch optimization. Model parameters and rate assignments are revisited as the topology improves. Interrupted SPR passes retain their edge cursor so later passes cover unfinished regions. Model/branch cleanup has reserved time before complete-mixture validation, and freed caches are trimmed between data-layout changes and streaming refinement on glibc.

Search alternates:

* Fast likelihood NNI, optimizing the central edge for both alternative resolutions.
* Five-branch NNI, optimizing the central and four surrounding branches; the final pass also tests alternatives outside the quick likelihood window.
* Subtree pruning and regrafting over neighborhoods of radius 3–5 and distant candidate edges. New attachment branches and, for long alignments, the old attachment connector are optimized by likelihood.
* Distant candidates from nearest observed sequences and posterior ancestral-state profiles. Profile comparisons use packed state bitmaps on 128 sampled patterns, avoiding quadratic likelihood placement scans.
* Weak-edge stochastic NNI perturbations followed by likelihood hill climbing; the best likelihood tree is retained.

A small, interleaved site sample screens clearly poor SPR proposals with a paired site-likelihood variance bound. It is only a screening calculation: accepted moves must improve the main search likelihood. Screening samples change between passes.

Directed likelihood caches are invalidated along their actual tree dependencies after branch changes and rearrangements. Exact duplicate sequences are collapsed for inference and expanded into resolved zero-length binary subtrees at output. An alignment with no conflicting observed states has its analytical zero-branch solution. Output is unrooted Newick with a degree-three presentation root (except the two-distinct-sequence edge representation), quoted FASTA identifiers, branch lengths, and every input taxon. FASTA identifiers are the first whitespace-delimited header token.

## Resources and stopping

There is no GPU implementation. OpenMP uses at most the requested thread count. Site kernels use at most four workers, which tested faster than eight for these small matrix operations; pair distances, NJ scans, and profile candidate generation can use the full requested count. The build links the C++ runtime statically to avoid a compiler/runtime version mismatch.

The search maintains a valid output checkpoint. Default internal wall budgets are 6,200 seconds below 5,000 distinct taxa and 36,000 seconds at or above that size, leaving space below the task's hard limits. The cache budgets guide site sampling and assigned-rate eligibility; full G4 checks use bounded blocks. Optional development variables are `TREEBUILD_SECONDS`, `TREEBUILD_SITES` (full-mixture warm-start sampling; assigned-rate search still uses all columns), and `TREEBUILD_VERIFY=1` (recompute likelihood caches to audit invalidation). They are not needed for normal use.

## Research references

These are mathematical/model references, not software implementation sources. No competing program code was copied, linked, or vendored.

* Felsenstein (1981), likelihood pruning: https://pubmed.ncbi.nlm.nih.gov/7288891/ — DOI 10.1007/BF01734359.
* Yang (1994), conditional-mean discrete gamma categories and fixed-rate approximations: https://pubmed.ncbi.nlm.nih.gov/7932792/ — DOI 10.1007/BF00160154.
* Gascuel (1997), BIONJ variance reduction: https://pubmed.ncbi.nlm.nih.gov/9254330/ — DOI 10.1093/oxfordjournals.molbev.a025808.
* Le and Gascuel (2008), published LG model parameters: https://pubmed.ncbi.nlm.nih.gov/18367465/ — DOI 10.1093/molbev/msn067.

## Development checks and commands

All commands below were run from writable `work/`. Output trees, logs, temporary binaries, generated tests, and the custom scoring script were kept outside `treebuild/`. The supplied task and scorer were read with `cat ../TASK.md` and `cat ../score.py`. The official scorer imports unavailable dependencies; local RF checks used an independent Newick parser and unrooted split sets (`dev_check.py`). Development truth was used only for checks and was never included in inference code.

Build and supplied development alignment:

```sh
./treebuild/build.sh
./treebuild/run.sh ../dev/mini/msa.fasta mini_initial.nwk 8 >mini_initial.stdout 2>mini_initial.log
./treebuild/run.sh ../dev/mini/msa.fasta mini_model.nwk 8 >mini_model.stdout 2>mini_model.log
./treebuild/run.sh ../dev/mini/msa.fasta mini_spr.nwk 8 >mini_spr.stdout 2>mini_spr.log
TREEBUILD_SECONDS=30 TREEBUILD_VERIFY=1 ./treebuild/run.sh ../dev/mini/msa.fasta mini_screen.nwk 2 >mini_screen.stdout 2>mini_screen.log
TREEBUILD_SECONDS=60 TREEBUILD_VERIFY=1 ./treebuild/run.sh ../dev/mini/msa.fasta mini_refine.nwk 8 >mini_refine.stdout 2>mini_refine.log
TREEBUILD_SITES=300 TREEBUILD_SECONDS=90 TREEBUILD_VERIFY=1 ./treebuild/run.sh ../dev/mini/msa.fasta mini_full.nwk 4 >mini_full.stdout 2>mini_full.log
TREEBUILD_SITES=300 TREEBUILD_SECONDS=30 ./treebuild/run.sh ../dev/mini/msa.fasta mini_full3.nwk 4 >mini_full3.stdout 2>mini_full3.log
TREEBUILD_SECONDS=30 TREEBUILD_VERIFY=1 ./treebuild/run.sh ../dev/mini/msa.fasta mini_anc.nwk 8 >mini_anc.stdout 2>mini_anc.log
TREEBUILD_SECONDS=60 TREEBUILD_VERIFY=1 ./treebuild/run.sh ../dev/mini/msa.fasta mini_stoch.nwk 8 >mini_stoch.stdout 2>mini_stoch.log
TREEBUILD_SECONDS=30 TREEBUILD_VERIFY=1 ./treebuild/run.sh ../dev/mini/msa.fasta mini_k4.nwk 8 >mini_k4.stdout 2>mini_k4.log
TREEBUILD_SECONDS=30 TREEBUILD_VERIFY=1 ./treebuild/run.sh ../dev/mini/msa.fasta mini_freq.nwk 8 >mini_freq.stdout 2>mini_freq.log
python3 dev_check.py ../dev/mini/true.nwk mini_initial.nwk
python3 dev_check.py ../dev/mini/true.nwk mini_freq.nwk
```

An independent C++ test generator (`simulate.cpp`, outside the submission) generated random binary trees, DNA GTR/protein LG sequences, gamma rate categories, and optional missing observations. It reused model parameters for simulation, but validation also included an independent numerical calculation described below. Exact generation commands:

```sh
g++ -O3 -march=native -ffast-math -fopenmp -std=c++17 -static-libstdc++ -static-libgcc simulate.cpp -o simulate
./simulate 1000 1000 4 synth1000dna 12
./simulate 1000 1200 20 synth1000aa 13 0.2
./simulate 10000 500 4 synth10000dna 14
./simulate 1000 6000 20 synth1000aa6000 15 0.6
./simulate 1250 41000 20 synth1250aa41000 16 0.8
./simulate 10000 500 20 synth10000aa 17 0.2
./simulate 240 1200 20 synth240aa 18 0.5
```

Selected larger execution checks (some earlier versions used shorter or fewer search passes):

```sh
TREEBUILD_SECONDS=240 ./treebuild/run.sh synth1000dna.fa synth1000dna.nwk 8 >synth1000dna.stdout 2>synth1000dna.log
TREEBUILD_SECONDS=300 ./treebuild/run.sh synth1000aa.fa synth1000aa.nwk 8 >synth1000aa.stdout 2>synth1000aa.log
TREEBUILD_SECONDS=300 ./treebuild/run.sh synth1000dna.fa synth1000dna_global.nwk 8 >synth1000dna_global.stdout 2>synth1000dna_global.log
TREEBUILD_SECONDS=180 TREEBUILD_VERIFY=1 ./treebuild/run.sh synth10000dna.fa synth10000dna.nwk 8 >synth10000dna.stdout 2>synth10000dna.log
TREEBUILD_SECONDS=180 ./treebuild/run.sh synth1000dna.fa synth1000dna_twostart.nwk 8 >synth1000dna_twostart.stdout 2>synth1000dna_twostart.log
TREEBUILD_SECONDS=600 TREEBUILD_VERIFY=1 ./treebuild/run.sh synth1000dna.fa synth1000dna_final.nwk 8 >synth1000dna_final.stdout 2>synth1000dna_final.log
TREEBUILD_SECONDS=600 ./treebuild/run.sh synth1000dna.fa synth1000dna_refit.nwk 8 >synth1000dna_refit.stdout 2>synth1000dna_refit.log
TREEBUILD_SECONDS=240 ./treebuild/run.sh synth1000dna.fa synth1000dna_scaled.nwk 8 >synth1000dna_scaled.stdout 2>synth1000dna_scaled.log
TREEBUILD_SECONDS=240 TREEBUILD_VERIFY=1 ./treebuild/run.sh synth1000dna.fa synth1000dna_cat.nwk 8 >synth1000dna_cat.stdout 2>synth1000dna_cat.log
TREEBUILD_SECONDS=600 TREEBUILD_VERIFY=1 ./treebuild/run.sh synth1000dna.fa synth1000dna_cat_final.nwk 8 >synth1000dna_cat_final.stdout 2>synth1000dna_cat_final.log
TREEBUILD_SITES=2000 TREEBUILD_SECONDS=600 TREEBUILD_VERIFY=1 ./treebuild/run.sh synth1000aa6000.fa synth1000aa6000.nwk 8 >synth1000aa6000.stdout 2>synth1000aa6000.log
TREEBUILD_SITES=2000 TREEBUILD_SECONDS=600 TREEBUILD_VERIFY=1 ./treebuild/run.sh synth1000aa6000.fa synth1000aa6000_v2.nwk 8 >synth1000aa6000_v2.stdout 2>synth1000aa6000_v2.log
TREEBUILD_SITES=2000 TREEBUILD_SECONDS=600 TREEBUILD_VERIFY=1 ./treebuild/run.sh synth1000aa6000.fa synth1000aa6000_assigned.nwk 8 >synth1000aa6000_assigned.stdout 2>synth1000aa6000_assigned.log
TREEBUILD_SECONDS=600 TREEBUILD_VERIFY=1 ./treebuild/run.sh synth1000aa6000.fa synth1000aa6000_early.nwk 3 >synth1000aa6000_early.stdout 2>synth1000aa6000_early.log
TREEBUILD_SITES=1000 TREEBUILD_SECONDS=900 TREEBUILD_VERIFY=1 ./treebuild/run.sh synth1250aa41000.fa synth1250aa41000.nwk 8 >synth1250aa41000.stdout 2>synth1250aa41000.log
TREEBUILD_SECONDS=900 TREEBUILD_VERIFY=1 ./treebuild/run.sh synth10000aa.fa synth10000aa.nwk 8 >synth10000aa.stdout 2>synth10000aa.log
TREEBUILD_SECONDS=1200 ./treebuild/run.sh synth1250aa41000.fa synth1250aa41000_early.nwk 4 >synth1250aa41000_early.stdout 2>synth1250aa41000_early.log
TREEBUILD_SECONDS=600 ./treebuild/run.sh synth1000dna.fa synth1000dna_early_final.nwk 8 >synth1000dna_early_final.stdout 2>synth1000dna_early_final.log
```

Numerical and memory checks:

```sh
g++ -O3 -ffast-math -march=native -std=c++17 -fopenmp -static-libstdc++ -static-libgcc numeric_check.cpp -o numeric_check
python3 check_numeric.py >numeric_check.log 2>&1
g++ -O3 -ffast-math -march=native -std=c++17 -fopenmp -static-libstdc++ -static-libgcc cat_check.cpp -o cat_check
TREEBUILD_VERIFY=1 ./cat_check ../dev/mini/msa.fasta mini_k4.nwk mini_cat_check.nwk >mini_cat_check.stdout 2>mini_cat_check.log
TREEBUILD_VERIFY=1 ./cat_check synth1000aa6000.fa synth1000aa6000_v2.nwk aa_cat_check.nwk >aa_cat_check.stdout 2>aa_cat_check.log
g++ -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fopenmp -std=c++17 -static-libstdc++ -static-libgcc -static-libasan -static-libubsan treebuild/main.cpp -o debug_tree
TREEBUILD_SECONDS=30 TREEBUILD_SITES=300 TREEBUILD_VERIFY=1 ./debug_tree ../dev/mini/msa.fasta mini_sanitized.nwk 2 >mini_sanitized.stdout 2>mini_sanitized.log
TREEBUILD_SECONDS=90 TREEBUILD_VERIFY=1 ./debug_tree synth240aa.fa synth240aa_debug.nwk 1 >synth240aa_debug.stdout 2>synth240aa_debug.log
g++ -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fopenmp -std=c++17 -static-libstdc++ -static-libgcc -static-libasan -static-libubsan cat_sanitize.cpp -o cat_sanitize
TREEBUILD_VERIFY=1 ./cat_sanitize ../dev/mini/msa.fasta mini_k4.nwk cat_sanitized.nwk >cat_sanitized.stdout 2>cat_sanitized.log
```

`check_numeric.py` uses only Python's standard library: a scaling-and-squaring Taylor matrix exponential and direct enumeration of internal states on four-taxon trees. DNA/protein likelihood errors were below 2e-7; branch-gradient errors below 5e-7; second-derivative errors below 4e-6. Gamma means at shape 0.5 also matched an independent normal-CDF formula to 2e-15. Assigned-rate pruning matched the selected G4 category calculation within 5e-5 log-likelihood units on the 6,000-column protein test. Cache audits have shown differences at numerical roundoff. Dedicated input checks covered constant alignments, all-missing observations, duplicate sequence expansion, and two/three distinct-sequence cases.

The 1,250-taxon, 41,000-column, 80%-missing stress check completed with all taxa in 795 seconds under its 900-second development budget; sampled peak resident memory was about 15 GiB. This was a deliberately shortened diagnostic run, not an estimate of final accuracy or a claim about hidden benchmark results.


## Final rebuild and regression checks

The source-only copy was built and tested with these exact commands:

```sh
mkdir -p fresh_check/treebuild
cp treebuild/main.cpp treebuild/build.sh treebuild/run.sh treebuild/NOTES.md fresh_check/treebuild/
./fresh_check/treebuild/build.sh
TREEBUILD_SECONDS=60 TREEBUILD_VERIFY=1 ./fresh_check/treebuild/run.sh ../dev/mini/msa.fasta fresh_check/mini.nwk 8 >fresh_check/mini.stdout 2>fresh_check/mini.log
./fresh_check/treebuild/run.sh edge_flat.fa fresh_check/flat.nwk 8 >fresh_check/flat.stdout 2>fresh_check/flat.log
./fresh_check/treebuild/run.sh edge_dups.fa fresh_check/dups.nwk 8 >fresh_check/dups.stdout 2>fresh_check/dups.log
./fresh_check/treebuild/run.sh edge_two.fa fresh_check/two.nwk 8 >fresh_check/two.stdout 2>fresh_check/two.log
python3 dev_check.py ../dev/mini/true.nwk fresh_check/mini.nwk
python3 dev_check.py fresh_check/flat.nwk fresh_check/flat.nwk
python3 dev_check.py fresh_check/dups.nwk fresh_check/dups.nwk
python3 dev_check.py fresh_check/two.nwk fresh_check/two.nwk
sha256sum treebuild/main.cpp fresh_check/treebuild/main.cpp
TREEBUILD_SECONDS=120 TREEBUILD_VERIFY=1 ./treebuild/run.sh synth240aa.fa synth240aa_final.nwk 4 >synth240aa_final.stdout 2>synth240aa_final.log
TREEBUILD_SECONDS=1800 ./treebuild/run.sh synth1250aa41000.fa synth1250aa41000_final.nwk 4 >synth1250aa41000_final.stdout 2>synth1250aa41000_final.log
g++ -O2 -Wall -Wextra -Wshadow -Wno-misleading-indentation -fopenmp -std=c++17 -fsyntax-only treebuild/main.cpp
```

The source matched SHA-256 `3cf3758ee2e52f507b2c990e665c82daa1fdb51d2643d055ab5525e5cd1099c8` in both directories. The clean-copy mini output retained all 60 identifiers and 57 nontrivial splits; local normalized RF was 0.122807. The 240-taxon protein check passed the assigned-rate workflow, cache audits, and final G4 refinement. The 10,000-taxon protein check retained all taxa and 9,997 nontrivial splits, finishing in 746 seconds under a shortened 900-second diagnostic budget.

Other helpers outside the submission evaluated likelihoods from test trees (`likelihood_check.cpp`), compared worker counts (`kernel_bench.cpp`), tested five-branch fitting (`thorough_check.cpp`), and continued search from an estimated supermatrix tree (`warm_check.cpp`). None is a runtime dependency. Additional exact commands were:

```sh
g++ -O3 -ffast-math -march=native -std=c++17 -fopenmp -static-libstdc++ -static-libgcc likelihood_check.cpp -o likelihood_check
./likelihood_check synth1000dna.fa synth1000dna.true.nwk truth_optimized.nwk search >truth_optimized.stdout 2>truth_optimized.log
./likelihood_check synth1000dna.fa synth1000dna_final.nwk estimated_true_model.nwk search >estimated_true_model.stdout 2>estimated_true_model.log
g++ -O3 -ffast-math -march=native -std=c++17 -fopenmp -static-libstdc++ -static-libgcc kernel_bench.cpp -o kernel_bench
./kernel_bench synth1000aa6000.fa synth1000aa6000.nwk >kernel_bench.stdout 2>kernel_bench.log
OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=0 ./kernel_bench synth1000aa6000.fa synth1000aa6000.nwk >kernel_passive.stdout 2>kernel_passive.log
OMP_WAIT_POLICY=ACTIVE GOMP_SPINCOUNT=300000 ./kernel_bench synth1000aa6000.fa synth1000aa6000.nwk >kernel_isolated.stdout 2>kernel_isolated.log
g++ -O3 -ffast-math -march=native -std=c++17 -fopenmp -static-libstdc++ -static-libgcc thorough_check.cpp -o thorough_check
TREEBUILD_VERIFY=1 ./thorough_check synth1000aa6000.fa synth1000aa6000_early.nwk aa_thorough.nwk >aa_thorough.stdout 2>aa_thorough.log
g++ -O3 -ffast-math -march=native -std=c++17 -fopenmp -static-libstdc++ -static-libgcc warm_check.cpp -o warm_check
./warm_check synth1250aa41000.fa synth1250aa41000_early.nwk synth1250aa41000_warm.nwk >synth1250aa41000_warm.stdout 2>synth1250aa41000_warm.log
```

The warm-start helper used an estimated tree, not its truth. No prebuilt executable is included; `build.sh` recreates it inside the copied tool directory.

The final build-script permission check used `cp treebuild/build.sh fresh_check/treebuild/build.sh`, `bash -n treebuild/build.sh treebuild/run.sh`, and `./fresh_check/treebuild/build.sh`. The rebuilt executable has mode 0755, so build and execution users can differ. Temporary build cleanup targets only its own generated file. The 1,250-taxon stress run with the 1,800-second diagnostic budget completed in 1,700 seconds with every taxon and all 1,247 nontrivial splits.
