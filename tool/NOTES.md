# CairnOrtho 1.0.0

## Algorithm

CairnOrtho estimates an ancestral gene partition from protein sequences and genome membership. With one genome, each input gene is its own group. With multiple genomes, informative exact copies within a genome share a search representative. Exact sequence matches between genomes also supply links. Each original identifier retains an output assignment.

### Sequence comparisons

1. Estimate residue frequencies from the input. Identities of rarer amino acids receive higher scores. Fixed chemical classes give partial credit for conservative substitutions. Residues occupying at least 36% of a local window receive lower positive scores and cannot seed a match.
2. Index spaced words in a twelve-class amino acid alphabet. The primary word weight rises from five to eight as the archive grows. Common words require agreement at additional positions around the seed. The index filters very frequent words, samples postings from near-universal words in large species panels, and subsamples word types for very large residue counts.
3. Extend a matching word along its diagonal until the running score falls away from its maximum. Cache covered diagonal intervals. Rank candidate targets by ungapped score with a length correction. Retain up to 24 candidates per target genome, with an overall comparison budget that reserves capacity across genomes.
4. Extend the strongest segment in both directions using affine gaps. A gap of length one costs 10 and each subsequent residue costs one. The active band follows the best score in the previous row and drops paths more than 46 points below the best extension. Significant but short aligned regions can trigger full local alignment when the pair fits the cell budget. The full recurrence uses striped SSE2 vectors where supported and scalar arithmetic for the portable path or a saturated vector score.
5. Filter on the score, both aligned spans and the two sequence lengths. An input-derived exponential background score scale, a heuristic gap adjustment and a pair-composition correction moderate hits between biased sequences. Strong partial matches can pass the coverage filter, including a short fragment contained in a longer gene. The retained similarity divides the corrected score by the geometric mean of the two self scores.

### Orthogroups

Each protein ranks hits separately for each genome. The median normalized similarity of reciprocal best hits estimates similarity between genomes. Average linkage builds a binary guide, with missing comparisons assigned zero similarity. Above 2,048 genomes, a sparse linkage procedure joins the strongest observed genome links first.

The program traverses guide splits from leaves to root. At each split, opposite-child groups compete for one-to-one matches. The strength of a match combines its best alignment with support averaged over all possible pairs. Per-genome hit ratios downweight alignments whose endpoints have stronger alternatives. This produces a set of groups with at most one representative per genome.

A second pass recruits duplicate copies. A group confined to one lineage can nominate a group containing its best hits outside that lineage. The program also tests whether a copy is closer than expected for the ancestral split, using the evolutionary rate within the group where available. A weak asymmetric hit needs corroboration from another outgroup, reciprocal support, or a closer same-genome copy. To join two groups that both span the root, the algorithm requires close copy pairs in genomes on both sides and comparable support for alternative matches across the root. This permits independent expansions in the two daughter lineages.

Groups confined to one side of the guide root receive a second search. Each group supplies a central representative and, where available, a divergent representative from a different genome. The search uses a second spaced pattern and full local alignment of shortlisted targets. Small comparison sets, particularly singletons, can be compared exhaustively within a residue-product budget. Additional edges trigger a new guide and grouping pass.

## Workflow

```sh
orthologs/build.sh
orthologs/run.sh proteomes.tar out.tsv threads
```

- `build.sh` compiles `main.cpp` with C++17 and POSIX threads. The executable is written beside the entry points. `run.sh` also builds it on first use.
- `read_proteomes.py` uses Python's standard library to stream records from the uncompressed tar. It sorts regular FASTA members by name, takes the first whitespace-delimited header token and concatenates sequence lines. The archive stays intact.
- `main.cpp` orchestrates inference. `data.hpp` reads the streamed records, manages exact-copy representatives and combines edge lists. `align.hpp` defines the scoring system and anchored extensions. `local.hpp` supplies full local alignment. `search.hpp` builds the seed index and searches on CPU workers.
- `guide.hpp` ranks genome-specific hits and constructs the guide. `groups.hpp` builds the partition and recruits copies. `recover.hpp` selects representatives and searches for missing links.
- `run.sh` publishes a completed headerless TSV at the supplied output path. Group names use the lowest representative input index in each group. The main program writes the saved identifiers of collapsed copies as additional rows. An isolated protein receives its own group.
- `tool.json` declares the CPU protein profile. The build and runtime use the source, standard libraries and supplied proteomes. Sequence evidence uses the residue strings and genome membership. Protein identifiers are opaque.

Word sampling uses fixed integer arithmetic. Workers keep independent search state and return results in indexed query slots. Target ranks break ties by input index, and competing group links break ties by group index. Full local alignment breaks endpoint ties by target position and then query position.

## References

- Smith and Waterman described the local alignment objective. [Identification of common molecular subsequences](https://pubmed.ncbi.nlm.nih.gov/7265238/)
- Gotoh described dynamic programming with affine gap costs. [An improved algorithm for matching biological sequences](https://pubmed.ncbi.nlm.nih.gov/7166760/)
- Karlin and Altschul analyzed background score distributions. CairnOrtho uses the exponential moment equation for an ungapped score scale. Its gapped evidence threshold is heuristic. [Methods for assessing the statistical significance of molecular sequence features by using general scoring schemes](https://pubmed.ncbi.nlm.nih.gov/2315319/)
- Farrar described the striped query layout for vectorized local alignment. CairnOrtho propagates gap scores between its stripes with a distance-penalized prefix maximum. [Striped Smith–Waterman](https://pubmed.ncbi.nlm.nih.gov/17110365/)
- Remm, Storm and Sonnhammer described reciprocal hits and evidence for in-paralogs. [Automatic clustering of orthologs and in-paralogs from pairwise species comparisons](https://doi.org/10.1006/jmbi.2001.5197)
- Emms and Kelly discussed length and evolutionary-distance effects on orthogroup similarity scores. [OrthoFinder, Genome Biology 16, 157](https://pmc.ncbi.nlm.nih.gov/articles/PMC4531804/)

## Development results

The supplied mini archive contains six genomes, 626 proteins and 313,880 residues. All proteins have labels across 100 reference families. The supplied scoring configuration uses closed-world evaluation. Parameters were developed on this dataset. All commands below start in the writable work directory.

### Smoke test

The first check used two intact FASTA members from mini. These commands created the subset and restricted the public development labels to its proteins.

```sh
mkdir -p scratch/smoke
tar -xf ../dev/mini/proteomes.tar -C scratch/smoke taxon01.faa taxon02.faa
tar -cf scratch/smoke.tar -C scratch/smoke taxon01.faa taxon02.faa
awk '/^>/ {print substr($1,2)}' scratch/smoke/*.faa > scratch/smoke.ids
awk 'NR==FNR {id[$1]=1; next} $2 in id' scratch/smoke.ids ../dev/mini/truth.tsv > scratch/smoke.truth
scratch/baseline/build.sh
(ulimit -v 4194304; timeout 30 /usr/bin/time -f '%e %M' -o scratch/smoke.time scratch/baseline/run.sh scratch/smoke.tar scratch/smoke.tsv 2)
python3 ../score.py scratch/smoke.ids scratch/smoke.truth scratch/smoke.tsv
```

The word-count baseline covered all 175 input IDs in 0.05 s, but fused many families and scored 0.01315 weighted pair F1. The first alignment-based revision scored 0.99355 in 0.12 s. A later revision recovered all positive pairs but made two false family joins through weak asymmetric hits, scoring 0.97500 in 0.07 s. Requiring corroboration recovered all 78 scored families and the 19 singletons on this subset, with F1 of 1.00000 in 0.07 s. Subset quality uses the restricted full-root labels.

### Changes measured on full mini

Each revision was built and run in its own development copy. Reported times are single elapsed measurements with eight requested threads. They include reading the archive, inference and writing the TSV. Build and scoring are separate.

| Development copy | Change evaluated | Precision | Recall | Weighted pair F1 | Exact families | Seconds |
|---|---|---:|---:|---:|---:|---:|
| baseline | Shared-word counts and connected components | .00945 | .99148 | .01871 | 26 | .07 |
| aligned | Seeded alignments and reciprocal score filter | .82239 | .94340 | .87875 | 84 | .21 |
| guide | Guide-based matching and copy recruitment | 1 | .97627 | .98799 | 95 | .22 |
| coverage | Evidence-dependent partial alignments | 1 | .99133 | .99565 | 98 | .21 |
| local | Full local rescoring of partial hits and composition adjustment | 1 | .99681 | .99840 | 99 | .22 |
| selective | Higher ungapped promotion threshold | 1 | .99681 | .99840 | 99 | .11 |
| longword | Six-position primary seeds on mini | 1 | .99574 | .99787 | 99 | .09 |
| context | Five-position seeds with flanking support for common words | 1 | .99681 | .99840 | 99 | .12 |
| recover | Restricted-lineage representative search | 1 | .99681 | .99840 | 99 | .11 |
| rare | Include all targets in affordable singleton scans | 1 | .99681 | .99840 | 99 | .13 |
| scaled | Apply the same gap scale to the composition offset and score | 1 | 1 | 1 | 100 | .33 |
| copies | Family-specific recruitment and independent expansion test | 1 | 1 | 1 | 100 | .13 |
| bounded | Total candidate budget and parallel exhaustive target chunks | 1 | 1 | 1 | 100 | .12 |
| forced | Exercise sampled eight-position seeds, sparse guide, lower candidate budget and seeded recovery on mini | .95219 | 1 | .97551 | 98 | .18 |
| corroborated | Require support for weak asymmetric copy assignments | 1 | 1 | 1 | 100 | .12 |

The first four development copies used the following build, timing and scoring commands, with `v` equal to the copy name. The full mini archive has at most 313,880 word starts per index. The observed two-proteome smoke runtime and this index size left headroom under the 60 s timeout and 4 GiB virtual-memory limit.

```sh
scratch/"$v"/build.sh
(ulimit -v 4194304; timeout 60 /usr/bin/time -f '%e %M' -o scratch/"$v".time scratch/"$v"/run.sh ../dev/mini/proteomes.tar scratch/"$v".tsv 8)
python3 ../score.py ../dev/mini/ids.txt ../dev/mini/truth.tsv scratch/"$v".tsv > scratch/"$v".score
```

For `local` and the subsequent rows the commands were the same with time format `'%e %U %S %M'`. The development helper `scratch/trial.sh <copy-name>` ran those three commands for the named revisions after `local`. The forced settings were a branch check on the unchanged mini input. That run used an index sampling threshold of 200,000 residues, a 16-candidate budget, sparse guide construction above two genomes, and zero cell budgets for exhaustive recovery.

A diagnostic build of the first alignment revision returned 2,250 edges. Comparing split reference families with full local alignment exposed both short fragments and pairs with conservation in a smaller portion of their length. Before tightening the ungapped filter, a one-thread instrumented run visited 1,888,958 seed hits and attempted 53,781 anchored gapped alignments in 1.37 s. The stronger filter cut CPU time on the eight-thread `local` and `selective` runs from 1.37 to 0.53 user seconds with the same partition score.

For a local-alignment implementation check, 174 pairs sampled from those development edges plus 38 pairs separated within development reference families gave 212 comparisons. The scalar and SSE2 scores, endpoints and recovered spans matched. The diagnostic helpers were kept outside the submission. Commands for these checks included the following.

```sh
(ulimit -v 4194304; timeout 60 scratch/inspect/run.sh ../dev/mini/proteomes.tar scratch/inspect.tsv 8)
python3 scratch/analyze.py scratch/aligned.tsv scratch/edges.tsv
(ulimit -v 4194304; timeout 60 /usr/bin/time -f '%e %U %S %M' -o scratch/count.time scratch/count/run.sh ../dev/mini/proteomes.tar scratch/count.tsv 1)
awk 'NR%13==1 {print $1,$2}' scratch/edges.tsv > scratch/check.pairs
cat scratch/gaps.txt >> scratch/check.pairs
python3 orthologs/read_proteomes.py ../dev/mini/proteomes.tar > scratch/mini.records
g++ -O3 -std=c++17 -Iorthologs scratch/check_local.cpp -o scratch/check_simd
g++ -O3 -std=c++17 -U__SSE2__ -Iorthologs scratch/check_local.cpp -o scratch/check_scalar
(ulimit -v 4194304; timeout 60 scratch/check_simd scratch/check.pairs < scratch/mini.records > scratch/check_simd.tsv)
(ulimit -v 4194304; timeout 60 scratch/check_scalar scratch/check.pairs < scratch/mini.records > scratch/check_scalar.tsv)
cmp scratch/check_simd.tsv scratch/check_scalar.tsv
```

### Fresh-build measurements

A fresh build took 5.59 s. The two-genome smoke run from that copy took 0.09 s and scored 1.00000 weighted pair F1. A separate run on the single `taxon01.faa` member returned all 84 identifiers in 84 distinct groups.

On full mini, the supplied scorer accepted all 626 assignments and recovered all 100 reference families exactly. Weighted precision, recall and F1 were each 1.00000. The weighted counts were 313 true positives, zero false positives and zero false negatives. Three exact duplicate sequences within genomes retained their individual identifiers.

| Requested threads | Runs | Elapsed seconds | Median seconds | Median user seconds | Largest reported RSS, KiB |
|---:|---:|---|---:|---:|---:|
| 8 | 5 | 0.12, 0.11, 0.11, 0.12, 0.11 | 0.11 | 0.51 | 16,004 |
| 1 | 5 | 0.52, 0.52, 0.52, 0.52, 0.52 | 0.52 | 0.50 | 12,712 |

All ten TSVs were byte-identical. GNU time reported elapsed time to centiseconds and maximum resident set size for the timed invocation. Simultaneous memory use summed over all processes was not measured because the timing command reports a maximum RSS statistic.

```sh
cp -r orthologs scratch/release
(ulimit -v 4194304; timeout 90 /usr/bin/time -f '%e %U %S %M' -o scratch/release.build.time scratch/release/build.sh)
(ulimit -v 4194304; timeout 30 /usr/bin/time -f '%e %U %S %M' -o scratch/release.smoke.time scratch/release/run.sh scratch/smoke.tar scratch/release.smoke.tsv 2)
python3 ../score.py scratch/smoke.ids scratch/smoke.truth scratch/release.smoke.tsv > scratch/release.smoke.score
tar -cf scratch/single.tar -C scratch/smoke taxon01.faa
(ulimit -v 4194304; timeout 30 scratch/release/run.sh scratch/single.tar scratch/single.tsv 1)
for t in 8 1; do
    for r in 1 2 3 4 5; do
        (ulimit -v 4194304; timeout 60 /usr/bin/time -f '%e %U %S %M' -o scratch/release."$t"."$r".time scratch/release/run.sh ../dev/mini/proteomes.tar scratch/release."$t"."$r".tsv "$t")
        cmp scratch/release.8.1.tsv scratch/release."$t"."$r".tsv
    done
done
python3 ../score.py ../dev/mini/ids.txt ../dev/mini/truth.tsv scratch/release.8.1.tsv > scratch/release.score
PYTHONPATH=.. python3 - <<'PY'
from pathlib import Path
from score import score_run
d = Path('../dev/mini')
print(score_run(d, Path('scratch/release.8.1.tsv'), d, None))
PY
```

A build with undefined-behavior checks and C++ library assertions completed the full mini run. A scalar-only build took 0.22 s with eight threads on the same CPU. Both outputs matched the release TSV byte for byte.

```sh
cp -r orthologs scratch/checked
(ulimit -v 4194304; timeout 90 g++ -O2 -std=c++17 -pthread -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=undefined scratch/checked/main.cpp -o scratch/checked/cairn)
(ulimit -v 4194304; timeout 60 scratch/checked/run.sh ../dev/mini/proteomes.tar scratch/checked.tsv 8)
cp -r orthologs scratch/portable
(ulimit -v 4194304; timeout 90 g++ -O3 -std=c++17 -pthread -U__SSE2__ scratch/portable/main.cpp -o scratch/portable/cairn)
(ulimit -v 4194304; timeout 60 /usr/bin/time -f '%e %U %S %M' -o scratch/portable.time scratch/portable/run.sh ../dev/mini/proteomes.tar scratch/portable.tsv 8)
cmp scratch/checked.tsv scratch/release.8.1.tsv
cmp scratch/portable.tsv scratch/release.8.1.tsv
```

## Limits

The guide estimates genome relationships from the available proteins. Unequal evolutionary rates, small intersections between proteomes and uneven species sampling can change its root. Gene loss can mimic lineage-specific duplication. Shared domains, low-complexity proteins and fragments can make different genes look related. Highly diverged homologs can miss the seed, significance or coverage thresholds. A finite candidate budget and representative search can miss alternatives in very large families.

The implementation keeps proteins, the seed index and retained edges in RAM. The seed index has up to two 32-bit arrays of 2²⁴ buckets during construction, plus retained position records. Worker buffers grow with protein count and alignment lengths. Grouping memory also grows with the retained edge count. The code uses 32-bit protein indices and sequence positions.

Runtime, peak memory and quality on larger archives and independent panels were not measured because only mini was supplied. The effect of unlabelled background proteins on precision was not measured because every mini protein is labelled. GPU performance was not measured because this is a CPU implementation and the session had no GPU. Cold-cache timing, hardware topology and comparisons with external programs were not measured. Development used repeated reads of the supplied archive, the topology query was unavailable in the environment, and external comparisons belong to the harness.
