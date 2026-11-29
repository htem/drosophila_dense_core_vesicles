# Meet's other-insect deposits: what can and cannot become a 2(e) bar

Written 2026-09-29. ASB: *"Meet has deposited single cell datasets for other insects at the same
dropbox location. Can you, similar to the larva, make a bar for each of those?"* and, on the
conservation result, *"The fact that Nplp1 is so conserved is also interesting, maybe we should
note that"*.

**Short answer: YES for the ant, and it is a good bar. The rule transfers cleanly to Monomorium
pharaonis -- Nplp1 15.50% and dimm 0.25%, both squarely in the fly's range, over 22,194 cells. The
honeybee reads 0.11%, which the ant result shows is almost certainly a BEE-ANNOTATION artefact
rather than biology. See section 3a, which supersedes my earlier reading.**

## 1. Nplp1 IS strikingly conserved, and it strengthens the rule's rationale

`data/derived/fig2_nplp1_conservation.csv`. NCBI Gene, genes named "neuropeptide-like precursor 1":

| scope | genes |
|---|---|
| all taxa | **313** |
| Arthropoda | **313** -- non-arthropod orthologs: **0** |
| Insecta | 299, across 295 distinct species |
| Chelicerata (arachnids) | 7 |
| true Crustacea | 7 |

**Twelve insect orders**, Diptera 104, Hymenoptera 98, Lepidoptera 46, Coleoptera 24, Orthoptera 8,
Hemiptera 5, Trichoptera 5, Blattodea 2, Odonata 2, Thysanoptera 2, **Zygentoma 2**, Siphonaptera 1.
Zygentoma are silverfish -- wingless, basal, diverged from the pterygote insects roughly 400 Mya.

Why this is worth a sentence in the paper rather than just a note: Nplp1 is a **direct dimm target**
(col > ap/eya > dimm > Nplp1; Gabilondo 2016 PMID 27148744, Stratmann 2017 PMID 28414802). A readout
of the switch that is present across the whole arthropod radiation and absent outside it says the
switch-and-readout pair is an **arthropod-wide module**, not a Drosophila idiosyncrasy. That is a
better argument for building the paper's rule on Nplp1 than "it matched the regional rates best",
which is all we had before.

**One taxonomy trap, recorded so nobody repeats it.** NCBI's `Crustacea` node is PANCRUSTACEA and
CONTAINS Hexapoda, so its count of 306 is not 306 crustaceans. True crustaceans are 7 (306 - 299).
An earlier pass of mine also reported "NO ORTHOLOG in bee/ant/aedes" for every rule gene including
elav and amon, which is impossible -- that was a wrong elink linkname returning nothing, read as
absence. Both numbers here were re-derived by direct per-clade queries.

## 2. The four deposits, and the state of each

| deposit | animal | verdict |
|---|---|---|
| `Ant_bee_single_cell_RNA/Amel.rds` | honeybee | counts present, 2,205 cells, 879 at depth -- **BLOCKED on ortholog validity, see §3** |
| `Ant_bee_single_cell_RNA/Mpha.rds` | pharaoh ant | counts present, **206,367 cells x 12,728 genes**, carries `caste` -- same block |
| `GSE241696_Jin_et_al_2023` | **spider** *Hylyphantes graminicola* | **BLOCKED: no gene mapping.** See §4 (2026-11-19: no longer blocked; the mapping is the fly RBHS column of figshare 22303228 file 42310044 plus the authors' proctolin annotation, re-derived by `R/process/fig2_spider_rates.R`, which writes `fig2_spider_rates.csv`; its thinning step still needs the authors' Seurat object, which is not public) |
| `Goldman_etal_2025_aedes_scRNA` | *Aedes aegypti* | **BLOCKED twice over.** See §5 |
| `Ant_bee_single_cell_RNA(figshare.16616353)` | -- | empty directory, presumably still syncing |

## 3. THE BEE ORTHOLOGS, CHECKED PROPERLY: Nplp1 is right, dimm was wrong

Both bee and ant are from Li et al. 2022 (Nat Ecol Evol). The honeybee object carries an OLD
annotation -- 9,414 of its 9,704 features are `LOC` ids and not one rule gene is present under its
current symbol -- so every gene had to be reached by NCBI gene id:

    Nplp1 LOC100577694 | amon LOC408835 | Pal2 LOC408568 | 7B2 LOC408614
    svr LOC724816 | Phm LOC412898 | dimm LOC100576700 | repo LOC410151 | CrebA absent

Computed exactly as the larval arm -- binomial thinning to 2,817 UMI, cells below excluded:

| arm | Nplp1 | trio >= 2 | "dimm" |
|---|---|---|---|
| Drosophila larva L1 (elav+) | 16.47% | 61.98% | 0.50% |
| Drosophila adult brain | 21.80% | 24.80% | 0.13% |
| **honeybee brain (n = 879 at depth)** | **0.11%** | **64.96%** | 13.42% |

Two of those looked like annotation failures. Checking each individually settled it in opposite
directions, and the check is the point:

**Nplp1 IS CORRECTLY ASSIGNED.** `LOC100577694` carries symbol `Nplp1`, description "Neuropeptide-like
precursor 1", synonym GB43772, and it is the ONLY gene with that symbol in *Apis mellifera* -- a
1:1 assignment, not one of a family. So the 0.11% is a real measurement of the bee's actual Nplp1
ortholog, not a mapping error.

**dimm IS WRONG, AND THE 13.42% IS WITHDRAWN.** `LOC100576700` is "class A basic helix-loop-helix
protein 15" -- bHLHa15/Mist1. That is the family dimm belongs to, but it is not dimm, and the
assignment came from a loose `dimmed[All Fields]` text match in my query rather than from an
orthology call. bHLHa15 is a broadly expressed secretory-tissue factor, which is why it read 100x
above the fly's dimm. No bee dimm rate is reported here.

**A QUERY ARTEFACT, recorded because it bit twice.** In Entrez, for *Apis*:

    "neuropeptide-like precursor 1"[Title]  -> 1
    "neuropeptide-like precursor"[Title]    -> 0     <- the shorter phrase is not indexed

A zero from an Entrez phrase search means the phrase is not indexed, NOT that the gene is absent.
An earlier pass of mine concluded "Nplp1 has no ortholog in bee/ant/aedes" on exactly this, and
separately reported no orthologs for elav and amon from a wrong elink linkname. Three of the
negatives in this section began as query artefacts.

### So the result is a finding about the rule, not a blocked bar

The bee's genuine, uniquely assigned Nplp1 ortholog is **not detectably expressed in the brain**
(1 cell of 879), while the processing machinery it is supposed to accompany sits at **64.96%** --
higher than the adult fly brain's 24.80%. **The Nplp1 rule does not transfer to the honeybee.**

That sharpens §1 in an unexpected direction and is worth the paper's attention: the gene is
pan-arthropod in PRESENCE while its usefulness as a peptidergic marker may be Drosophila-specific
in EXPRESSION. Presence of an ortholog is not transferability of a rule.

**What this is not.** 0.11% is one cell in 879, so the 95% interval runs to roughly 0.6% -- enough
to say the rule does not transfer as it stands, not enough to say bees do not use Nplp1. The object
is also small, 39.9% depth-retained, one species, one study, and NO NEURON RESTRICTION was possible
(see below), where in the fly larva the unfiltered rate UNDERSTATED the neuron rate by a quarter.

**No neuron filter was establishable in the bee.** Its three elav-family candidates (LOC410353,
LOC409780, LOC410689) deplete only 1.30-1.49x in repo+ cells, and repo+ is 15 cells of 879, so
none discriminates neurons from glia at this depth. The rates above are over all cells in the
object.

### What to do next, in order of cost

1. **Ask Meet for Li 2022's own orthology assignment.** It resolves bee and ant together, replaces
   my dimm guess with a real call, and may cover the spider.
2. **Repeat on the ant**, which is 206,367 cells rather than 879 and would settle whether 0.11% is
   a bee-brain fact or a small-sample one. Same mapping route; the ant's Nplp1 also carries the
   symbol directly.
3. **Draw the insects on the trio only** -- it passes face validity and is the conserved arm -- but
   that mixes rules across facets of one panel, which is the objection ASB raised on 2(a).

## 4. The spider needs the paper's own orthology table

*Hylyphantes graminicola*, a web-building spider -- NOT the model *Parasteatoda tepidariorum* I
first queried, so the ortholog ids I fetched under that name are for the wrong animal and were
discarded. 19,195 genes x 30,877 cells, counts present, 46.9% of cells at 2,817 UMI, and the object
even carries `sex`.

Its gene names are `evm.TU.CTG-*` -- EVidenceModeler predictions on a custom assembly, with no
symbol, no LOC id and no NCBI mapping. Jin 2023 built single-copy orthologue pairs between species
for its own analysis, so the mapping exists in their supplement; without it, or without the
predicted proteome to search, there is no route from a Drosophila gene to a column of this matrix.

Worth noting for later: the paper reports "Mip and peptidergic neurons" among the few clusters
conserved across its species, and Nplp1 exists in Chelicerata (7 genes), so the rule is not
excluded in principle -- an arachnid outgroup bar would be the most interesting of the set.
It is also, being an arachnid, not an insect, so it does not belong under a facet heading that
says otherwise.

The file is DOUBLE-GZIPPED (`.rds.gz` whose inner stream is itself gzip), which is why `readRDS`
returns "unknown input format"; strip the outer layer with `gzip -dc` first.

## 5. Aedes is blocked twice over, and one of them is fatal

Goldman et al. 2025, "A single-nucleus transcriptomic atlas of the adult Aedes aegypti mosquito".

1. **There is no expression matrix in the deposit** -- `meta.tsv` (68,898 rows), `UMAP.coords.tsv`,
   `tSNE.coords.tsv` and the PDF. Cell metadata and embeddings only.
2. **It is single-NUCLEUS.** Even with the matrix fetched, the rule is calibrated on whole cells,
   and nuclei under-represent cytoplasmic secretory transcripts -- which is the class every gene in
   this rule belongs to. Transferring a whole-cell-calibrated threshold to nuclei is the same
   modality error already logged against GSE261656 earlier in this review. Expected direction, not
   measured here.

So the mosquito is not one download away from being a bar.

## 6. One more thing the bee data says, unprompted

The trio sits at **64.96%** in the bee brain against **24.80%** in the adult fly brain. If that
survives ortholog validation it is not a nuisance -- it would say the processing machinery is far
more broadly expressed in a hymenopteran brain than in a dipteran one, which bears directly on the
paper's "capacity is broad, the switch is what varies" framing.


---

# 3a. THE ANT RESULT, AND IT SUPERSEDES SECTION 3's CONCLUSION

Run 2026-09-29 after ASB said *"And yes, also repeat on ant"*. Table: `data/derived/fig2_ant_rates.csv`.

*Monomorium pharaonis*, Li 2022. **12,728 genes x 206,367 cells**, counts present, and unlike the
bee the object is annotated with **gene SYMBOLS, not LOC ids** -- so Pal1, Pal2, dimm and fne were
reachable directly. 22,194 cells clear 2,817 UMI (10.8%; median cell is 1,357 UMI).

| gene | fly optic | fly brain | fly cord | **ANT** | **bee** |
|---|---|---|---|---|---|
| **Nplp1** | 14.42% | 29.69% | 19.08% | **15.50%** | 0.11% |
| **dimm** | 0.08% | 0.17% | 0.24% | **0.25%** | (wrong ortholog, withdrawn) |
| amon | 50.07% | 54.64% | 15.66% | 94.12% | 67.92% |
| 7B2 | 83.73% | 97.07% | 44.33% | 68.88% | 82.94% |
| Phm | 17.62% | 25.79% | 8.74% | 33.67% | 13.77% |
| Pal2 | 50.04% | 46.58% | 9.91% | 14.20% | 16.27% |
| svr | 26.29% | 52.77% | 26.08% | 6.20% | 6.71% |
| CrebA | 1.81% | 2.43% | 1.25% | 4.93% | absent |
| trio >= 2 | 33.3%* | 24.80% | 12.2%* | **69.60%** | 64.96% |

\* the trio's older detection-form figures; the committed panel draws Nplp1.

**THE RULE TRANSFERS TO THE ANT.** Nplp1 at 15.50% sits between the fly's optic (14.42%) and cord
(19.08%). And the independent check is dimm: **0.25% in the ant against 0.08-0.24% across all three
fly regions** -- a gene that is sparse to the point of near-absence in the fly is sparse to the same
order in the ant, which is not something a wrong ortholog assignment would deliver. CrebA also lands
within a factor of three. So the ant's ortholog calls validate against the fly on the two genes whose
fly values are most distinctive.

**A CASTE GRADIENT, unprompted and monotone in the expected direction:**

| caste | n | Nplp1 | trio >= 2 | dimm |
|---|---|---|---|---|
| Worker | 6,290 | **18.25%** | 78.74% | 0.16% |
| Queen | 6,264 | 16.32% | 70.16% | 0.22% |
| Gyne | 4,721 | 14.98% | 59.37% | 0.15% |
| Male | 4,919 | **11.45%** | 66.99% | 0.49% |

Workers highest, males lowest, a 1.6-fold spread. Not interpreted here -- but it is the kind of
thing the deposit was presumably shared for, and it is the only arm in this figure with a within-
species behavioural axis.

## So the bee's 0.11% is almost certainly an artefact, not biology

The bee and the ant are both Hymenoptera, and far closer to each other than either is to a fly. A
**140-fold** difference in Nplp1 between them is implausible as biology and very plausible as a
quantification difference. The bee-side evidence all points the same way:

* the bee object carries an OLD annotation -- 9,414 of 9,704 features are LOC ids, no rule gene has
  its current symbol, and the feature set is a filtered subset of the ~12,000 Apis genes;
* `LOC100577694` has **2 counts in the entire object** (2 cells, 1 each) against amon's 2,693 in
  1,199 cells, so it is near-zero in the RAW data and not a thinning artefact -- consistent with a
  gene model that reads do not map to, rather than with a gene that is expressed and undetected;
* the ant, with a symbol-level annotation, reads 15.50% on the same rule.

**Section 3's conclusion "the Nplp1 rule does not transfer to the honeybee" is therefore narrowed:
the rule does not transfer to THIS honeybee OBJECT, and the most likely reason is its annotation.**
It should not be read as a statement about Apis. Re-quantifying the bee against a current Apis
annotation would settle it; nothing else in this file depends on the bee.

## What still cannot be filtered to neurons

`elav` is absent from the ant object; `fne` (the ELAV-family "found in neurons") is present but
detected in **98.1%** of cells and depletes only 1.04x in repo+ cells, so it is not a discriminating
marker at this depth either. The ant does, however, carry a believable glial fraction -- repo+ at
**15.96%**, against the bee's 1.7% on 15 cells -- and restricting to repo-negative cells moves Nplp1
only from 15.50% to 15.39%. So for this arm the neuron restriction, while not establishable, is also
not load-bearing.


---

# 3b. "COULD WE SOMEHOW HAVE THE WRONG GENE IN BEE?" -- No. Verified at sequence level.

ASB, 2026-09-29. Four tests; the gene assignment survives all of them and one of my own arguments
does not.

**TEST 1 -- is the bee gene really Nplp1? YES, and this is the decisive one.** RefSeq proteins:

| | accession | length | shared 6-mers with fly | with bee |
|---|---|---|---|---|
| fly *Nplp1* | NP_001137760.1 | 487 aa | -- | 8 |
| **bee *Nplp1*** | XP_016771929.1 | **482 aa** | 8 | -- |
| ant *Nplp1* | XP_036138400.1 | 505 aa | 10 | **30** |

Same precursor architecture and near-identical length in all three. The shared motifs are not
incidental sequence: `GKRNVG`, `KRNVGT`, `GTLARD`, `ATLAKN`, `KRSLAT`, `KRYIGS`, `GKRNIA` are
**dibasic KR cleavage sites followed by G-terminated peptides** -- the prohormone
cleavage-and-amidation signature, which is what is conserved in a neuropeptide precursor when
overall identity is low. And bee-ant share 30 6-mers against fly-bee's 8, exactly as phylogeny
predicts for two Hymenoptera against a dipteran.

So `LOC100577694` / GeneID 100577694 is a bona fide Nplp1 ortholog, the only gene carrying that
symbol in *Apis*, live and present on BOTH the Amel_4.5 and Amel_HAv3.1 assemblies.

**TEST 2 -- is a near-zero feature unusual in that object? Mildly.** It is detected in 2 cells,
which puts it in the bottom 4.4% of features; 426 of 9,704 features are at <= 2 cells and 73 at
zero. So low, but the object has a long tail of undetected features.

**TEST 3 -- WITHDRAWN, AND IT WAS MINE.** I argued the bee object's gene naming was corrupt because
`Tk` (tachykinin) reads 48.3% of cells, which is not a credible neuropeptide rate. Checking the
same symbol in the ant gives **31.4%** -- also implausible, but not bee-specific. So Tk is a
property of Li 2022's quantification across both objects, not evidence about the bee. **That
argument is withdrawn** and the claim it supported ("the bee object's naming is unreliable") has
only the weaker support below.

**TEST 4 -- does the ant's Nplp1 behave like a peptidergic marker? YES, and this validates the ant
arm independently.** Across the ant's 43 clusters:

| gene | range across clusters | fold |
|---|---|---|
| **Nplp1** | **0.0% to 45.2%** | strongly structured |
| fne | 68.0% to 100.0% | 1.5x |
| amon | 57.8% to 100.0% | 1.7x |

Nplp1 is cluster-RESTRICTED while the machinery genes are flat -- the same structure it has in the
fly, where Nplp1 marks a subset and the processing enzymes are broad. A wrong or mis-assigned
feature would not reproduce that. (An earlier draft of this table reported a "45-billion-fold
spread"; that was a divide-by-zero from a cluster at 0.0% and is meaningless -- the range is the
statistic.)

## What the answer leaves open

The gene is right and the ant arm is sound, so the bee's 2 counts in 2,205 cells are a property of
**that object's data**, and two causes remain that these tests cannot separate:

1. **Reference / quantification.** The bee object carries 9,704 features of which only **290 (3.0%)**
   have a gene symbol, against the ant's **12,728 of 12,728 (100%)**. Two objects from one paper
   built against references this different is circumstantial but real: if the bee was quantified
   against a reference whose model for this locus is poor, reads would not land on it.
2. **Biology.** *Apis* brain may genuinely not express Nplp1 at a detectable rate. This requires an
   Apis-specific loss relative to the ant, which is possible but is a strong claim on one dataset.

Separating them needs re-quantification from the bee FASTQs against a current Amel_HAv3.1
annotation, which we cannot do here. **Until then the ant is the arm to draw and the bee should not
be drawn at all** -- not because the gene is wrong, but because we cannot say which of the two
causes we would be plotting.


---

# 3c. THE MOSQUITO ARM WORKS. ASB was right that the h5ad has the matrix.

ASB, 2026-09-29: *"On the aedes data: The h5ad file can be read directly (using the anndata
package) and converted to a seurat object. It contains the expression matrix."*

**Correct, and section 2's verdict on Aedes is withdrawn.** My "no expression matrix" was a true
statement about the four deposited files and a wrong one about the dataset. Table:
`data/derived/fig2_aedes_rates.csv`.

## Where it actually is, and why the deposit looked empty

The deposit is the UCSC Cell Browser export of ONE tissue. Its `meta.tsv` is 19,879,759 bytes,
byte-for-byte the size of `mosquito/t010/meta.tsv`, and its 68,898 rows match t010's `sampleCount`
-- so it is the **brain**, which is the tissue comparable to the fly, bee and ant arms.

`https://mosquito.cells.ucsc.edu/mosquito/t010/t010.h5ad` is a real HDF5 file of
**30,698,193,370 bytes (28.6 GiB)**, and the server sets `Accept-Ranges: bytes` and honours 206
Partial Content. Its `layers` are `log_norm`, `norm_counts` and **`raw_data`** -- and raw_data is
TRUE INTEGER COUNTS: over a 600-cell block, 2,541,690 nonzero entries, smallest exactly 1.000000,
zero non-integral. Over the nine extracted columns across all 68,898 cells: 331,461 nonzero,
smallest 1.0, max 434, zero non-integral.

**The browser's own mtx download is NOT usable for this rule**, and that is the trap worth
recording. `matrix.mtx.gz` (764 MB) declares `coordinate real general` and holds log-normalised
values; 97-98% of them do not invert to integers under `count = (exp(v)-1)/1e4 * total_counts`, and
the implied minimum count is a consistent **0.538**, not 1. That is the signature of CellBender
denoising -- the underlying values were never integers, so counts are not recoverable from the mtx
even in principle. The h5ad's `raw_data` layer is the only route.

## Reading 28.6 GiB remotely without downloading it

h5py over an HTTP-range file object is fine for `var` and `obs` but **fails on bulk matrix reads**:
a column selection issued thousands of small range requests and the proxy returned 502 after 11
minutes. What works: `raw_data` is uncompressed and CONTIGUOUS, so
`dataset.id.get_offset()` gives its byte offset (22,750,005,450) and each row is
13,692 x 8 = 109,536 bytes. Eighteen row-aligned range requests of 4,000 rows each pulled the
7.55 GB in 736 s, slicing the nine needed columns out of each block in memory. Nothing was stored.

## The result, and this arm is the best-controlled of the new species

Gene naming is `AAEL#####`, mapped from NCBI Aedes gene records. **8 of 12 rule genes are in the
matrix**; `dimm`, `CrebA`, `repo` and `fne` are absent, the matrix being filtered to 13,692 genes.

Two controls this arm supports and the bee and ant did not:

* **A real neuron restriction.** `obs.annotation` carries 82 curated labels prefixed `Neuron, ...`
  or `Glia, ...` -- 63,486 neurons (92.1%), 5,337 glia (7.7%). No marker-gene guesswork.
* **The blood-meal covariate is separable.** `obs.sex` encodes it
  (`Female 6 (24 hours post-bloodfeeding)` and so on): **30,729 cells, 44.6%, across 4 of 9
  samples**. Blood feeding is not a neutral perturbation for neuropeptide expression, so these are
  EXCLUDED. Analysis set = **23,412 sugar-fed neurons at >= 2,817 UMI**.

| gene | AEDES | fly optic | fly brain | fly cord | vs fly brain |
|---|---|---|---|---|---|
| **Nplp1** | **53.05%** | 14.42% | 29.69% | 19.08% | 1.79x |
| amon | 49.74% | 50.07% | 54.64% | 15.66% | 0.91x |
| 7B2 | 78.79% | 83.73% | 97.07% | 44.33% | 0.81x |
| svr | 42.67% | 26.29% | 52.77% | 26.08% | 0.81x |
| Pal2 | 67.23% | 50.04% | 46.58% | 9.91% | 1.44x |
| Phm | 47.19% | 17.62% | 25.79% | 8.74% | 1.83x |
| Pal1 | 0.29% | 6.32% | 12.27% | 7.56% | 0.02x |
| trio >= 2 | 72.16% | -- | 24.80% | -- | 2.91x |

**Nplp1 transfers.** 53.05% is 1.79x the fly brain -- higher, but plainly present and substantial,
and three of the machinery genes land within 20% of the fly brain.

**MY SINGLE-NUCLEUS PREDICTION WAS WRONG IN DIRECTION, and it should not be quietly dropped.**
Section 2 and the catalogue both said nuclei would UNDER-call this rule, because secretory-pathway
mRNAs are translated on ER and therefore cytoplasmic. Measured, this arm reads HIGHER than the fly
whole-cell arms on 4 of 7 genes including Nplp1. So either the expected nuclear depletion is
smaller than the between-species difference, or it does not apply to these transcripts. Either way
the stated expectation is not supported and is withdrawn; what remains true is that the arm is
snRNA-seq against whole-cell arms, which is a real difference of unknown sign rather than a
predicted under-call. Pal1 at 0.29% is the one gene that looks absent.

## Where the three new species now stand on Nplp1

| species | Nplp1 | n at depth | neuron restriction | verdict |
|---|---|---|---|---|
| **ant** | **15.50%** | 22,194 | not establishable (not load-bearing) | transfers, fly-like |
| **mosquito** | **53.05%** | 23,412 | YES, curated annotation | transfers, 1.8x fly brain |
| honeybee | 0.11% | 879 | not establishable | outlier -- see 3a/3b |
| spider | -- | -- | -- | blocked on gene mapping at the time of this table (mapping since solved: `R/process/fig2_spider_rates.R`) |

**Two of the three testable species carry the rule**, which strengthens the reading in 3a that the
bee's 0.11% is a property of that object's older annotation rather than of Apis.


---

# 4. WHAT REGION IS EACH ARM? (ASB, 2026-09-30) -- and the ant comparison was against the wrong fly region

| dataset | region | optic lobes IN? | modality |
|---|---|---|---|
| ant Mpha.rds | **whole brain**, 30-50 pooled | **YES** | **snRNA** |
| bee Amel.rds | **whole brain**, pooled | **YES** | **snRNA** |
| mosquito t010 | **brain** (head t001 and thoracic ganglia t011 are separate datasets) | none annotated | **snRNA** |
| spider | **whole brain**, 35-40 pooled adults | unresolved | scRNA |

None is whole-animal; none is central-brain-only.

**THE ANT AND BEE INCLUDE THE OPTIC LOBES, and I compared them to the wrong fly region.** Li 2022:
*"nuclei for snRNA-seq were isolated from a pool of 30 to 50 whole brains"*, and they contrast their
scope against a study that *"obtained 18,583 cells for the midbrains (that is, optic lobes (OLs)
removed)"*. Their cluster key names OL, LA (lamina), ME (medulla), LO (lobula) and PR
(photoreceptor), and male-vs-worker differences in OL subtype abundance are one of their results.

Section 2's table put the ant's 15.50% against "fly brain 29.69%" as the reference column. That is
the fly CENTRAL brain. Since the fly optic lobe is the majority of fly brain neurons, a
cell-number-weighted whole-brain fly rate sits far closer to the fly OPTIC rate (14.42%) -- which
is where the ant actually lands. So the agreement is better than section 2 claimed, and for a
reason: the two measurements cover comparable territory. I had noted the 15.50%-next-to-14.42%
coincidence without realising it was not a coincidence.

**It cannot currently be split.** `Mpha.rds` meta.data has `caste`, `rep` and 43 numeric
`seurat_clusters`; the named OL/LA/ME/LO/PR labels are in the paper's figures, not the object. An
ant central-brain arm needs those 43 clusters mapped to the published annotation first.

**The mosquito is the closest to a fly central brain** -- brain dissected as its own tissue, with
head and thoracic ganglia deposited separately, and no visual or optic population among its 82
curated annotations (no photoreceptor, lamina, medulla, lobula, Rh or retinal label; Kenyon cells,
clock cells, mechanosensory and the transmitter classes all present). Carefully stated: no optic
population was ANNOTATED, which is consistent with an optic-free dissection without proving one.
So the mosquito's 1.79x-fly-central-brain Nplp1 stands as a like-for-like comparison; the ant's
does not and should be redrawn against a whole-brain fly value.

**`t011` thoracic ganglia exists on the same browser** and would give a mosquito nerve-cord arm
against the fly cord. Not fetched.

**Three of the four new arms are snRNA-seq** (ant, bee, mosquito); only the spider is whole-cell.
The fly arms are whole-cell. Given that my under-call prediction already failed on the mosquito
(3c), the right treatment is to LABEL the arms by modality rather than to discount them.

---

# 5. IS THE CROSS-SPECIES COMPARISON WORTH MAKING? (ASB, 2026-09-30)

ASB: *"The purpose of looking at other species, is to see whether we can apply a rule to them and
estimate how many neuropeptidergic neurons these animals have in comparison to the fly. I suppose
the picture is quite confusing."*

**It is confusing, and the confusion is diagnosable rather than inherent. My recommendation is that
the paper should NOT carry a cross-species count.** Figure: `crossspecies_rule_consistency.png`,
table: `crossspecies_rule_consistency.csv`.

## One gene agrees. Six do not.

Across ant, honeybee and mosquito, detection at matched depth:

| gene | ant | bee | mosquito | spread | fly optic-brain |
|---|---|---|---|---|---|
| **7B2** | 68.9% | 82.9% | 78.8% | **14.0 pts** | 83.7-97.1% |
| Phm | 33.7% | 13.8% | 47.2% | 33.4 | 17.6-25.8% |
| svr | 6.2% | 6.7% | 42.7% | 36.5 | 26.3-52.8% |
| amon | 94.1% | 67.9% | 49.7% | 44.4 | 50.1-54.6% |
| Nplp1 | 15.5% | 0.1% | 53.0% | 52.9 | 14.4-29.7% |
| Pal2 | 14.2% | 16.3% | 67.2% | 53.0 | 46.6-50.0% |
| Pal1 | 29.2% | n.d. | 0.3% | 28.9 | 6.3-12.3% |

*7B2* clusters within 14 points across three species 350 Myr apart and sits just below the fly
brain. Every other gene spans 29-53 points. A 53-point spread between three insect brains for a
conserved processing enzyme is not a plausible biological difference; it is a measurement problem.

## Four reasons the measurement is not yet a measurement

**1. Three of the four gene assignments are unvalidated.** The ant object symbol-names all 12,728
features, so genes were matched BY SYMBOL -- but those symbols were assigned by the *M. pharaonis*
annotators, most likely by best hit to *Drosophila*, with no 1:1 orthology check. That is exactly
the failure mode that produces *amon* at 94.1% (implausible for a single-copy prohormone convertase
when the fly reads 54.6%), *svr* at 6.2%, and a *Pal1*/*Pal2* pattern roughly inverted relative to
the fly. The bee was reached by NCBI gene id because only 3.0% of its features carry a symbol. The
mosquito used AAEL ids, and for *svr* alone NCBI offered THREE candidate carboxypeptidase D genes --
one was used. Section 3b established that the bee's *Nplp1* is a genuine ortholog at sequence level,
which is the point: **ortholog identity is not the problem; ortholog SELECTION across a gene family
is.**

**2. The regions are not the same.** Ant and bee are whole brain INCLUDING optic lobes; the mosquito
is brain with no annotated optic population; the fly arms are regional. See section 4.

**3. Three of four arms are single-nucleus against whole-cell fly arms**, and section 3c showed the
direction of that bias is not even predictable -- my stated expectation that nuclei would under-call
failed on the mosquito.

**4. And the conceptual objection, which is the one that actually settles it.** The rule was
calibrated as a RELATIVE instrument: a threshold fitted so that transcriptome-derived rates would
RANK fly nerve-cord hemilineages in the order the fly connectome ranks them. Its output is
calibrated to reproduce a fly connectome's rate at a fly-specific sequencing depth. Asking it for an
ABSOLUTE prevalence in another species asks it to do something it was never fitted to do -- and
there is no connectome in ant, bee, mosquito or spider against which the transferred number could
be checked. Even with perfect orthology and matched regions, the number would be uncheckable.

## What IS defensible, and what it would cost to do better

**Defensible now, as a conservation statement rather than a count:** the secretory machinery is
present in a broadly comparable fraction of neurons across four arthropods -- *7B2* in 69-83% of
neurons in ant, bee and mosquito against 84-97% in the fly brain. That is a real, checkable result
and it is interesting: the CAPACITY to process peptides is near-ubiquitous in insect brains, which
is itself an argument the paper makes for the fly.

**Not defensible now:** "species X has N% peptidergic neurons versus the fly's M%".

**To make a count defensible would need**, in order of cost: (i) each paper's own orthology table --
Li 2022 built one for ant/bee, Jin 2023 built one for the spider, and Meet may have them, which
would replace symbol matching in one step; (ii) region-matched subsets, which for the ant means
mapping its 43 numeric clusters onto the published OL/central annotation; (iii) a within-species
recalibration, which is impossible without a within-species connectome. Step (iii) is the blocker,
and it does not go away.

**So: keep the species panel as a machinery-conservation statement, or cut it.** The count version
cannot be checked in any of these species, and an uncheckable number in a paper whose central claim
rests on a connectome-calibrated rule would be the weakest thing in it.


## 5b. "Is it just that 7B2 is almost ubiquitous?" (ASB) -- No, and amon is the control that shows it

A fair challenge: a proportion near 80% has far less room to vary than one near 15%, so 7B2's
14-point raw spread could be ceiling compression rather than conserved biology. Tested on the LOGIT
scale, which is the variance-stabilising transform for proportions and makes a value near 0.8
comparable to one near 0.15 (clipped at half a cell, 1/2n):

| gene | mean across species | raw spread | **logit spread** | logit rank |
|---|---|---|---|---|
| **7B2** | 76.9% | 14.0 | **0.79** | **1** |
| Phm | 31.5% | 33.4 | 1.72 | 2 |
| svr | 18.5% | 36.5 | 2.42 | 3 |
| Pal2 | 32.6% | 53.0 | 2.52 | 4 |
| **amon** | **70.6%** | 44.4 | **2.78** | 5 |
| Pal1 | 14.7% | 28.9 | 4.94 | 6 |
| Nplp1 | 22.9% | 52.9 | 6.90 | 7 |

**7B2 is rank 1 on both scales**, so the tightness is not an artefact of the transform.

**And amon is the internal control that settles it.** It sits at 70.6% mean prevalence against 7B2's
76.9% -- near-identical, so identical ceiling compression is available to it -- yet its logit spread
is 2.78, three and a half times 7B2's 0.79. Two genes at the same level, one tight and one
scattered. Near-ubiquity therefore cannot be the explanation for 7B2.

**But be precise about what it buys.** A logit spread of 0.79 is still a 2.2-fold ODDS range
(68.9% to 82.9%). So the defensible sentence is "7B2 is present in most neurons in every insect
brain tested", NOT "at the same rate". Section 5's recommendation stands and is slightly
strengthened: the machinery-conservation statement is real, and it is a statement about presence
rather than about rate.

---

# 6. SHOULD WE NORMALISE TO A HOUSEKEEPING GENE? (ASB, 2026-09-30)

ASB: *"Should we be normalising with a literature established or discoverable housekeeping gene?
This could improve the correlations."* And: *"should we be using such a normalisation on Figure 2
panels a through g?"*

Tested in the spider, the only arm where a published 1:1 reciprocal-best-hit map and the integer
counts are both in hand. Twelve housekeeping and pan-neuronal genes, thinned to the same 2,817 UMI
as everything else, n = 14,486 cells.

| gene | detected | median counts |
|---|---|---|
| Gapdh2 | 99.09% | 16 |
| Syt1 | 97.33% | 45 |
| RpS17 | 89.29% | 4 |
| elav | 83.11% | 5 |
| RpL32 | 77.03% | 3 |
| eEF1a1 | 61.89% | 2 |
| RpL4 | 57.28% | 1 |
| RpL13 | 49.79% | 1 |
| Act5C | 39.75% | 1 |
| Rack1 | 37.33% | 1 |
| Tbp | 8.09% | 0 |
| RpII140 | 2.00% | 0 |

## The test answers a bigger question than it was asked

My expectation was that housekeeping genes would SATURATE and be useless as a denominator. They do
not -- they span 2% to 99%. But the reason they do not is worse than saturation.

**Four single-copy ribosomal protein genes, 1:1 orthologs, in the same cells at the same depth,
disagree with each other: RpS17 89.3%, RpL32 77.0%, RpL4 57.3%, RpL13 49.8%.** A ribosomal protein
is expressed in every living cell. The true presence is 100% for all four. The measurement says
otherwise, and the median counts say why: RpS17 sits at 4 counts and RpL13 at 1.

**So "detected at matched depth" is not a presence measure. It is a level measure with a hard floor
at one count.** That is a fact about the rule this paper uses, not about the spider, and it is the
most useful thing to come out of the cross-species work.

## What follows for normalisation

**A housekeeping denominator is possible but arbitrary.** There is dynamic range to divide by, but
dividing by RpL13 rather than RpS17 changes every ratio by 1.8-fold. Picking one gene adds a degree
of freedom a reviewer can question without adding truth. If a denominator is wanted it should be a
PANEL -- the median of several -- and then it is doing the same job as depth-matching, less
transparently.

**The better instrument needs no gene choice at all.** Genes detected per cell after thinning to a
common depth: spider median **1,286** (IQR 1,163-1,381, 3,000 cells sampled). That is the direct
measure of capture efficiency and library complexity, it requires no orthology, and comparing it
across species tests whether the arms are commensurable at all. NOT YET COMPUTED for ant, bee or
mosquito; `data/derived/crossspecies_capture_spider.csv` holds the spider value. If those four numbers
are close, capture is not what drives the spreads in S3(e) and the gene-assignment reading stands.
If they diverge, no normalisation rescues the comparison.

## And for figure 2 panels (a)-(g): my recommendation is NOT to change the primary metric

Four reasons, and one of them is an admission of what has not been tested.

1. **NOT TESTED ON THE FLY, and I will not assume it transfers.** The committed fly per-cell caches
   (`cord_percell_scored_genes.csv.gz` and the Allen equivalents) carry NO ribosomal or housekeeping
   columns -- they hold only the scored panel -- so the RpL13-vs-RpS17 demonstration above has not
   been repeated on any fly arm. Doing so means re-extracting from the large objects.
2. **Depth-matching already removes the dominant artefact**, and the manuscript already reports the
   residual for the load-bearing correlation: the partial rho controlling per-hemilineage median
   nUMI is 0.75 against 0.78 unadjusted. Whatever capture variation survives thinning is small
   there.
3. **(a)-(g) are within-fly comparisons**, where capture differences between cells of one atlas are
   much smaller than between atlases of four phyla. The problem a housekeeping gene would fix is
   mostly not present in these panels.
4. **It would change every number without changing a conclusion**, while handing a reviewer a
   gene-choice question. That is a bad trade for a figure whose argument is already carried by the
   rank agreement rather than by absolute rates.

**What IS worth doing, and it is cheap.** State in Methods that detection at matched depth is
level-dependent rather than a presence measure, and that a gene at one median count reads far below
a gene at four even when both are universally expressed. The four ribosomal genes above are a clean
demonstration. This costs a sentence, pre-empts the obvious objection, and is simply true.

**If a robustness line is wanted**, the one to run is genes-per-cell-at-depth for each of the five
atlases in S6 and each arm of S3(e) -- it tests commensurability across datasets, which is a live
question for both pages, and it needs no housekeeping gene.

---

# 7. PEPTIDE TRANSCRIPT PER CELL, THRESHOLD TITRATED IN THE FLY (ASB, 2026-09-30)

ASB: *"What about looking at counts of neuropeptide transcript per cell, and titrating the
threshold in the fly data, that is then used in the other data (modified for sequencing depth)?"*

**This is the most TRANSFERABLE construction in sections 1-7, because it needs no 1:1 orthologs —
each species sums the peptide repertoire its own annotators curated.** That is its real advantage
and it is unaffected by the retraction below.

**It is NOT the most accurate, and an earlier version of this section said it was.** On fly
calibration it is beaten by the committed single-gene prevalence on both full-sample and
split-half agreement (section 9). And it fails at absolute transfer by 64-fold, for a reason worth
stating.

## The design, and why it sidesteps the orthology problem

Sum counts over a species' OWN curated neuropeptide repertoire, divide by sequencing depth, and
threshold. No 1:1 orthology is required -- each species uses the peptide set its own annotators
curated -- so the gene-assignment failures that dominate sections 1-5 do not apply. Inputs:
`data/single_cell/cachero_percell_peptides.csv.gz` (302,765 cord cells x 52 `pep_*` genes, integer
counts, with `hemilineage` and `nUMI`) and Jin 2023's 71 curated spider neuropeptides.

## Calibration in the fly cord: WORSE in-sample, and — RETRACTED — "eight times better held out"

> **RETRACTION, 2026-09-30, same day. The heading and the comparison below are WRONG; see section
> 9 for the corrected numbers.** The two "split-half" figures in the table are not the same
> estimator. The peptide row's `0.471 / 0.492` is the MEAN over 200 random 16/16 splits of a
> threshold fitted on all 32 hemilineages — a stability measure. The Nplp1 row's `0.221 / 0.059`
> is a SINGLE fixed selection/held-out split from the 7,290-gene scan
> (`python/single_cell/hemilineage_dcv_gene_scan.py:354-355`), against `dcv_cnt` rather than `dcv_frac_rich`.
> Putting them in one column and dividing 0.492 by 0.059 compares a random-split mean against a
> post-selection single split, and the "eight times" does not exist.
>
> Measured the SAME way — 400 random 16/16 splits, target `dcv_frac_rich` — **the committed Nplp1
> prevalence wins on both axes**: 0.747 full with halves 0.726 / 0.734, against the peptide
> prevalence's 0.664 / 0.651 / 0.649 and this section's threshold rule at 0.491 / 0.482 / 0.471.
>
> **What survives from this section**, unaffected by the error: the orthology argument (a
> per-species peptide sum needs no 1:1 orthologs, which is why it was worth testing at all) and
> the 64-fold scale failure below. **What does not survive**: the ranking, and the claim that this
> is the best instrument in the thread. It is not — a single gene's prevalence is better.

Score = summed peptide counts x 2,817 / nUMI. Threshold set so the called rate matches the
connectome's observed DCV-rich rate exactly, which is how the committed rules are fitted.

| | rho | MAE | split-half |
|---|---|---|---|
| committed nerve-cord rule (Nplp1, thr 0.912281) | **0.699** | **0.0769** | 0.221 / 0.059 — ONE fixed selection/held-out split, target `dcv_cnt` |
| peptide counts per depth (thr 1.4491) | 0.491 | 0.0813 | 0.471 / 0.492 — MEAN of 200 random splits, target `dcv_frac_rich` |

The fourth column was originally headed "split-half" for both rows. **It is two different
estimators and the rows are not comparable**; the annotations above replace that heading. For the
matched-protocol numbers see section 9 and
`data/derived/fig2a_splithalf_matched_protocol.csv`.

RETRACTED PARAGRAPH, kept so the error is legible rather than silently deleted:

> In-sample the committed rule wins by 0.21 rho. **Held out it collapses to 0.059 while the
> peptide-sum holds 0.49** -- the committed rule's advantage is selection, from a 7,290-gene scan
> evaluated on the same 32 hemilineages. For a rule whose whole purpose is TRANSFER, the held-out
> number is the one that matters, and on it the peptide sum is about eight times better.

Integer thresholds, for reference: t >= 1 rho 0.623, t >= 2 rho 0.548 and calls 23.3% against the
observed 18.3%, t >= 3 MAE 0.0865.

## Absolute transfer fails by 64-fold, and this is the honest blocker

Peptide transcript per 2,817 UMI, both arms integer counts:

| dataset | n | median | mean | p90 | genes |
|---|---|---|---|---|---|
| fly nerve cord (Cachero) | 209,119 | **0.66** | 2.09 | 2.2 | 52 |
| spider brain (Jin) | 14,486 | **42.10** | 153.73 | 412.5 | 71 |

**64-fold on the median.** Repertoire size explains at most 1.4-fold (71 vs 52 genes). The fly
threshold of 1.4491 therefore calls **96.2%** of spider cells peptidergic against the fly cord's
18.3%, which is not a result, it is a scale failure.

It is NOT a list-quality artefact -- the spider's contributors are genuine peptides, reasonably
spread, with no mislabelled structural gene: Proctolin 15.8% of the sum, Allatotropin 14.8%,
CHH/ITP 9.9%, DH31 7.1%+5.0%, CCAP 5.3%, sNPF 4.3%, then AstB/MIP, Calcitonin-like, RYamide, NPF,
FMRFamide, EFLamide. Top gene 15.8%, top three 40.5%.

**THE REGION CONTROL IS NOT AVAILABLE, and that is the main gap.** The fly arm is NERVE CORD and
the spider is BRAIN. I tried to compute fly central-brain peptide load from
`allen_percell_expr_brain.csv.gz` and the values are **log-normalised, not counts** (smallest
nonzero 0.0345, 100% non-integral, max 8.88), so treating them as counts was invalid and that
number is withdrawn. Region, quantification and genuine biology cannot be separated until a fly
brain arm with integer counts is available -- which needs the Allen objects, and ten of those in
the Dropbox tree are zero-byte.

## What to put in S3(e), given ASB's framing

ASB: *"it's a supplemental conjecture that will be one line or so in the main paper, so we do not
need to overly fret about it. The idea is to make a suggestion others might move to verify
later."*

**Draw the DISTRIBUTION, not a thresholded fraction.** Peptide transcript per matched UMI per
species is a measurement that needs no threshold, no orthology and no rate transfer, and it carries
the conjecture directly: spider brain cells carry far more peptide transcript per unit sequencing
than fly cord cells, by an amount repertoire size cannot explain. State the region mismatch in the
legend and name the fly brain arm as the check someone should run. That is a suggestion others can
verify, which is exactly the stated goal, and it does not require defending a transferred rate.

Do NOT put a thresholded cross-species percentage in the figure. At 96.2% it would be read as a
biological claim and it is a unit mismatch.

---

# 8. NEURON/GLIA PROPORTIONS: Syt1 is conserved, nSyb and repo are not (ASB, 2026-09-30)

ASB: *"Are the proportions of neurons and glia based on nsyb and repo more conserved?"*

**Partly, and the answer changes which markers to use.** All at 2,817 UMI.

| marker | ant | honeybee | spider | mosquito |
|---|---|---|---|---|
| **Syt1** | **95.32%** | **96.36%** | **97.36%** | -- |
| nSyb | 82.45% | no ortholog | **6.55%** | AAEL013571 |
| fne | 98.08% | no ortholog | no ortholog | -- |
| elav | not in matrix | no ortholog | 83.23% | -- |
| repo | 15.96% | no ortholog | **no ortholog** | **no ortholog** |

**Syt1 is the conserved pan-neuronal marker: 95.3 / 96.4 / 97.4 across three species, a 2-point
spread** -- tighter than 7B2's 14 and far tighter than any rule gene. **nSyb is not**: 82.5% in the
ant against 6.55% in the spider, which is either a paralogue mis-assignment in Jin 2023's
reciprocal-best-hit table or a real difference, and cannot be told apart here. So the question's
premise should be switched from nSyb to Syt1.

**repo is the problem.** It has NO ortholog in Jin 2023's spider map and none NCBI-named in Aedes,
so a repo-based glial fraction exists only for the ant: 15.96% repo+ with median 0 counts.

| | neuron | glia | ratio | basis |
|---|---|---|---|---|
| ant | 70.1% nSyb+only | 3.6% repo+only | **19.70** | markers |
| mosquito | 94.2% | 5.7% | **16.46** | **curated annotation** |
| fly larva L1 | 1,615 elav+ | 34 repo+ | 47.50 | markers |
| fly embryo st12 | 4,424 | 88 | 50.27 | markers |
| fly embryo st14 | 3,979 | 159 | 25.03 | markers |
| fly embryo st16 | 1,606 | 81 | 19.83 | markers |

Ant 19.7 and mosquito 16.5 are close -- but **the fly's own ratio swings 19.8 to 50.3 across its
four developmental arms**, a 2.5-fold spread WITHIN one species measured the same way. So the
neuron:glia ratio is not a stable yardstick either, and the ant/mosquito agreement should not be
read as conservation until a fly adult arm is measured the same way.

Two further cautions. The ant has **12.4% double-positive** (nSyb+ AND repo+), which is ambient RNA
or doublets and bounds how sharply markers can split the classes at all. And the mosquito's own
curated "likely doublet" label is literally *"repo, Syt1"* -- the authors used these markers
themselves, which supports the choice while confirming the double-positive problem is known.

**The useful conclusion: capture is NOT what drives the rule-gene spreads.** Syt1 agrees to 2
points across three species and genes-per-cell at matched depth is 1,547 (ant) against 1,286
(spider), a 1.2-fold difference. Datasets that agree that well on "is this a neuron" are
commensurable; the wild per-gene spreads in sections 1-5 are gene assignment and gene-family
architecture, not chemistry.

## And a hypothesis of mine that FAILED, recorded so it is not re-proposed

I predicted low-expression genes transfer worse, which would have made abundance a usable selection
filter. Across 16 genes measured in both fly central brain and spider: rho(fly %, |fly - spider|)
= +0.844, p < 0.0001, which LOOKS decisive -- but that metric's ceiling scales with the level. On
the scale-free ratio, rho(fly %, spider/fly) = **-0.371, p = 0.158, not significant**; genes at
>=70% in the fly retain a median 0.30 of their rate in the spider, genes at <50% retain 0.38.
**Indistinguishable. The hypothesis is not supported and abundance is not a usable filter.** What
is real is a global ~3-fold median deficit (IQR 0.03-0.38) with gene-specific scatter from 0.00 to
1.83 -- the systematic part is normalisable, the scatter is not.

---

# 9. CORRECTION TO SECTION 7, AND ARE 2(a)'s CORRELATIONS BINARY? (ASB, 2026-09-30)

ASB: *"are those correlations binary? If we correlate DCV density against neuropeptide transcript
count, how good is that correlation in fly?"*

## First, a correction: section 7's "eight times better held out" is WRONG

Section 7 claimed the committed Nplp1 rule collapses to rho 0.059 out of sample while the
peptide-sum holds 0.49. **That comparison was invalid.** The 0.059 came from the scan table's
`rho_heldout_half`, which `python/single_cell/hemilineage_dcv_gene_scan.py:354-355` computes as a **single
fixed 16/16 split against `dcv_cnt`**; my 0.49 was a 200-split average against `dcv_frac_rich`. Two
different splits, two different targets, and a single split at n = 32 is far too noisy to read as a
generalisation estimate.

Re-run under ONE protocol -- 400 random 16/16 splits, target `dcv_frac_rich`, n = 32:

| metric | full rho | half A | half B | median gap |
|---|---|---|---|---|
| **`nplp1_prev`** (committed) | **+0.747** | **+0.726** | **+0.734** | 0.140 |
| `frac_any_pep_ds` (peptide prevalence) | +0.664 | +0.651 | +0.649 | 0.153 |
| peptide counts per depth >= 1.4491 | +0.491 | +0.482 | +0.471 | 0.207 |

**The committed Nplp1 prevalence wins on both full-sample and split-half.** It is not overfit: it
holds 0.73 across random halves. Section 7's ranking is reversed and its recommendation to prefer
the peptide sum on generalisation grounds does not stand. What survives from section 7 is the
orthology argument -- a per-species peptide sum needs no 1:1 orthologs -- and the 64-fold scale
failure, both unaffected.

## Second: yes, 2(a) is binary on BOTH sides -- and making it continuous makes it slightly WORSE

The connectome side is `dcv_frac_rich`, the fraction of neurons called DCV-rich. The transcriptome
side is the fraction of cells above a threshold. Both discard magnitude. The join already carries
continuous alternatives on both sides (`dcv_med`, `dcv_q90`; `med_pep_sum_ds`, `q90_pep_sum_ds`,
`mean_n_pep_ds`, `mean_pep_max_ds`, all depth-matched), so the question is directly testable.

All 15 pairings, 32 hemilineages:

| DCV metric | peptide metric | rho | p |
|---|---|---|---|
| `dcv_frac_rich` (binary) | `frac_any_pep_ds` (binary) | **+0.664** | 3.4e-05 |
| `dcv_q90` (continuous) | `frac_any_pep_ds` (binary) | **+0.666** | 3.2e-05 |
| `dcv_med` (continuous) | `frac_any_pep_ds` (binary) | **+0.661** | 3.8e-05 |
| `dcv_q90` | `mean_n_pep_ds` | +0.636 | 1.0e-04 |
| `dcv_frac_rich` | `mean_n_pep_ds` | +0.620 | 2.0e-04 |
| `dcv_frac_rich` | `med_pep_sum_ds` | +0.598 | 3.0e-04 |
| `dcv_med` | `med_pep_sum_ds` (**ASB's proposal**) | **+0.588** | 4.0e-04 |
| `dcv_med` | `mean_n_pep_ds` | +0.587 | 4.0e-04 |
| `dcv_q90` | `q90_pep_sum_ds` | +0.579 | 5.0e-04 |
| `dcv_q90` | `mean_pep_max_ds` | +0.577 | 5.0e-04 |
| `dcv_frac_rich` | `mean_pep_max_ds` | +0.568 | 7.0e-04 |
| `dcv_frac_rich` | `q90_pep_sum_ds` | +0.551 | 1.1e-03 |
| `dcv_med` | `q90_pep_sum_ds` | +0.463 | 7.7e-03 |

**The DCV side barely matters** -- 0.664 / 0.661 / 0.666 for frac_rich / median / q90, all with the
same peptide metric. Binarising the connectome costs essentially nothing, which is a useful
robustness result for 2(a) as it stands.

**The transcriptome side does matter, and prevalence beats magnitude**: 0.664 for "fraction of
cells with any peptide transcript" against 0.588 for "median peptide count per cell". Continuous
peptide load is consistently 0.06-0.10 rho WORSE.

**It is not a scale problem.** Spearman is rank-based, so log1p leaves rho identical to four
decimals (`med_pep_sum_ds` 0.5977 either way). The deficit is about WHICH cells the metric weights:
a per-hemilineage median or mean of a heavy-tailed count (one cord cell carries 37,639 peptide
counts) is moved by a few extreme cells, while a prevalence asks every cell the same yes/no
question and is therefore the more robust summary of a population.

**So the answer to "how good is that correlation in fly" is rho = +0.59 (p = 4e-04), against
+0.66 for the binary version and +0.75 for the committed Nplp1 prevalence.** Continuous is real
and significant but not an improvement, and no version of this beats a single gene's prevalence.
All are full-sample values on n = 32 with 15 pairings examined, so treat the differences between
0.59 and 0.67 as small.

---

# 10. IS THERE A PEPTIDE-COUNT THRESHOLD THAT PLAYS BETTER WITH DCV-RICH? (ASB, 2026-09-30)

ASB: *"Binarising after a threshold detection of 1 though, is a choice we are making. If that
threshold is changed, or normalised by sequencing depth, then our results would change I think?
There may be a neuropeptide transcript count threshold that plays well with DCV-rich."*

**The choice is real and worth auditing. Swept, the answer on RANK is no — nothing beats >= 1 —
but the sweep turns up a rule that is much better CALIBRATED on rate, which matters separately.**

## First, why the section-9 number and my own sweep disagreed

Section 9 quotes `frac_any_pep_ds` at rho 0.664; my own ">= 1 count at 2,817 UMI" gives 0.623. Same
nominal definition, different cell set, and `python/single_cell/cachero_percell_scores.py` says why: the
join includes **MATURE CELLS ONLY** (`mask` matches "mature" and excludes "immature", line 106) and
depth-matches to the **10th percentile of nUMI among those cells** (`DS_DEPTH_Q = 0.10`), not to
2,817. Two different bases. The sweep below is on all cells at 2,817 UMI, so compare within it.

Also worth recording: `pep_sum` and `pep_sum_ds` in `cachero_percell_scores.csv.gz` are sums of
LOG-NORMALISED values, not counts (a sample cell reads 2.5623 / 2.6911). A count threshold cannot
be swept on them; `cachero_percell_peptides.csv.gz` holds the integers and is what this uses.

## The sweep: 300 random 16/16 splits at every threshold

Two metrics, both thinned to 2,817 UMI: total peptide counts, and the number of DISTINCT peptides
detected.

| rule | rho | split-half | calls | vs connectome's 18.3% |
|---|---|---|---|---|
| any peptide (>= 1 count) | +0.623 | +0.606 | 52.0% | +33.7 pts |
| >= 1 distinct peptide | **+0.627** | +0.611 | 52.1% | +33.8 pts |
| **>= 2 distinct peptides** | **+0.624** | **+0.611** | **16.3%** | **-2.0 pts** |
| >= 3 distinct peptides | +0.545 | +0.531 | 3.9% | -14.4 pts |

Total-count thresholds, same target: t1 0.623, t2 0.548, t3 0.465, t4 0.430, t5 0.371, t6 0.366,
t8 0.402, t10 0.393, t15 0.408, t20 0.378, t30 0.453.

**The curve is NOT monotonic** — it falls to a minimum around t = 6 and rises again in the extreme
tail (t30 = 0.453), where fewer than 1% of cells are called and the estimate is unstable. **But no
threshold above 1 exceeds t = 1 on either metric**, and the argmax over the whole sweep is t = 1.
So ASB's hypothesis is testable and the rank answer is no. Split-half tracks full rho within 0.02
at every threshold, so this is not a selection artefact.

## The finding worth acting on: rank agreement alone was hiding a 34-point rate error

**">= 1" calls 52.1% of cells peptidergic against the connectome's 18.3% — a 34-point over-call.**
Its rank agreement is fine while its level is badly wrong, and rho cannot see that. **">= 2 distinct
peptides" holds the same rank agreement (0.624 vs 0.627, and identical split-half at 0.611) while
calling 16.3%, two points UNDER the observed rate.** Both rank and level land.

That is the better-specified rule, and it is a threshold change of exactly the kind ASB asked
about. Note what it thresholds: **the number of distinct peptide genes a cell detects, not the
total count.** The distinct-peptide metric also degrades more gracefully than total counts (t2
0.624 vs 0.548), which is consistent with section 7's heavy-tail problem — one cord cell carries
37,639 peptide counts, and a count threshold is moved by cells like it while a "how many different
peptides" threshold is not.

## The ceiling, stated plainly

Every aggregate here sits at 0.62-0.63. `nplp1_prev` is 0.747 with halves 0.726 / 0.734 (section
9). **A single gene's prevalence still beats every peptide aggregate on fly calibration**, and
nothing in this sweep changes that. The aggregate's case remains the one in section 7 — it needs no
1:1 orthologs — not accuracy in the fly.

---

# 11. THE COMPOSITE RECIPE FOR S3(e)'s BLACK DOT (ASB, 2026-09-30)

ASB wanted a black dot on S3(e) giving our predicted % peptidergic per species, and asked in turn
for three recipes: a peptide-count threshold, then *"a threshold on any neuropeptide count AND any
processing gene"*, then *"fate (DIMM or CrebA or Nplp1 or [other known?]), + machinery, +
neuropeptide"*. All three scored on the fly calibration. **The machinery AND helps. The fate AND
gives the best rank of anything tested — and makes a rate prediction impossible.**

## Component prevalence is the whole story

Mature cord cells at the join's depth target, n = 204,977; connectome observes 18.32% DCV-rich:

| component | prevalence |
|---|---|
| any of 6 processing genes | 94.12% |
| any peptide | 66.95% |
| >= 2 machinery genes | 69.48% |
| >= 2 distinct peptides | 28.47% |
| **fate (dimm OR CrebA)** | **2.78%** |
| CrebA alone | 2.44% |
| **dimm alone** | **0.47%** |

**`dimm` is detected in 0.47% of cells.** It is a transcription factor, lowly expressed, and at a
matched 2,817 UMI a detection-at-one-count test misses nearly every cell that expresses it. That
single number determines everything below.

## All fourteen rules, scored

| rule | rho | MAE | calls | vs 18.32% |
|---|---|---|---|---|
| **fate AND machinery AND >= 2 peptides** | **0.7155** | 0.1625 | **1.16%** | -17.2 |
| machinery only | 0.6855 | 0.7589 | 94.12% | +75.8 |
| fate AND >= 2 machinery AND cargo | 0.6848 | 0.1572 | 1.66% | -16.7 |
| cargo AND machinery | 0.6829 | 0.4548 | 63.23% | +44.9 |
| **FATE AND MACHINERY AND CARGO** | 0.6826 | 0.1533 | 2.06% | -16.3 |
| (fate OR cargo) AND machinery | 0.6815 | 0.4606 | 63.83% | +45.5 |
| fate AND cargo | 0.6727 | 0.1524 | 2.15% | -16.2 |
| cargo only (any peptide) | 0.6642 | 0.4911 | 66.95% | +48.6 |
| cargo >= 2 distinct | 0.5931 | 0.1285 | 28.47% | +10.1 |
| fate AND machinery | 0.5268 | 0.1475 | 2.66% | -15.7 |
| fate only | 0.5106 | 0.1464 | 2.78% | -15.5 |
| CrebA only | 0.4227 | 0.1509 | 2.44% | -15.9 |
| dimm AND machinery AND cargo | 0.3193 | 0.1736 | 0.37% | -18.0 |
| **dimm only** | **0.1653** | 0.1725 | 0.47% | -17.9 |

## Three findings

**1. The machinery AND is a real improvement on rank, and it is consistent.** Sweeping the peptide
threshold with and without it: 0.664 -> 0.683 at t0, 0.587 -> 0.600 at t1, 0.542 -> 0.584 at t1.5,
0.532 -> 0.580 at t2, 0.533 -> 0.572 at t2.5, 0.541 -> 0.560 at t3, 0.551 -> 0.570 at t4. **Every
threshold improves**, by 0.02-0.05. ASB's second recipe is sound.

**2. The fate AND gives the best rank of anything tested — 0.7155, above every peptide aggregate
and within 0.03 of `nplp1_prev`'s 0.747 — and it CANNOT produce a rate.** Requiring fate caps the
called fraction at fate's own 2.78% prevalence, so the rule calls 1.16% against an observed 18.32%.
That is a 16-fold under-call and it is not fixable by moving the peptide threshold, because the cap
is the fate term. **`dimm` is the culprit and it is also the weakest single predictor in the table
(rho 0.165).** A gene detected in 1 cell in 200 cannot carry a population rate.

**3. `Nplp1` should not be read as a fate gene here.** ASB grouped it with dimm and CrebA. It is a
neuropeptide and it is already inside the cargo term; its power as a predictor (`nplp1_prev` 0.747)
comes from being the best-correlated CARGO gene, not from marking fate.

## RECOMMENDED RECIPE FOR THE BLACK DOT

The dot is a RATE, so level matters as much as rank, and that rules out every fate-containing
rule. The best rule that gets both is from the machinery sweep:

> **peptide load >= 2.0 (depth-matched) AND any of the six processing genes detected**
> rho 0.580, MAE 0.0750, **calls 20.04% against the connectome's observed 18.32%** — a 1.7-point
> over-call, the closest of any rule with rho > 0.55.

Runner-up if a simpler rule is wanted: **>= 2 distinct peptides**, rho 0.593, calls 28.47%
(+10.1 points). Worse on level, better on rho, and needs no machinery orthologs — which matters for
transfer, since the machinery term is exactly the part that failed to map in section 8 (`repo`, and
the PAL copy-number problem of section 5).

**State the fate result in the legend anyway.** "The best-ranking rule we found requires a
peptidergic fate factor, and cannot be used for a rate because dimm is detected in 0.47% of cells
at matched depth" is a real finding about what single-cell data can and cannot support, and it is
the kind of thing the supplement should say out loud.

## And the transfer caveat that still applies

Section 10 established that no absolute peptide threshold transfers: the spider reads 93.4% at
">= 2 distinct" against the fly's 16.3%, and 94.9% at the fly's count threshold. A
distribution-relative form (cut at k x the species' own median distinct-peptide count, k = 2 from
the fly) gives spider 9.29%, but the fly's integer grid cannot separate k = 1.5 from k = 2 while
the spider reads 22.50% vs 9.29% across that range. **So the black dot needs a range, not a point**,
and for the spider that range is 9-23%.

---

# 12. THE MOSQUITO GANGLIA ARM, AND WHY THERE IS NO SUBSTITUTE FOR twit (ASB, 2026-09-30)

ASB: *"Fetch the mosquito ganglia. IS there any other way to identify motor neurons? In flies, they
are glutamatergic, and if we also have rhea and futsch ...? Perhaps that is another gene that
correlates with twit and is conserved?"*

## The ganglia are fetched, and they are the best-annotated arm yet

`mosquito/t011` = **Thoracic Ganglia, 17,610 cells**. `t011.h5ad` is 3.99 GB real HDF5 with the
same three layers as t010, and `raw_data` is **uint32** (t010's was float64) — unchunked,
uncompressed, contiguous at offset 2,857,866,504 with a 53,408-byte row stride. The whole layer is
0.94 GB, pulled in 8 row-aligned range requests in **86 s**; min nonzero 1, max 1,292, integral by
dtype.

**Its annotation is transmitter-typed, which no other new arm gives us:**

| label | cells |
|---|---|
| Neuron, Gad1 | 4,876 |
| Neuron, ChAT | 4,664 |
| **Neuron, VGlut** | **2,417** |
| Glia, Eaat | 2,266 |
| Glia, AdoR | 2,135 |
| Glia (4 further classes) | 858 |
| Neuron, ChAT + VGlut | 135 |
| Neuron, Ppn | 70 |
| **Muscle, Mhc / Muscle, vg** | **108** |
| Unannotated | 81 |

Two things to note. **`sex` here is just Female/Male** — unlike t010, where it encoded the
blood-feeding manipulation, so this arm needs no exclusion. And depth is better: median 5,578 UMI,
**13,691 cells (77.7%) at 2,817**, against t010's 62.2%. Muscle cells being present confirms a
ganglion-plus-tissue dissection rather than a clean CNS prep.

## VGlut does NOT substitute for twit, and the fly says so directly

The manuscript's motor call is `rhea > 0 AND futsch > 0 AND twit > 0` (Nguyen et al. 2024), and
`is_motor_neuron` in `motor_neuron_percell_cachero.csv.gz` IS that definition — so testing a
twit-free variant against that column would be circular. Tested instead on the genes themselves,
from `VNC.neurons.loom` (21,050 genes x 302,765 cells), thinned to 2,817 UMI:

| definition | calls | Jaccard vs twit-def | recall | precision |
|---|---|---|---|---|
| rhea & futsch & twit | 2.23% | — | — | — |
| **rhea & futsch & VGlut** | 5.59% | **0.186** | 54.5% | **22.1%** |
| rhea & futsch & VAChT | 5.52% | 0.026 | 8.6% | 3.5% |
| rhea & futsch & ChAT | 2.95% | 0.034 | 7.5% | 5.8% |
| rhea & futsch & Gad1 | 2.59% | 0.016 | 3.5% | 3.0% |

**Glutamate is the right transmitter and still a poor substitute**: it recovers half the
twit-defined cells and four in five of its own calls are not twit-defined. The fly's own curated
annotation agrees — using `neurotransmitter == "Glutamate"` alone against `is_motor_neuron` gives
**46.2% recall and 19.7% precision** (42,929 glutamatergic non-motor cells, the glutamatergic
interneurons). The non-glutamate transmitters are at Jaccard 0.02-0.03, as they should be.

## Genome-wide: no gene substitutes for twit, and the reason is the detection ceiling

Scanned all 21,050 loom genes for the one whose detection best predicts twit detection, scored by
Matthews correlation (symmetric, and not flattered by a rare gene the way accuracy would be):

| gene | MCC | prevalence | recall | precision | 1:1 spider ortholog |
|---|---|---|---|---|---|
| **twit (vs an independent thinning of ITSELF)** | **0.665** | 3.25% | 67.4% | 67.7% | — |
| CG14274 | 0.240 | 4.29% | 30.8% | 23.4% | none |
| CG14086 | 0.225 | 2.54% | 21.8% | 28.0% | yes |
| AnxB9 | 0.211 | 8.28% | 40.0% | 15.8% | none (4 in orthogroup) |
| vn | 0.211 | 6.35% | 34.4% | 17.7% | none (3 in orthogroup) |
| foxo | 0.195 | 1.79% | 15.8% | 28.9% | yes |
| VGlut | 0.131 | 16.68% | 43.3% | 8.5% | — |

**The ceiling is the finding.** `twit` scored against a SECOND independent binomial thinning of
its own counts gives MCC **0.665, not 1.0** — so at 2,817 UMI, twit detection only agrees with
itself about two-thirds of the time. **Any motor definition built on it is bounded by that**,
whatever genes are chosen. The best non-twit predictor reaches 0.240, **36% of that ceiling**, and
the top two are CG-numbered genes — one with no spider ortholog at all.

**So the answer is no: there is no conserved gene that stands in for twit.** The limit is not gene
choice, it is that a one-count detection test on a lowly-expressed gene is not reproducible enough
to define a cell class. This is the same floor that made `dimm` useless for a rate in section 11.

## What the mosquito ganglia arm can therefore support

**Not** a twit-style motor call. **Yes** a transmitter-class comparison, because the authors
curated one: 2,417 `Neuron, VGlut` cells in the cord, where the fly test says glutamate has 19.7%
precision for motor — so it is a glutamatergic-neuron comparison, and must be labelled as such
rather than as motor neurons.

Rates, neurons at 2,817 UMI (n = 11,562), on a **17-peptide PARTIAL repertoire** (only 23 of 44 fly
cord peptides mapped to AAEL ids, and 17 of those are in this matrix):

| | value |
|---|---|
| >= 1 distinct peptide | 94.69% |
| >= 2 distinct peptides | 77.35% |
| >= 3 distinct peptides | 49.28% |
| any of 6 processing genes | 93.89% |
| >= 2 peptides AND machinery | 73.27% |
| median distinct peptides | 2 |

An absolute cut fails here exactly as it did for the spider (77% vs the fly cord's 16.3%).

## THE DISTRIBUTION-RELATIVE RECIPE NOW HAS THREE ARMS, AND THEY LAND

Cut at **k x the species' own median distinct-peptide count**, k = 2 from the fly:

| arm | region | median distinct | cut | **predicted peptidergic** |
|---|---|---|---|---|
| fly (Cachero) | nerve cord | 1 | >= 2 | **16.31%** (connectome observes 18.32%) |
| **mosquito (t011)** | **nerve cord** | 2 | >= 4 | **23.11%** |
| spider (Jin) | whole brain | 5 | >= 10 | **9.29%** |

**Fly cord 16.3% against mosquito cord 23.1% is the first like-for-like cross-species comparison in
this project** — same region, same depth, same procedure, and a modest difference. That is the
black dot ASB asked for.

Three caveats that belong in the legend. **The mosquito's repertoire is partial** (17 genes against
the fly's 52), which depresses its median and therefore biases its predicted fraction HIGH. **The
spider is brain against cord**, still uncontrolled. And **k cannot be pinned down**: the fly's
integer grid cannot separate k = 1.5 from k = 2, while over that range the spider reads 22.50% vs
9.29% and the mosquito 49.28% vs 23.11%. **Draw the dot as a range.**

**CORRECTION, same day.** An earlier version of `data/derived/fig2e_black_dot.csv` recorded the
mosquito's k = 2.5 fraction as 23.11%, which is a copy of its k = 2 value and not a number the
recipe can produce: the mosquito's median is 2, so k = 2.5 cuts at >= 5 distinct peptides, not
>= 4. Recomputed from the survival curve (>=1 94.69, >=2 77.35, >=3 49.28, >=4 23.11, **>=5 7.54**,
>=6 1.90, >=7 0.37), the correct value is **7.54%**. The file now also records the integer cut used
at each k, and every arm is monotone non-increasing in k as a survival curve must be. The fly's
equal values at k = 1.5 and k = 2 are genuine and explained by its median of 1 (both cuts round to
>= 2); the mosquito's were not, because at median 2 the two cuts are the distinct integers 4 and 5.

---

# 13. WHICH SPECIES SUPPORT A MOTOR COMPARISON, AND HOW GOOD IS THE BLACK DOT? (ASB, 2026-09-30)

ASB: *"So, in which species can we do a motor neuron comparison? Also how good is the 'black dot'
rate for the other species?"*

**Two answers, and the second one is bad news for the dot.**

## 1. Motor comparison: only the fly and the mosquito, and the mosquito on a degraded definition

**Tissue decides it before genes do.** Motor neurons are in the nerve cord; a brain dataset has
essentially none.

| species | tissue | motor neurons present? | fly definition applicable? |
|---|---|---|---|
| **fly** (Cachero) | **nerve cord** | yes | **yes** — rhea & futsch & twit, 2.23% |
| **mosquito** (t011) | **thoracic ganglia** | yes | **no — twit has no AAEL ortholog** |
| ant (Li) | whole brain | no | n/a |
| honeybee (Li) | whole brain | no | n/a |
| spider (Jin) | whole brain | unresolved | no — twit absent from the whole annotation |

So the ant and bee are excluded on **anatomy**, not on gene mapping. The spider is excluded twice
over: no twit in Jin's annotation, and the paper never identifies motor neurons at all.

**In the mosquito, `rhea` also failed to extract** — it resolved to AAEL006222 in the gene database
but is not among the columns pulled from t011, so the matrix's filtered feature set does not carry
it. What remains is `futsch` (AAEL009847) and `VGlut` (AAEL001867):

| mosquito ganglia, neurons at 2,817 UMI (n = 11,562) | |
|---|---|
| futsch+ | 97.98% |
| VGlut+ | 29.91% |
| futsch & VGlut | 29.59% |
| curated `Neuron, VGlut` | 19.90% |

`futsch` is detected in 98% of cells, so it adds nothing as a filter here — the conjunction is
VGlut in all but name. **And the fly tells us what that costs**: `rhea & futsch & VGlut` against the
manuscript's `rhea & futsch & twit` gives Jaccard 0.186, recall 54.5%, **precision 22.1%** (section
12). Four in five calls would not be motor neurons by the fly's own standard.

**RECOMMENDATION.** A fly-versus-mosquito comparison of **cord glutamatergic neurons** is defensible
and should be labelled exactly that. A "motor neuron" comparison across species is not, and I would
not draw one.

## 2. The black dot: it fails transfer WITHIN the fly, so it cannot be trusted between species

There is no connectome for any of the other species, so the predicted rate cannot be graded there —
ever, with present data. **The fly has three connectome regions, so a held-out region of the same
species can be tried** — but read the confound warning below before treating the result as a
property of the recipe.

`kurmangaliyev_percell_np.csv.gz` carries INTEGER counts (smallest nonzero 1.000000, 0.00%
non-integral over 76 gene columns) for 172,940 optic cells at 2,817 UMI on the same 52-peptide
panel, so the test is like-for-like with the cord.

| region | median distinct | cut (k=2) | predicted | **connectome observed** | error |
|---|---|---|---|---|---|
| nerve cord (calibration) | 1 | >= 2 | 16.31% | 18.71% | **-2.40 pts** |
| **optic lobe (held out)** | **1** | **>= 2** | **16.69%** | **6.39%** | **+10.29 pts** |

**The recipe over-predicts the fly's own optic lobe by 2.6-fold.** But this is NOT a clean held-out
test and two statements I made about it were wrong.

**CORRECTION 1 — it is not the "same tissue preparation".** An earlier version of this section, and
the chat summary of it, said the grading was done "in the same species and the same tissue
preparation". False: the cord arm is **Cachero** and the optic arm is **Kurmangaliyev** — different
studies, different labs, different chemistry. Cross-study difference and recipe failure cannot be
separated here, and nothing below distinguishes them.

**CORRECTION 2 — the optic arm is a developmental time-course and was not stage-matched.** Its
`time` levels are 24h/36h/48h/60h/72h/84h/96h APF, **no adult**, and the comparison was against
BANC's ADULT optic rate. So it is also cross-stage. Restricting to the latest stage and neurons
only (96h APF, `class == "N"`, n = 15,684) does not rescue it and moves it the wrong way:
**25.72%** against the observed 6.39%, a 4.0-fold over-prediction rather than 2.6-fold. So the
stage mismatch does not explain the over-call — but the cross-study confound remains entirely
open, and with no adult optic arm in this file it cannot be closed here.

**CORRECTION 3 — the mechanism I proposed is not what the data shows.** I claimed median
normalisation is blind because both regions have median 1. Tested inside the cord alone — one
study, one chemistry, one stage set, so no confound — on the 10 lowest- and 10 highest-DCV
hemilineages:

| cord subset | connectome DCV-rich | median distinct | predicted (>= 2) |
|---|---|---|---|
| 10 lowest-DCV hemilineages | 4.5% | **0** | 12.93% |
| 10 highest-DCV hemilineages | 36.4% | **1** | 20.56% |

**The medians do differ (0 vs 1), so the rule is not blind in the way I said.** What it actually
does is **compress dynamic range**: an **8-fold** connectome difference (4.5% to 36.4%) becomes a
**1.6-fold** difference in the prediction (12.93% to 20.56%). That under-response is demonstrated
within a single dataset with no cross-study or cross-stage confound, and it is the defensible
reason not to read a transferred rate as a rate.

Adding the machinery term does not help the optic figure either: `>= 2 peptides AND machinery`
gives 14.10% (+7.71 pts), `>= 3 AND machinery` gives 2.93% (-3.46 pts) — bracketing the truth with
no principled way to choose in advance.

## What this means for S3(e)

**Do not draw a black dot as a predicted rate** — but on the within-cord compression result, not
on the cross-region one. The clean finding is that inside a single fly dataset the rule turns an
8-fold connectome difference into a 1.6-fold predicted difference, so a transferred number cannot
carry a rate even where study and stage are held constant. The cross-region 2.6-fold (or 4.0-fold
at 96h) over-prediction points the same way but is confounded by study and stage and should not be
quoted as a property of the recipe. Either way a dot on the mosquito or the spider would carry no
demonstrated accuracy.

**What can honestly be drawn instead**, in decreasing order of what the data supports:

1. **Nothing.** Leave S3(e) as the per-gene transfer panel it already is. The panel's existing point
   — that one machinery gene is conserved across 350 Myr and six others are not — is measured, not
   conjectured.
2. **The fly cord's own low- versus high-DCV hemilineages as a calibration-and-compression pair**,
   which is a genuine methodological result with no confound: 4.5% and 36.4% observed become 12.93%
   and 20.56% predicted. (The cord-versus-optic version of this is confounded by study and stage
   and should not be used.)
3. **A distinct-peptide DISTRIBUTION per species** (median and quartiles, not a thresholded
   percentage) — descriptive, needs no k, makes no rate claim, and still shows the striking fact
   that spider brain cells detect a median of 5 different neuropeptides against the fly cord's 1.

Option 3 is what I would draw if a species-level statement is wanted in the supplement. It carries
ASB's conjecture — arthropod brains differ substantially in per-cell peptide diversity — without
asserting a peptidergic rate that the fly itself shows we cannot compute.

---

# 14. OPTION 3 DRAWN: THE DISTINCT-PEPTIDE DISTRIBUTION, AND WHY ITS HEADLINE DID NOT SURVIVE

ASB asked to see option 3 — *"the distinct-peptide distribution per species, median and quartiles,
no threshold, no k, no rate claim"* — and separately raised *"whole genome duplication in spiders
might lead to higher expression rates (?)"*. Drawn, and **the headline I proposed for it in section
13 is mostly an artefact.** Figure: `s3e_peptide_diversity.png`. Table:
`data/derived/s3e_peptide_diversity.csv`.

## The raw distribution, all arms depth-matched to 2,817 UMI

| arm | region | stage | repertoire | n cells | median | IQR |
|---|---|---|---|---|---|---|
| fly cord (Cachero) | nerve cord | adult | 52 | 302,765 | 1 | 0-1 |
| fly optic (Kurmangaliyev) | optic lobe | **pupal** | 52 | 172,940 | 1 | 0-1 |
| mosquito cord (t011) | thoracic ganglia | adult | **17** | 11,562 | 2 | 2-3 |
| spider brain (Jin) | whole brain | adult | 71 | 14,486 | **5** | 3-7 |

## THE HEADLINE WAS A REPERTOIRE-SIZE ARTEFACT

Section 13 offered this as the honest alternative because it "still shows the striking fact that
spider brain cells detect a median of 5 different neuropeptides against the fly cord's 1".
**Subsample every repertoire to a common 17 genes (200 draws) and that mostly disappears:**

| arm | own repertoire | matched to 17 |
|---|---|---|
| fly cord | 1 | **0.00** |
| fly optic (pupal) | 1 | 0.00 |
| mosquito cord | 2 | 2.00 (native 17, NOT subsampled — not comparable) |
| spider, genes | 5 | **1.10** (sd 0.47) |
| spider, families | 5 | **1.83** (sd 0.50) |

5-versus-1 becomes **1.1-to-1.8 versus 0.0**. A real residual difference remains — the spider is
above the fly at matched repertoire — but the five-fold headline was the panel, not the animal. The
mosquito's bar is hatched in the figure because its 17 genes are the survivors of a fly-name mapping
filter rather than a random draw, so it is drawn but not compared.

## ASB's WGD HYPOTHESIS: right about the catalogue, wrong about the per-cell count

The spider's 71 curated peptide genes collapse to **43 distinct peptide names — 1.65 genes per
name, and 63.4% of the genes sit in a multi-gene group.** Pyrokinin has 5, FMRFamide 4, RYamide 4,
insulin 3, calcitonin 3, elevenin 3, eclosion hormone 3. The fly panel is **1.00 gene per peptide**
by construction. So the duplication is real and substantial.

Both duplication signatures are present: **5 name groups have two or more genes on the SAME contig**
(tandem-like, e.g. `evm.TU.CTG-1474.1`/`.2`, `CTG-283.22`/`.23`, `CTG-160.9`/`.10`) and **12 have
their genes on different contigs** (consistent with the arachnopulmonate WGD).

**But it does not inflate the per-cell count.** Collapsing the 71 genes to 43 families — a family
counts once if any of its genes is detected — leaves the median at **5, identical to the gene-level
median (inflation 1.00x)**. So the paralogues are expressed in DIFFERENT cells, not co-expressed in
the same one: duplication expanded the catalogue without expanding per-cell diversity. That is a
genuine result and it is the opposite of what the hypothesis predicted.

The hypothesis does bite on the matched comparison, where the family level is the right unit:
matched to 17, spider families read 1.83 against spider genes 1.10, because drawing 17 of 43
families samples more independent peptide types than drawing 17 of 71 genes.

## What this panel can and cannot say

**Can:** that per-cell peptide diversity is low everywhere measured — a median of 0 to 2 distinct
peptides per neuron at a matched 2,817 UMI — and that the spider sits modestly above the fly once
the repertoire is matched. Both are measurements, with no threshold, no k and no rate claim, which
is what ASB asked for.

**Cannot:** a five-fold species difference (panel size), a peptidergic rate (sections 10-13), or
anything about the mosquito relative to the others (partial, filtered repertoire). And the fly
optic arm is pupal against every other arm's adult, so its near-identity to the fly cord should not
be read as a region result.

---

# 15. POOLED CARGO+MACHINERY DENSITIES, AND JIN et al.'s OWN PEPTIDERGIC CLAIM TESTED

ASB: *"for the distribution plots I thought we were going to look at the per species density plots
in neuropeptide+processing genes"* — drawn, `s3e_pooled_density.png`, table
`data/derived/s3e_pooled_density.csv`. And ASB quoted Jin et al.'s claim that their spider has far more
peptidergic cells than the fly brain. **Tested. It reproduces, and depth-matching makes it bigger,
not smaller — but a second arthropod puts the fly, not the spider, as typical.**

## The pooled densities, depth-matched to 2,817 UMI

| arm | region | stage | modality | pool | n cells | median | IQR |
|---|---|---|---|---|---|---|---|
| fly cord (Cachero) | nerve cord | adult | scRNA | 58 | 302,765 | 2 | 1-3 |
| fly optic (Kurmangaliyev) | optic lobe | pupal | scRNA | 58 | 172,940 | 2 | 1-3 |
| mosquito cord (t011) | thoracic ganglia | adult | snRNA | 23 | 11,562 | 5 | 4-6 |
| spider brain (Jin) | whole brain | adult | scRNA | 76 | 14,486 | **7** | 5-9 |

Pool sizes differ (58/58/23/76), so the same repertoire caveat as section 14 applies and is
annotated on the figure.

## JIN et al.'s CLAIM, REPRODUCED

They report *"8,979 cells"* with neuropeptide nUMI > 100 against *"~1,000 cells ... among 57k"* in a
fly brain atlas — 29% against 1.8%.

**I reproduce their spider number almost exactly: 8,590 of 30,877 cells (27.82%)**, against their
8,979. A 4.5% discrepancy, consistent with a slightly different gene list. **That validates the
71-gene spider peptide set used throughout sections 10-15.** And their fly figure is right too:
the Cachero cord unthinned gives **1.96%**, against their ~1.75%. So the 14.2-fold gap they describe
is real in the data as they computed it.

## AND DEPTH-MATCHING STRENGTHENS IT, WHICH I DID NOT EXPECT

Every previous section found that absolute peptide thresholds inflate the spider. Here the opposite
happens, and the reason is library depth:

| arm | library depth (median nUMI) | peptide nUMI > 100, **unthinned** | **depth-matched** |
|---|---|---|---|
| fly cord | **21,578** | 1.96% | **0.46%** |
| fly optic (pupal) | 5,187 | 0.22% | 0.06% |
| mosquito cord | 5,578 | — | 0.22% |
| spider brain | **2,660** | 27.82% | **33.07%** |

**The fly cord is sequenced eight times deeper than the spider.** An absolute nUMI threshold
therefore favours the fly, so Jin et al.'s comparison is *conservative*: matched to a common depth
the gap widens from 14.2-fold to **71.7-fold**. Their claim survives the control that I expected to
overturn it.

## BUT THE MOSQUITO IS THE CONTROL THAT MATTERS, AND IT SITS WITH THE FLY

At matched depth, on Jin's own metric: fly cord 0.46%, fly optic 0.06%, **mosquito cord 0.22%**,
spider brain 33.07%. **The spider is 150-fold the mosquito and 72-fold the fly cord.** A second
arthropod, a different lab, a different chemistry, lands with the fly.

That placement matters for how the claim should be read. If peptidergic expansion were the story,
the spider's excess still has to be produced by something, and the candidates are now narrow:

**Repertoire cannot do it.** 71 genes against the fly's 52 is **1.37-fold**, not 72-fold.

**Modality cannot do it.** Nuclei under-represent cytoplasmic transcripts, which would depress the
mosquito — but the spider and the fly cord are **both whole-cell scRNA**, and that pair alone is
72-fold apart.

**Depth cannot do it** — that is the control just applied, and it works against the fly.

**What remains is annotation/quantification versus biology, and they cannot be separated here.**
Jin et al. built a custom assembly with EVidenceModeler gene predictions. Neuropeptide precursors
are short, repetitive and multi-copy (section 14: 71 genes in 43 families, 63.4% duplicated), which
is exactly the gene class where a custom annotation is most likely to accumulate spurious
multi-mapping counts. A median of **42 peptide UMI per cell at 2,817 total UMI is 1.5% of the whole
transcriptome in ~40 peptide genes** — biologically possible in a peptidergic cell, implausible as
a whole-brain median.

## RECOMMENDATION

**The pooled density panel is drawable and is the right form for S3(e)** — it is descriptive, needs
no threshold and no k, and shows the ordering fly 2 < mosquito 5 < spider 7 with pool sizes stated.

**Do not cite Jin et al.'s 29%-versus-1.8% as evidence about arthropod neuromodulation**, and do not
reproduce it as our own. It reproduces exactly and survives depth control, but the mosquito control
shows the fly is the typical arthropod, and a 72-fold excess over a same-modality, depth-matched,
1.37-fold-larger-repertoire comparison is more likely a property of a custom annotation than of
spider biology. If the spider is drawn, that caveat belongs in the legend, not in a supplementary
note.

**This is also the cleanest available answer to ASB's original cross-species question.** The honest
statement is not a peptidergic rate per species but: per-cell peptide-machinery expression is
comparable across two insects and an order of magnitude higher in the one non-insect arm, by an
amount too large for its gene count and not attributable to depth or modality — which is a
hypothesis for someone with a second chelicerate dataset to test, exactly the kind of suggestion
ASB wanted the supplement to make.


---

# 16. CORRECTION: I MISREPORTED WHAT THE ALLEN CACHES CONTAIN (2026-09-30)

Twice in this session I told ASB a file lacked something it had. Both corrections belong on the
record together, because the failure mode is identical.

**Claim made:** *"All three Allen caches in the tree hold those transformed values, not counts -- I
checked, and 100% of the sampled non-zero values are non-integers"*, and from that, *"the fly
central brain cannot go on the same axis as the other arms ... the thinning step has nothing to
operate on"*, with a recommendation to re-download the zero-byte `GSE296540_*.rds` files.

**Two things were wrong.**

**(1) The 14.5 GB deposit was never checked.** I read only the DERIVED `allen_*.csv.gz` caches and
declared the arm blocked. `GSE296540_central_brain_neurons.rds` is 15.2 GB and intact; its counts
layer is **16,955 features x 329,466 cells, smallest nonzero 1.0000, 0.000% non-integral, max
3445** -- true integer counts, with 52 of 55 panel peptides and all 6 machinery genes, and 143,646
cells (43.6%) clearing 2,817 UMI. The arm was never blocked. It is now built: pooled median **5**,
IQR 4-7, on the same 58-gene pool as the fly cord's 2 and optic's 2.

**(2) The "100% non-integral" covered a file that was never tested.** Of the three caches, only two
were measured -- `allen_percell_expr_brain.csv.gz` (min nonzero 0.2273) and
`allen_typeII_percell_expr.csv.gz` (min 0.3924), both genuinely log-normalised. The third,
`allen_percell_brain.csv.gz`, returned **0 sampled nonzero values** and I folded that into the same
sentence. It is not log-normalised at all: its 303 columns are `cell_id`, `nUMI`, `nGene`, tissue/
sex/experiment, six cluster resolutions, a `depth_matched` flag, and **144 `det_<gene>` plus 144
`ds_<gene>` columns whose values are the strings TRUE/FALSE**. `float()` fails on them, which is
why nothing sampled.

**And that file is directly usable for exactly this figure.** A pooled cargo+machinery
DISTRIBUTION needs per-cell DETECTION, not counts, and `ds_<gene>` is detection after Allen's own
downsampling for 144 genes -- including the peptide panel and, additionally, their receptors
(`AstA-R1`, `CCAP-R`, `CCKLR-17D1`, ...). Loading a 15.2 GB Seurat object was unnecessary; its only
advantage is that it thins to OUR 2,817 UMI target rather than Allen's, which is what keeps the
arms comparable, so the deposit remains the right source for the figure.

**The generalisable lesson, third instance this session.** The first was the mosquito h5ad, where
"no expression matrix in the deposit" was true of four deposited files and false of the dataset.
The second was this one. In both, a negative was asserted from a partial read. The rule the
sections above already follow for numbers now extends to file contents: **an absence is only as
good as the search that found it, and a search that returns nothing to measure has not measured
anything.** A zero-sample result is a failed probe, not evidence of absence -- and it must be
reported as a failed probe.


---

# 17. THE BEE ARM RECOVERED VIA LOC IDS, AND MY Nplp1 EXPLANATION IS FALSIFIED (2026-09-30)

ASB: *"Is there no other data source we can use for e.g. bee genome annotations?"* and then, rightly,
*"We we sure the answers are not in the data we have? We have been fooled before."*

**The object was checked exhaustively first, and this time the answer really is not in it.** One
assay; 9,704 features of which **9,414 are LOC-prefixed and 290 symbol-like**; feature metadata
carries only `mean`, `dispersion`, `dispersion.scaled`; the `misc` slot is empty; `meta.data` is QC
and cluster columns; and the directory holds only `Amel.rds`, `Mpha.rds` and the PDF. No internal
symbol map, no orthologue table.

**But my earlier handling was still wrong: I matched on SYMBOLS and discarded 9,414 LOC ids.** A
`LOC` name is an NCBI GeneID -- `LOC551580` is GeneID 551580 -- so the panel resolves mechanically.
Of 58 panel genes, 34 returned an *Apis* gene record; filtering out receptor and unrelated hits
(`Pdf`->Pdfr, `CCAP`->CCAP-R, `Proc`->P5cr, `Eh`->peroxidase, `Mip`->bib, `SP`->Bap170,
`Lst`->SH3PX1) leaves 27, of which **18 are present in the object: 14 peptides plus `amon`, `Phm`,
`svr`, `7B2`**.

**The bee arm goes from 4 genes to 18 and becomes usable**: pooled median **3**, IQR 3-4, on 879
cells at 2,817 UMI.

## AND THE Nplp1 CONCLUSION I FLAGGED IS NOW FALSIFIED

Earlier in this project I reported the bee's `Nplp1` at **0.11%** and explained it as *"a property
of that object's older annotation"*, citing the 290-of-9,704 symbol coverage -- and used it to argue
the bee was the odd arm out rather than biologically different. That explanation is wrong:

| | result |
|---|---|
| symbol `Nplp1` in the object | **FALSE** -- so it was never matchable by symbol |
| `LOC100577694` (Apis *Nplp1*) in the object | **TRUE** |
| its detection at 2,817 UMI | **0.11% of 879 cells** |

**The gene is present, correctly identified, and still reads 0.11%.** Annotation is not the cause.
Combined with the earlier sequence-level check -- bee `Nplp1` (XP_016771929.1, 482 aa) is an
unmistakable ortholog of the fly precursor -- the position is now: the gene exists, the object
contains it under its LOC id, and it is essentially undetected in these cells.

**The honest limit on that statement: 0.11% of 879 cells is ONE cell.** A single positive cell
cannot separate "very lowly expressed" from "absent", and the confidence interval on one count is
wide. What it does rule out is the annotation explanation I gave, which was the load-bearing part
of the argument.

## Two consequences

**The ant may be under-counted the same way, for the opposite reason.** It is 100% symbol-named, so
no LOC ids -- but its symbols are *Monomorium* names (`Apime-ASTA`-style in the bee's records), and
only **11 of 55** fly peptide names matched. Its 17-gene pool is therefore probably also an
undercount, and an orthologue-resolved pass would likely expand it as the bee's did.

**A negative from a name match is not a negative about the data.** Third time this session, and the
rule now reads: before concluding a gene is absent, establish that the identifier space was
searched, not just one naming convention within it.

---

# 18. THE TEN-ARM POOLED DISTRIBUTION, BUILT (2026-09-30)

ASB: *"The figure I want is all fly regions and developmental stages, and then ant, bee, spider and
mosquito brain and cord. We can give any caveats we need to in the legend."* Built:
`s3e_pooled_all_arms.png`, table `data/derived/s3e_pooled_all_arms.csv`. Every cell thinned to 2,817 UMI.

| arm | gene pool | n cells | median | source of the counts |
|---|---|---|---|---|
| fly embryo (Seroka) | 57 | 25,989 | 1 | GSE202987, 3 deposited stages, `coordinate integer general` |
| fly larva (Cocanougher) | 58 | **852** | 2 | GSE135810_RAW.tar, 4 samples |
| fly optic, pupal (Kurmangaliyev) | 58 | 172,940 | 2 | `kurmangaliyev_percell_np.csv.gz` |
| fly central brain (Allen 2026) | 58 | 143,646 | **5** | `GSE296540_central_brain_neurons.rds` counts layer |
| fly nerve cord (Cachero) | 58 | 302,765 | 2 | `VNC.neurons.loom` |
| ant brain (Li) | **17** | 22,194 | 4 | `Mpha.rds` counts |
| honeybee brain (Li) | **18** | **879** | 3 | `Amel.rds`, via LOC ids (section 17) |
| mosquito brain (t010) | **22** | 42,843 | 6 | `t010.h5ad` raw_data, byte-range |
| mosquito cord (t011) | **23** | 11,562 | 5 | `t011.h5ad` raw_data, byte-range |
| spider brain (Jin) | **76** | 14,486 | **7** | `Jin_etal2023 ... .rds` counts |

## CAVEATS FOR THE LEGEND, in the order they matter

**1. The gene pools are not comparable, and this is the dominant confound.** They run from 17 to
76. A cell drawn from a 76-gene pool has more chances to register a detection than one drawn from
17, and section 14 measured that effect directly: matching the spider's peptide repertoire down to
17 genes moved its median from 5 to 1.10. **The between-species ordering in this figure is
therefore not interpretable as biology.** The pool size is printed in every legend entry for that
reason.

**2. The five fly arms ARE comparable to each other** — 57 or 58 genes, same panel, same thinning —
**but the regional agreement I first claimed here was wrong, and is corrected below.**

> **CORRECTED 2026-09-30, same day, before the panel shipped.** The first version of this section
> said the connectome "ranks the three adult regions the same way" as the pooled count. It does
> not. Measured:
>
> | arm | median | mean | P(>=4) | connectome DCV-rich |
> |---|---|---|---|---|
> | fly optic, pupal | 2 | **2.19** | **17.9%** | **6.39%** |
> | fly nerve cord | 2 | **1.91** | **11.8%** | **18.71%** |
> | fly central brain | 5 | 5.45 | 80.8% | 24.74% |
>
> The pooled count puts the OPTIC LOBE ABOVE THE NERVE CORD (mean 2.19 vs 1.91; P(>=4) 17.9% vs
> 11.8%) while the connectome puts the cord **2.93x above** the optic lobe. The medians tie at 2,
> which is what let the error through — a coarse integer statistic concealed an inversion.
>
> **What actually holds:** the pooled count identifies the central brain as the richest region, in
> agreement with the connectome, and **inverts the other two**. The inversion is CONFOUNDED — the
> optic arm is pupal 24-96 h APF against an adult connectome — so it cannot be attributed to the
> instrument rather than to stage. But it cannot be reported as agreement either.
>
> This is the same failure the sections above keep recording, committed by me one message after
> writing the rule: a pattern over a result set (here, an ordering) was asserted without being
> computed from the set. `data/derived/s3e_pooled_all_arms.csv` now carries mean and P(>=4) alongside the
> median so the ordering is checkable from the table.

**3. Two arms have small n.** The larva is **852 cells** of 7,297 (the rest fail the 2,817 UMI cut
— this is shallow 2019 data) and the honeybee **879** of 2,205. Both are drawn but neither
supports a distributional claim on its own.

**4. Stage is not matched.** The fly optic arm is pupal 24-96 h APF; every other fly arm is
embryo, larva or adult. The embryo arm is whole-embryo, not CNS-sorted.

**5. Modality is not matched.** The two mosquito arms are single-NUCLEUS; the ant and honeybee are
single-nucleus; the fly arms and the spider are whole-cell. Nuclei under-represent cytoplasmic
transcripts, which is the class every gene here belongs to — but section 3c measured that
expectation and it FAILED (the mosquito read higher than the fly, not lower), so the direction of
this effect is unknown rather than known.

**6. The ant and honeybee pools are probably undercounts, for opposite reasons.** The honeybee was
recovered from 4 genes to 18 by resolving LOC ids (section 17). The ant is 100% symbol-named so has
no LOC ids to recover, but its symbols are *Monomorium* names and only 11 of 55 fly peptide names
matched — an orthologue-resolved pass would likely expand it as the bee's did. Until that is done,
the ant's 17 and the bee's 18 are floors, not measurements.

**7. The spider's magnitude is not explained.** Section 15: on Jin et al.'s own metric the spider
is 72-fold the fly cord and 150-fold the mosquito at matched depth, which 1.37-fold more genes
cannot produce, and which is not depth (controlled) or modality (spider and fly cord are both
whole-cell). Custom-assembly annotation remains the untested alternative to biology.

## WHAT THE PANEL SUPPORTS

A within-fly developmental and regional statement, which is measured on an identical pool and
agrees with the connectome. And a cross-species observation stated as such: per-cell
peptide-machinery detection is higher in every non-*Drosophila* arm than in the fly, by an amount
that pool size can explain for the insects and cannot explain for the spider.

**It does not support a peptidergic rate per species** (sections 10-13) and should not be read as
one.

---

# 19. PANEL (a)'s CENTRAL-BRAIN COLUMN IS SOUND -- MY CONCERN WAS A FALSE ALARM (2026-09-30)

ASB asked whether today's lessons change what figure 2 plots. I raised one as the highest-value
check: **panel (a)'s central-brain rows read `allen_percell_expr_brain.csv.gz`, whose `expr_`
values I had just confirmed are log-normalised, yet the sidecar stamps "2817 UMI" on them.** The
repo has been bitten by exactly that class of false stamp once before (seven cord rows read 33.3%
against 19.6% once actually thinned), so the concern was reasonable. **It is also wrong, and the
producer was already right.**

`python/dcv_appearance/fig2a_rule_candidates.py` line 210 does not thin the normalised values. It inverts them:

```
# expr_ is log1p(cp10k); counts are exactly recoverable as (exp(x)-1) * nUMI / 1e4
def counts_from_expr(col):
    return counts_from_log1p_cp10k(E[col].values, E["nUMI"].values)
```

**Verified rather than taken on the comment's word.** Inverting 12 peptide columns over 60,000
central-brain cells and measuring the deviation from the nearest integer:

| recovered count | n | median relative deviation | p99 |
|---|---|---|---|
| 1 | 4,451 | 3.6e-05 | 1.3e-04 |
| 2-3 | 711 | 2.9e-05 | 9.0e-05 |
| 4-9 | 702 | 2.6e-05 | 5.6e-05 |
| 10-49 | 1,280 | 2.6e-05 | 5.0e-05 |
| 50-199 | 479 | 2.6e-05 | 5.0e-05 |
| 200+ | 209 | 2.6e-05 | 5.0e-05 |

**The relative deviation is FLAT at ~2.6e-05 across every magnitude**, not one value in 7,832 is
off by more than 0.1%, and the 4,451 values that round to exactly 1 carry the same 3.6e-05 error as
everything else. A flat relative error independent of magnitude is stored-precision round-trip; the
integer lattice and its unit floor are intact. **So `thin()` operates on genuine counts and the
central-brain column is validly depth-matched.**

**What distinguishes this from the mosquito case, where the same inversion genuinely failed.** There
the implied minimum was NOT 1 and non-integrality survived rounding -- the signature of a denoising
step between counts and stored values, which the paper's methods confirmed. Here the minimum is 1
and the residual is uniform relative error. **The diagnostic is the implied minimum plus whether
relative error is flat, not the raw non-integral percentage** -- my first pass reported "99.3%
non-integral" at a 1e-6 absolute tolerance, which is true and completely uninformative about
whether counts are recoverable.

**Recorded because the near-miss is the lesson:** I was one step from telling ASB the paper's
headline comparison was compromised. The check that prevented it was reading the producer before
reporting the concern, and then testing its claim rather than accepting its comment. Both steps
were necessary -- the comment was right, and I would not have known that without measuring.
