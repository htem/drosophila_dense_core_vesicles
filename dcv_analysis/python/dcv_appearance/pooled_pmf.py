"""Per-cell count of detected neuropeptide-precursor + processing-machinery genes ("pooled detections"), at a common
depth of 2,817 UMI, as a probability mass function per atlas arm (figure S4 panel s3f_pooled_pmf).

Writes:  data/derived/single_cell/pooled_pmf.csv (10 arms x k = 0..20 = 210 rows; columns arm, group, pool_genes, n_cells, k,
         pmf, median, mean, depth_umi). Reader: R/figures/panels_pooled_pmf.R.
STATUS 2026-11-19: PARTIAL, COMPARE-ONLY. The committed file was assembled in one claude-science session (frame
3679e900, idx 7506-7669, 2026-09-30) from kernel arrays and per-arm tables, several drawn from numpy Generators that
earlier cells had already advanced. This script replays what can be replayed and compares each arm with the
committed rows; it writes only with --write, and then carries over the committed rows of every arm it could not
rebuild (named in the output).

Arms and how each is handled here:
  fly nerve cord (Cachero)    REBUILT FROM PUBLIC INPUT: Zenodo 19051788 VNC.neurons.loom in --cord-raw-dir (default
                              cachero_root, else <singlecell_root>/cachero_2026_et_al), panel = data/reference/np_gene_panel.csv
                              gene + alt present in the loom (sorted) + amon, Phm, svr, 7B2, Pal1, Pal2 (idx 7506);
                              rng = default_rng(55): first draw = the peptide rows (idx 7514), second = all rows (idx 7520).
  mosquito brain (t010)       REBUILT FROM PUBLIC INPUT (2026-11-19): UCSC Cell Browser mosquito/t010/t010.h5ad (Goldman et
                              al. 2025, brain; MOSQ_URL, 30,698,193,370 bytes, Last-Modified 2025-09-30), via --mosquito-h5ad
                              (default <singlecell_root>/Goldman_etal_2025_aedes_scRNA/t010.h5ad; pass the URL to stream it:
                              only the layers/raw_data rows are read, by byte range, ~6-13 min, nothing large stored;
                              --mosquito-cache keeps the 14 MB extract). raw_data = integer counts (X and the browser's
                              matrix.mtx.gz are normalised); sha256 of its 7,546,811,328 bytes:
                              09c8eac428332689f6b24e12db880cb48790f220723f6e9a73b3711eec7a80a6. Logic: session cells 2621 (extract) + 2623 (draw),
                              frame 3679e900, 2026-09-30. Cells: every cell (no neuron or feeding filter) with obs
                              total_counts >= 2,817 -> 42,843 of 68,898, obs order. Depth = obs total_counts (it differs
                              from the raw_data row sum by <= 7 UMI in 3,336 cells; the session used total_counts). Pool:
                              MOSQ_POOL, the session's 26 AAEL ids from NCBI Gene searches, fixed here = 16 peptide labels
                              + amon, Pal2, Pal1, 7B2, svr, Phm = 22 (a label with two ids counts once). SEED: ONE
                              Generator, default_rng(91), one binomial draw over ALL 68,898 cells per id in MOSQ_POOL order,
                              then the cells at depth are kept. Laptop run 2026-11-19: the extract equals
                              handoff/t010_pool_cols.npy, the vector equals the handoff/ replay element for element, n_cells
                              42,843 and median 6 match, pmf TV 2.0e-16 against the committed one; tolerance (always
                              computed) = 95th pct of pairwise TV between 20 fresh seeds (1000-1019) = 0.0108. Without the
                              h5ad the arm falls back to the handoff/ replay (assembly only), else carried over.
  fly embryo (Seroka)         REBUILT FROM PUBLIC INPUT (2026-11-19): GEO GSE202987, the three per-stage aggregated 10X
                              matrices GSM6145582_stg12 / GSM6145584_stg14 / GSM6145586_stg16 _aggregated_{features.tsv,
                              matrix.mtx}.gz in --embryo-raw-dir (default <singlecell_root>/GSE202987_seroka_2022_et_al).
                              Cells: every barcode of each stage (no cell-class filter) with nUMI = matrix column sum
                              >= 2,817 (10,830 + 10,142 + 5,017 = 25,989), concatenated stg12, stg14, stg16. Pool: every
                              feature whose symbol (column 2) is a data/reference/np_gene_panel.csv `gene` or `alt`, or one of
                              amon, Phm, svr, 7B2, Pal1, Pal2, in feature order: 51 panel symbols + 6 machinery = 57
                              (Ccap, Gpa2, burs, hug absent). A gene counts once if >= 1 UMI survives binomial thinning
                              to 2,817 UMI. SEED: default_rng(77), a FRESH Generator per stage, each drawing once (genes
                              x cells), as the session did (execution_log cell 2611, 2026-09-30, which wrote
                              handoff/pool_embryo.npy). Laptop run 2026-11-19: n_cells 25,989 matches, the vector equals
                              handoff/pool_embryo.npy element for element, and the pmf is the committed one (TV ~1e-16);
                              tolerance (always computed) = 95th percentile of the pairwise total-variation distance
                              between 20 fresh seeds (1000-1019, same per-stage structure).
  fly larva (Cocanougher)     REBUILT FROM PUBLIC INPUT (2026-11-19): GEO GSE135810 GSE135810_RAW.tar (273,152,000 bytes,
                              md5 21d64295e8a9110f1ecc1d7fe3c6245c), read in place, or its members extracted, in
                              --larva-raw-dir (default <singlecell_root>/GSE135810_cocanougher_2020_et_al). Samples: the four
                              the session read, GSM4030593/4/5/6 = sample_1, 2, 4, 6, in that order (the tar holds 34; the
                              other 30 were never used). Cells: every barcode (no cell-class filter) with nUMI = matrix column
                              sum >= 2,817 (84 + 206 + 167 + 395 = 852), concatenated. Pool and thinning as the embryo arm:
                              every feature whose symbol (genes.tsv column 2) is a panel `gene` or `alt` or a machinery gene,
                              in feature order: 52 + 6 = 58 (Ccap, burs, hug absent). SEED: default_rng(77), a FRESH
                              Generator per sample, one draw each (execution_log cell 2611, 2026-09-30, which wrote
                              handoff/pool_larva.npy). Laptop run 2026-11-19: n_cells 852 matches, the vector equals
                              handoff/pool_larva.npy element for element, pmf TV 3.4e-16 against the committed one, median 2;
                              tolerance (always computed) = 95th pct of pairwise TV between 20 fresh seeds (1000-1019) =
                              0.058 (wide: only 852 cells).
  fly central brain (Allen 26) REBUILT FROM THE AUTHORS' OBJECT (2026-11-19): Seurat object
                              GSE296540_central_brain_neurons.rds (15.2 GB, md5 87aa1759b8a9342c7ec0495fc82a8a82 as in the
                              MD5.txt the authors shipped with it) in --allen-raw-dir (default dcv_path allen_root). NOT A
                              PUBLIC FILE (checked 2026-11-19): GEO GSE296540's supplementary listing (filelist.txt) holds
                              only GSE296540_RAW.tar, four per-sample 10x matrices; the processed objects are not on GEO
                              (python/fetch/fetch_single_cell_atlases.py says the same), so a public checkout carries this arm
                              over. R reads it (Rscript +
                              SeuratObject; ALLEN_R below mirrors session cells 2610 + 2613, 2026-09-30, which wrote
                              review/pool_pmf_allen_cb.csv). Cells: every cell of the object (it is neurons only; no
                              further filter) with nUMI = column sum of the counts layer >= 2,817 -> 143,646 of 329,466,
                              object order. Pool: intersect(unique(c(panel gene, non-empty alt)), rownames) in panel
                              order (52) + amon, Phm, svr, 7B2, Pal1, Pal2 (6) = 58. A gene counts once if >= 1 UMI
                              survives binomial thinning to 2,817 UMI. SEED: R set.seed(66), ONE rbinom over the dense
                              genes x cells matrix (the arm's vector uses R's RNG, as the session did). Laptop run
                              2026-11-19: n_cells 143,646 matches, the pmf is the committed one (max |diff| 2.2e-16,
                              TV 4.7e-16), median 5 and mean 5.45 match; tolerance (always computed, numpy
                              default_rng(1000..1019) on the same counts) = 95th pct of pairwise TV = 0.0064. Without the
                              raw object the arm falls back to a710af922:review/pool_pmf_allen_cb.csv (assembly only).
  ant brain (Li)              REBUILT FROM PUBLIC INPUT (2026-11-19): Li et al. 2022 figshare 16616353, Mpha.rds (file
                              33881081, 6,643,297,643 bytes, md5 a1f14945a19c66e752deb0cdef4d829f as in the deposit's
                              MD5.txt) in --ant-raw-dir (default <singlecell_root>/Ant_bee_single_cell_RNA). R reads it
                              with the same R step as the central brain (ALLEN_R, prefix "ant"), which is session cell
                              2612 (2026-09-30, wrote review/pool_pmf_mpha.csv) line for line. Cells: every cell of the
                              object (no cell-class filter) with nUMI = column sum of the RNA counts layer >= 2,817 ->
                              22,194 of 206,367, object order. Pool: intersect(unique(c(panel gene, non-empty alt)),
                              rownames) in panel order = 11 (AstA, Burs, Dh31, Dh44, Dsk, Eh, ITP, Nplp1, Pburs, spab, Tk)
                              + amon, Phm, svr, 7B2, Pal1, Pal2 = 17. SEED: R set.seed(88), ONE rbinom over the dense
                              genes x cells matrix. Laptop run 2026-11-19: n_cells 22,194 and median 4 match, the pmf is
                              the committed one (max |diff| 3.9e-16, TV 7.6e-16); tolerance (always computed, numpy
                              default_rng(1000..1019) on the same counts) = 95th pct of pairwise TV = 0.0100. The public
                              Mpha.umi.geneMatrix.gz in the same deposit does NOT reproduce the arm: it has 15,666 genes
                              (the object 12,728) and a different cell order, so 22,226 cells reach 2,817 UMI. Without
                              the object the arm falls back to a710af922:review/pool_pmf_mpha.csv (assembly only).
  honeybee brain (Li)         REBUILT FROM PUBLIC INPUT (2026-11-19): Li et al. 2022 figshare 16616353, Amel.rds (file
                              34314752, 180,800,944 bytes, md5 524c8ff456ce48fb89bfb6686ea8024c as in the deposit's
                              computed_md5) in --bee-raw-dir (default: --ant-raw-dir, the same deposit). R reads it with
                              the ALLEN_R step (prefix "bee") given an explicit pool, which is session cell 2620
                              (2026-09-30, wrote review/pool_pmf_bee_loc.csv). The object names its rows by NCBI LOC id,
                              so the pool is BEE_PEPTIDE_LOC + BEE_MACHINERY_LOC below: the session's picks from an NCBI
                              Gene search per panel gene (cell 2619), fixed here; rows present in the object = 14
                              peptides + 4 machinery (amon, Phm, svr, 7B2) = 18. Three picks are not the peptide (see
                              BEE_PEPTIDE_LOC). Cells: every cell (no cell-class filter) with nUMI = column sum of the RNA
                              counts layer >= 2,817 -> 879 of 2,205, object order. SEED: R set.seed(88), ONE rbinom over
                              the dense genes x cells matrix. Laptop run 2026-11-19: n_cells 879 and median 3 match, the
                              pmf is the committed one (max |diff| 4.2e-16, TV 7.2e-16); tolerance (always computed, numpy
                              default_rng(1000..1019) on the same counts) = 95th pct of pairwise TV = 0.062 (wide: only
                              879 cells). Without the object the arm falls back to a710af922:review/pool_pmf_bee_loc.csv
                              (assembly only).
  spider brain (Jin)          REBUILT FROM THE AUTHORS' OBJECT (2026-11-19): Jin et al. 2023 Seurat object
                              Jin_etal2023_Spider_scRNA_Seurat.harmony.rds.gz (689,533,174 bytes, md5
                              9b5f5664d9152019a958a966afe2c3ef; gzip inside gzip) in --spider-raw-dir (default
                              <singlecell_root>/GSE241696_Jin_et_al_2023). NOT A PUBLIC FILE: GEO GSE241696 holds only
                              per-sample 10x matrices and figshare 22303228 only the annotation and the QC script, so a
                              public checkout without the object carries this arm over. R reads it with the ALLEN_R step
                              (prefix "spider", explicit pool), which is session cells 2417 (extract) + 2598 (draw, wrote
                              review/pool_pmf_spider.csv), frame 3679e900, 2026-09-30. Cells: every cell (no cell-class
                              filter) with nUMI = column sum of the RNA counts layer >= 2,817 -> 14,486 of 30,877, object
                              order. Pool: SPIDER_PEPTIDE_IDS (71 curated neuropeptide genes of the authors' public
                              annotation, figshare 22303228 file 42310044, in sheet order) + SPIDER_MACHINERY_IDS (fly RBHS
                              of amon, Pal1, 7B2, svr, Phm; Pal2 has none) = 76; --spider-xlsx re-derives both from the
                              xlsx and checks. SEED: R set.seed(99), ONE rbinom over the dense genes x cells matrix.
                              Laptop run 2026-11-19: n_cells 14,486 and median 7 match, the pmf is the committed one (max |diff| 2.2e-16,
                              TV 6.0e-16); tolerance (always computed, numpy default_rng(1000..1019) on the same counts) =
                              95th pct of pairwise TV = 0.0204 (median 0.015). Without the object the arm falls back to
                              a710af922:review/pool_pmf_spider.csv (assembly only).
  fly optic, pupal (Kurm.)    REBUILT FROM PUBLIC INPUT (2026-11-19): GEO GSE156455 GSE156455_{features,matrix}_main
                              (.tsv.gz / .mtx.gz) in --optic-raw-dir (default <singlecell_root>/GSE156455_kurmangaliyev_
                              2020_et_al). Cells: ALL 193,727 cells of the _main matrix (every class: N, G, C, R; the
                              session did not restrict to neurons) with nUMI = column sum of the matrix >= 2,817 ->
                              172,940. Pool: the 52 `gene` symbols of data/reference/np_gene_panel.csv (python-sorted, exact
                              symbol, aliases Burs/burs CCAP/Ccap Hug/hug) + amon, Phm, svr, 7B2, Pal1, Pal2 = 58.
                              SEED: ONE Generator, default_rng(31), replaying the session chain (execution_log cells
                              2571, 2572, 2599, 2026-09-30): draw 1 = the 52 peptide columns (cells x 52), draw 2 = the
                              six machinery columns one at a time in the order above, draw 3 = all 58 columns (cells x
                              58), which gives the pooled count. Laptop run 2026-11-19: n_cells 172,940 matches and the
                              pmf is the committed one to 1e-16 (TV 2.8e-16); tolerance (always computed) = 95th
                              percentile of the pairwise total-variation distance between 20 fresh seeds (1000-1019).
  mosquito cord (t011)        REBUILT FROM PUBLIC INPUT (2026-11-19): UCSC Cell Browser mosquito/t011/t011.h5ad (Goldman et
                              al. 2025, thoracic ganglia; T011_URL, 3,985,508,384 bytes, Last-Modified 2025-03-01), via
                              --mosquito-cord-h5ad (default <singlecell_root>/Goldman_etal_2025_aedes_scRNA/t011.h5ad; pass
                              the URL to stream it: only the layers/raw_data rows are read, by byte range, ~2 min, nothing
                              large stored; --mosquito-cord-cache keeps the 3 MB extract). raw_data = uint32 counts, 17,610
                              x 13,352; sha256 of its 940,514,880 bytes:
                              821e68f1bdaf4ce708105042afc76833e0753360aa67912b95988c80c33670a5. Logic: session cells 2555
                              (extract), 2559, 2572, 2597, 2599 (draws), frame 3679e900, 2026-09-30, from the claude-science
                              execution_log. Cells: NEURONS only (obs annotation starts with "Neuron") with obs total_counts
                              >= 2,817 -> 11,562 of 17,610 (13,691 cells of every class reach depth), obs order. Depth = obs
                              total_counts (it differs from the raw_data row sum in 4,801 cells, by <= 256 UMI; the
                              session used total_counts). Pool: T011_PEP (17 peptide labels; a shared id is NOT merged
                              here, so pep_Burs / pep_Pburs and pep_Gpb5 / pep_Gpa2 each count separately) + T011_MACH (6) = 23. SEED: ONE
                              Generator, default_rng(23), five draw rounds over ALL cells (see mosquito_cord_from_counts):
                              the peptide labels (kept), machinery and futsch/VGlut and per-id peptide UMI (discarded, they
                              only advance the Generator), machinery again (kept). Laptop run 2026-11-19: the streamed extract
                              equals handoff/t011_cols.npy (and obs total_counts and annotation equal handoff/t011_obs.json),
                              n_cells 11,562 and median 5 match, the pmf is the committed one (max |diff| 9.7e-17, TV
                              3.2e-16); tolerance (always computed) = 95th pct of pairwise TV between 20 fresh seeds
                              (1000-1019, same five-round chain) = 0.0202 (median 0.0134, mean 0.0137).
                              Without the h5ad the arm falls back to the handoff/ replay (assembly only), else carried over.
The `mean` column was typed by hand for three arms in the session (optic 2.19, cord 1.91, central brain 5.45) and is
empty for the rest; here it is the mean of the per-cell vector where one exists, else the committed value.
IN A PUBLIC CHECKOUT 8 of 10 arms can be rebuilt from public raw inputs: cord, optic, embryo, larva, ant, bee (files in
data/sources/single_cell_sources.csv: `python3 python/fetch/fetch_single_cell_atlases.py --execute` puts them where the defaults
look) and mosquito brain and cord (streamed from UCSC by default when no local h5ad exists; --no-stream turns that off).
The central-brain and spider arms need the authors' Seurat objects, which are not public; without them (handoff/ is
gitignored and a release repo has no history at a710af922) they fall through to "committed rows carried over".
CHECKS: an arm passes when n_cells and the number of genes it actually pooled equal the committed values AND its pmf is
an exact replay (max |diff| < 1e-12, same median). When the replay is not exact (another numpy or R RNG stream), a TV
inside the seed-noise tolerance passes it, flagged NOT EXACT; the tolerance alone cannot see a dropped rarely detected
gene (embryo: a gene detected in 0.8% of cells moves TV by 0.0015 against a tolerance of 0.0092), so the pool count is
checked separately. pool_genes in the output is the counted pool. EXIT STATUS: 1 if any arm differs; 2 if any arm was
not rebuilt from a public raw input (assembly-only, authors' object, or carried over) unless --allow-partial; else 0.
This script is not run by build_paper.sh (it needs ~25 GB of atlases, ~13 GB RAM and two HTTP streams); the build reads
the committed CSV.
THE ARMS DO NOT SHARE ONE RULE (each replays what the session drew; changing any rule moves the committed pmf and is
ASB's call, not this script's): cells are every class at depth in every arm except mosquito cord (neurons only); larva
reads 4 of the 34 GSE135810 samples; optic pools panel `gene` only, cord/embryo/larva pool `gene` + `alt`; t010 and the
Seurat arms merge a shared id, t011 counts Burs/Pburs and Gpb5/Gpa2 twice (23 labels, 21 ids); three bee pool rows are
NCBI mis-hits (see BEE_PEPTIDE_LOC).
Run:     python3 python/dcv_appearance/pooled_pmf.py [--handoff DIR] [--cord-raw-dir DIR] [--optic-raw-dir DIR] [--embryo-raw-dir DIR]
                                          [--larva-raw-dir DIR] [--allen-raw-dir DIR] [--allen-cache DIR]
                                          [--ant-raw-dir DIR] [--ant-cache DIR] [--bee-raw-dir DIR] [--bee-cache DIR]
                                          [--mosquito-h5ad FILE|URL] [--mosquito-cache DIR]
                                          [--mosquito-cord-h5ad FILE|URL] [--mosquito-cord-cache DIR]
                                          [--spider-raw-dir DIR] [--spider-cache DIR] [--spider-xlsx FILE] [--no-stream]
                                          [--allow-partial] [--write]
         (the optic arm streams the 1 GB mtx once, ~2-5 min; the embryo arm reads 3 x ~100 MB mtx, < 1 min, ~2.5 GB RAM;
         the central-brain R step loads the 15.2 GB object, ~1 min from a local disk, ~12 GB RAM, and --allen-cache keeps
         its 33 MB of outputs for reuse; the ant R step loads the 6.6 GB Mpha.rds, ~1 min, ~13 GB RAM; the bee R step loads the
         181 MB Amel.rds in a few seconds; the mosquito brain arm streams 7.5 GB of t010.h5ad by HTTP range, 6-13 min,
         unless --mosquito-cache holds its extract; the mosquito cord arm streams 0.94 GB of t011.h5ad, ~2 min; the spider
         arm strips the outer gzip of its 0.69 GB object to a temp file, after checking TMPDIR has 1.6 GiB free, and its R
         step takes ~20 s)
"""
import os, sys, io, json, argparse, subprocess
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common.dcv_paths import REPO, dcv_path  # noqa: E402

OUT = os.path.join(REPO, "data/derived/single_cell/pooled_pmf.csv")
TARGET = 2817
KS = np.arange(0, 21)
MACHINERY = ["amon", "Phm", "svr", "7B2", "Pal1", "Pal2"]
PRE_PRUNE = "a710af922"
# arm label, group, pool size, as in the session's ARMS list (idx 7610)
ARMS = [("fly embryo (Seroka)", "fly", 57), ("fly larva (Cocanougher)", "fly", 58),
        ("fly optic, pupal (Kurm.)", "fly", 58), ("fly central brain (Allen 26)", "fly", 58),
        ("fly nerve cord (Cachero)", "fly", 58), ("ant brain (Li)", "sp", 17), ("honeybee brain (Li)", "sp", 18),
        ("mosquito brain (t010)", "sp", 22), ("mosquito cord (t011)", "sp", 23), ("spider brain (Jin)", "sp", 76)]
PMF_TABLES = {"fly central brain (Allen 26)": "review/pool_pmf_allen_cb.csv", "ant brain (Li)": "review/pool_pmf_mpha.csv",
              "honeybee brain (Li)": "review/pool_pmf_bee_loc.csv", "spider brain (Jin)": "review/pool_pmf_spider.csv"}


def cord_pool(raw_dir):
    """Pooled detections per cell, Cachero pupal nerve cord, rebuilt from the public loom (Zenodo 19051788), and the
    number of genes pooled."""
    import h5py
    loom = os.path.join(raw_dir, "VNC.neurons.loom")
    if not (os.path.isfile(loom) and os.path.getsize(loom) > 0):
        print("WARNING: fly nerve cord not rebuilt: no usable", loom, "(fetch it with python/fetch/fetch_single_cell_atlases.py",
              "--accession 'Zenodo 19051788' --execute, or pass --cord-raw-dir)"); return None
    with h5py.File(loom, "r") as f:
        genes = [g.decode() if isinstance(g, bytes) else str(g) for g in f["row_attrs/Gene"][:]]
        pos = {g: i for i, g in enumerate(genes)}
        panel = pd.read_csv(os.path.join(REPO, "data/reference/np_gene_panel.csv"))
        peptides = sorted({g for g in set(panel.gene) | set(panel.alt.dropna()) if g in pos})
        machinery = [g for g in MACHINERY if g in pos]
        raw = np.vstack([f["matrix"][pos[g], :].astype(np.int64) for g in peptides + machinery])
        numi = f["col_attrs/nUMI"][:]
    print("cord panel: %d peptides + %d machinery x %d cells" % (len(peptides), len(machinery), raw.shape[1]))
    pep_rows = np.arange(len(peptides))
    at_depth = numi >= TARGET
    rng = np.random.default_rng(55)
    p = np.minimum(TARGET / np.maximum(numi, 1), 1.0)
    # first draw (idx 7514: peptide UMI per cell, used for another claim); kept only to advance the Generator
    rng.binomial(raw[pep_rows][:, at_depth].astype(np.int64), np.repeat(p[at_depth][None, :], len(pep_rows), axis=0))
    # second draw (idx 7520): every pooled gene; a gene counts once if >= 1 UMI survives
    return (rng.binomial(raw[:, at_depth].astype(np.int64),
                         np.repeat(p[at_depth][None, :], raw.shape[0], axis=0)) > 0).sum(0), raw.shape[0]


OPTIC_SEED = 31                       # the session's Generator for this arm (cell 2571); one Generator, three draws
OPTIC_NOISE_SEEDS = range(1000, 1020)  # fresh seeds that set the sampling-noise tolerance
OPTIC_ALIASES = {"Burs": ["burs"], "CCAP": ["Ccap"], "Hug": ["hug"]}   # as python/single_cell/optic_lobe_np_rich.py


def optic_counts(raw_dir):
    """Raw counts (cells x [52 peptides, 6 machinery]) and nUMI per cell from the public GSE156455 _main matrix."""
    from single_cell.build_single_cell_np_tables import resolve_gene_symbols
    feats, mtx = (os.path.join(raw_dir, f) for f in ("GSE156455_features_main.tsv.gz", "GSE156455_matrix_main.mtx.gz"))
    if not all(os.path.isfile(f) and os.path.getsize(f) > 0 for f in (feats, mtx)):
        print("WARNING: fly optic not rebuilt: GSE156455 _main features/matrix missing or 0-byte in", raw_dir,
              "(fetch them from GEO GSE156455; a 0-byte Dropbox placeholder does not count)"); return None
    import gzip
    with gzip.open(feats, "rt") as fh:
        symbols = [(l.rstrip("\n").split("\t") + ["", ""])[1] for l in fh]
    panel = pd.read_csv(os.path.join(REPO, "data/reference/np_gene_panel.csv"))
    peptides = sorted(set(panel.gene))
    res = resolve_gene_symbols(peptides + MACHINERY, symbols, aliases=OPTIC_ALIASES, context="Kurmangaliyev GSE156455 (s3f)")
    peptides = [g for g in peptides if g in res.index]
    machinery = [g for g in MACHINERY if g in res.index]
    genes = peptides + machinery
    with gzip.open(mtx, "rt") as fh:
        fh.readline(); n_rows, n_cells, nnz = (int(x) for x in fh.readline().split())
    lut = np.full(n_rows + 1, -1, dtype=np.int64)          # matrix row (1-based) -> pool column
    for k, g in enumerate(genes):
        lut[res.index[g] + 1] = k
    n_umi = np.zeros(n_cells, dtype=np.int64)
    counts = np.zeros((n_cells, len(genes)), dtype=np.int64)
    seen = 0
    for ch in pd.read_csv(mtx, sep=" ", header=None, names=["r", "c", "v"], skiprows=2, chunksize=20_000_000,
                          dtype={"r": np.int32, "c": np.int32, "v": np.int32}, engine="c"):
        r, c, v = ch["r"].to_numpy(), ch["c"].to_numpy() - 1, ch["v"].to_numpy()
        n_umi += np.bincount(c, weights=v, minlength=n_cells).astype(np.int64)
        k = lut[r]; m = k >= 0
        np.add.at(counts, (c[m], k[m]), v[m])
        seen += len(ch)
    assert seen == nnz, ("truncated matrix", seen, nnz)
    print("optic panel: %d peptides + %d machinery x %d cells (%d at >= %d UMI)"
          % (len(peptides), len(machinery), n_cells, int((n_umi >= TARGET).sum()), TARGET))
    return counts, n_umi, len(peptides)


def optic_pool(counts, n_umi, n_pep, seed):
    """Pooled detections per cell at TARGET UMI. Replays the session chain on ONE Generator: draw 1 the peptide
    columns, draw 2 each machinery column in turn (both only advance the Generator), draw 3 every pooled column."""
    keep = n_umi >= TARGET
    x = counts[keep]; p = np.minimum(TARGET / n_umi[keep], 1.0)
    rng = np.random.default_rng(seed)
    rng.binomial(x[:, :n_pep], np.repeat(p[:, None], n_pep, axis=1))
    for j in range(n_pep, x.shape[1]):
        rng.binomial(x[:, j], p)
    return (rng.binomial(x, np.repeat(p[:, None], x.shape[1], axis=1)) > 0).sum(1)


EMBRYO_SEED = 77                      # the session's seed for this arm (cell 2611): a fresh Generator per stage
EMBRYO_STAGES = [("GSM6145582", "stg12"), ("GSM6145584", "stg14"), ("GSM6145586", "stg16")]


def embryo_counts(raw_dir):
    """Per stage: raw counts (pooled genes x cells at depth) and the thinning probability, from public GEO GSE202987."""
    import gzip, scipy.io as sio
    files = [(os.path.join(raw_dir, f"{g}_{s}_aggregated_features.tsv.gz"), os.path.join(raw_dir, f"{g}_{s}_aggregated_matrix.mtx.gz"))
             for g, s in EMBRYO_STAGES]
    if not all(os.path.isfile(f) and os.path.getsize(f) > 0 for pair in files for f in pair):
        print("WARNING: fly embryo not rebuilt from GSE202987: per-stage aggregated features/matrix missing or 0-byte in",
              raw_dir, "(fetch them from GEO GSE202987; a 0-byte Dropbox placeholder does not count); falling back to",
              "handoff/pool_embryo.npy if present"); return None
    panel = pd.read_csv(os.path.join(REPO, "data/reference/np_gene_panel.csv"))
    want = set(panel.gene) | set(panel.alt.dropna()) | set(MACHINERY)
    stages = []
    for (g, s), (feats, mtx) in zip(EMBRYO_STAGES, files):
        with gzip.open(feats, "rt") as fh:
            symbols = [(l.rstrip("\n").split("\t") + [""])[1] for l in fh]
        rows = [i for i, x in enumerate(symbols) if x in want]          # feature order, as the session
        with gzip.open(mtx, "rb") as fh:
            m = sio.mmread(io.BytesIO(fh.read())).tocsr()
        n_umi = np.asarray(m.sum(0)).ravel()
        keep = n_umi >= TARGET
        counts = np.asarray(m[rows, :][:, keep].todense(), dtype=np.int64)
        stages.append((counts, np.minimum(TARGET / np.maximum(n_umi[keep], 1), 1.0)))
        print("embryo %s: %d pooled genes x %d of %d cells at >= %d UMI" % (s, len(rows), keep.sum(), len(n_umi), TARGET))
    return stages


def embryo_pool(stages, seed):
    """Pooled detections per cell, stages concatenated; a fresh default_rng(seed) per stage replays the session."""
    out = []
    for counts, p in stages:
        rng = np.random.default_rng(seed)
        out.append((rng.binomial(counts, np.repeat(p[None, :], counts.shape[0], axis=0)) > 0).sum(0))
    return np.concatenate(out)


LARVA_SEED = 77                       # the session's seed for this arm (cell 2611): a fresh Generator per sample
LARVA_TAR = "GSE135810_RAW.tar"
# The four samples the session read (cell 2611), in its order; GEO's RAW.tar holds 34, the rest were never used.
LARVA_SAMPLES = [("GSM4030593", "1"), ("GSM4030594", "2"), ("GSM4030595", "4"), ("GSM4030596", "6")]


def larva_counts(raw_dir):
    """Per sample: raw counts (pooled genes x cells at depth) and the thinning probability, from public GEO GSE135810
    (GSE135810_RAW.tar, read in place, or its members already extracted into raw_dir). Same rule as embryo_counts."""
    import gzip, tarfile, scipy.io as sio
    tar = os.path.join(raw_dir, LARVA_TAR)
    names = [(f"{g}_genes_sample_{s}.tsv.gz", f"{g}_matrix_sample_{s}.mtx.gz") for g, s in LARVA_SAMPLES]
    loose = all(os.path.isfile(os.path.join(raw_dir, f)) and os.path.getsize(os.path.join(raw_dir, f)) > 0
                for pair in names for f in pair)
    if not loose and not (os.path.isfile(tar) and os.path.getsize(tar) > 0):
        print("WARNING: fly larva not rebuilt from GSE135810: neither", LARVA_TAR, "nor the four samples' genes/matrix",
              "files are in", raw_dir, "(fetch GSE135810_RAW.tar from GEO; a 0-byte Dropbox placeholder does not count);",
              "falling back to handoff/pool_larva.npy if present"); return None
    tf = None if loose else tarfile.open(tar)
    read = (lambda f: open(os.path.join(raw_dir, f), "rb").read()) if loose else (lambda f: tf.extractfile(f).read())
    panel = pd.read_csv(os.path.join(REPO, "data/reference/np_gene_panel.csv"))
    want = set(panel.gene) | set(panel.alt.dropna()) | set(MACHINERY)
    samples = []
    try:
        for (g, s), (feats, mtx) in zip(LARVA_SAMPLES, names):
            symbols = [(l.rstrip("\n").split("\t") + [""])[1] for l in gzip.decompress(read(feats)).decode().splitlines()]
            rows = [i for i, x in enumerate(symbols) if x in want]          # feature order, as the session
            m = sio.mmread(io.BytesIO(gzip.decompress(read(mtx)))).tocsr()
            n_umi = np.asarray(m.sum(0)).ravel()
            keep = n_umi >= TARGET
            counts = np.asarray(m[rows, :][:, keep].todense(), dtype=np.int64)
            samples.append((counts, np.minimum(TARGET / np.maximum(n_umi[keep], 1), 1.0)))
            print("larva sample_%s: %d pooled genes x %d of %d cells at >= %d UMI" % (s, len(rows), keep.sum(), len(n_umi), TARGET))
    finally:
        if tf is not None:
            tf.close()
    return samples


ALLEN_SEED = 66                       # the session's R seed for this arm (cell 2613): set.seed(66), one rbinom draw
ALLEN_RDS = "GSE296540_central_brain_neurons.rds"
# R step (the deposit is a Seurat object, so R reads it). Mirrors the session's cells 2610 + 2613 (2026-09-30) line for
# line: counts layer of the first assay; pool = intersect(unique(c(gene, non-empty alt)), rownames) then the machinery
# in MACHINERY order; nUMI = column sums of the counts layer; cells with nUMI >= TARGET in object order; set.seed(SEED)
# and ONE rbinom over the dense genes x cells matrix (column-major). Writes the counts and nUMI of the kept cells and
# the R-thinned pooled count per cell, as little-endian binaries named <prefix>_* (prefix = 7th argument, default
# "allen"). The ant arm (Mpha.rds) runs the same step: session cell 2612 is this code with set.seed(88). Optional 8th
# and 9th arguments give the pool as explicit row names (comma-separated) and how many of them are peptides; the bee
# arm (Amel.rds, LOC ids) uses them, as session cell 2620 did.
ALLEN_R = r"""
a <- commandArgs(TRUE); rds <- a[1]; panel <- a[2]; out <- a[3]; TARGET <- as.numeric(a[4]); SEED <- as.integer(a[5])
MACH <- strsplit(a[6], ",")[[1]]; PFX <- if (length(a) >= 7) a[7] else "allen"
ROWS <- if (length(a) >= 9) strsplit(a[8], ",")[[1]] else NULL; NPEP <- if (length(a) >= 9) as.integer(a[9]) else NA
suppressMessages({library(SeuratObject); library(Matrix)})
o <- readRDS(rds)
if (DefaultAssay(o) != names(o@assays)[1])
  warning("default assay ", DefaultAssay(o), " is not the first assay ", names(o@assays)[1], "; reading the first")
ct <- tryCatch(GetAssayData(o, assay = names(o@assays)[1], layer = "counts"),
               error = function(e) { warning("layer= failed (", conditionMessage(e), "); falling back to slot='counts'")
                                     GetAssayData(o, assay = names(o@assays)[1], slot = "counts") })
rm(o); invisible(gc())
if (any(abs(ct@x - round(ct@x)) > 1e-9)) stop("counts layer is not integer: cannot thin")
if (is.null(ROWS)) {
  pan <- read.csv(panel, stringsAsFactors = FALSE)
  PEP <- unique(c(pan$gene, pan$alt[nzchar(pan$alt)]))
  have_p <- intersect(PEP, rownames(ct)); have_m <- intersect(MACH, rownames(ct))
} else {   # explicit row names (the bee arm's LOC ids): first NPEP are peptides, the rest machinery
  have_p <- intersect(ROWS[seq_len(NPEP)], rownames(ct)); have_m <- setdiff(intersect(ROWS[-seq_len(NPEP)], rownames(ct)), have_p)
}
nUMI <- Matrix::colSums(ct); keep <- which(nUMI >= TARGET); p <- pmin(TARGET / nUMI[keep], 1)
Pi <- as.matrix(ct[c(have_p, have_m), keep, drop = FALSE])
set.seed(SEED)
D <- matrix(rbinom(length(Pi), size = as.integer(Pi), prob = rep(p, each = nrow(Pi))), nrow = nrow(Pi)) > 0
f <- function(x) file.path(out, paste0(PFX, x))
writeBin(as.integer(Pi), f("_counts.i32"), size = 4, endian = "little")
writeBin(as.numeric(nUMI[keep]), f("_numi.f64"), size = 8, endian = "little")
writeBin(as.integer(colSums(D)), f("_pool_r.i32"), size = 4, endian = "little")
writeLines(c(have_p, have_m), f("_genes.txt"))
writeLines(as.character(c(length(have_p), length(have_m), ncol(ct), length(keep))), f("_dims.txt"))
cat(sprintf("%s R step: %d pep + %d mach x %d of %d cells at >= %g UMI\n", PFX, length(have_p), length(have_m),
            length(keep), ncol(ct), TARGET))
"""


def seurat_arm_counts(rds, cache_dir, seed, prefix, label, fallback, rows=None, n_pep=None):
    """Counts (cells x pooled genes) and nUMI of the cells at depth, plus the R-thinned pooled vector
    (set.seed(seed), one rbinom), from a Seurat object read by the ALLEN_R step. The step's small outputs are
    kept in cache_dir when one is given and reused on the next run."""
    import tempfile, shutil
    if not (os.path.isfile(rds) and os.path.getsize(rds) > 0):
        print("WARNING: %s not rebuilt:" % label, rds, "missing or 0-byte (a 0-byte Dropbox placeholder does not count);",
              "falling back to", fallback); return None
    out = cache_dir or tempfile.mkdtemp(prefix="s3f_%s_" % prefix)
    os.makedirs(out, exist_ok=True)
    names = [prefix + x for x in ("_counts.i32", "_numi.f64", "_pool_r.i32", "_genes.txt", "_dims.txt")]
    try:
        if cache_dir and all(os.path.isfile(os.path.join(out, n)) for n in names):
            print("%s: reusing the R step's outputs in" % prefix, out)
        else:
            script = os.path.join(out, "%s_extract.R" % prefix)
            with open(script, "w") as fh:
                fh.write(ALLEN_R)
            extra = [",".join(rows), str(n_pep)] if rows is not None else []
            subprocess.run(["Rscript", "--vanilla", script, rds, os.path.join(REPO, "data/reference/np_gene_panel.csv"), out,
                            str(TARGET), str(seed), ",".join(MACHINERY), prefix] + extra, check=True)
        genes = open(os.path.join(out, names[3])).read().split()
        n_pep, n_mach, n_all, n_keep = (int(x) for x in open(os.path.join(out, names[4])).read().split())
        counts = np.fromfile(os.path.join(out, names[0]), dtype="<i4").astype(np.int64)
        assert counts.size == n_keep * len(genes), ("truncated counts", counts.size, n_keep, len(genes))
        counts = counts.reshape(n_keep, len(genes))           # R column-major genes x cells = row-major cells x genes
        n_umi = np.fromfile(os.path.join(out, names[1]), dtype="<f8")
        pool_r = np.fromfile(os.path.join(out, names[2]), dtype="<i4").astype(np.int64)
        assert len(n_umi) == n_keep and len(pool_r) == n_keep, ("truncated R outputs", len(n_umi), len(pool_r), n_keep)
    finally:
        if not cache_dir:
            shutil.rmtree(out, ignore_errors=True)
    print("%s: %d peptides + %d machinery x %d of %d cells at >= %d UMI (%s)"
          % (prefix, n_pep, n_mach, n_keep, n_all, TARGET, ", ".join(genes)))
    return counts, n_umi, pool_r


def allen_counts(raw_dir, cache_dir):
    """The central-brain arm: the Allen et al. 2026 authors' Seurat object (not in GEO GSE296540's public listing),
    R set.seed(66). The R step takes ~1 min and ~12 GB RAM; its outputs are ~33 MB."""
    return seurat_arm_counts(os.path.join(raw_dir, ALLEN_RDS), cache_dir, ALLEN_SEED, "allen",
                             "fly central brain (the authors' object; GEO GSE296540 holds only per-sample 10x matrices)",
                             "the a710af922 pmf table")


ANT_SEED = 88                         # the session's R seed for this arm (cell 2612): set.seed(88), one rbinom draw
ANT_RDS = "Mpha.rds"                  # figshare 16616353 file 33881081, 6,643,297,643 bytes, md5 a1f14945a19c66e752deb0cdef4d829f


def ant_counts(raw_dir, cache_dir):
    """The ant brain arm (Li et al. 2022): figshare 16616353 Mpha.rds, R set.seed(88). ~1 min, ~13 GB RAM."""
    return seurat_arm_counts(os.path.join(raw_dir, ANT_RDS), cache_dir, ANT_SEED, "ant",
                             "ant brain (fetch Mpha.rds from figshare 16616353)", "the a710af922 pmf table")


BEE_SEED = 88                         # the session's R seed for this arm (cell 2620): set.seed(88), one rbinom draw
BEE_RDS = "Amel.rds"                  # figshare 16616353 file 34314752, 180,800,944 bytes, md5 524c8ff456ce48fb89bfb6686ea8024c
# The bee object names 97% of its rows by NCBI LOC id, so the session (cells 2619 + 2620, 2026-09-30) mapped each panel
# gene (python-sorted panel `gene`, then MACHINERY) to Apis mellifera NCBI Gene records (esearch '(<g>[Gene Name] OR
# "<g>"[All Fields]) AND "Apis mellifera"[Organism]', retmax 3) and kept the FIRST hit whose description does not match
# BEE_BAD_DESC. Those picks are fixed here (NCBI search ranking drifts, so re-querying would not replay the arm). 18 of
# the 27 are rows of the object. Three picks are not the peptide (CCAP -> uncharacterized LOC724113; Eh -> dynamin
# associated protein 160; Mip -> a Rho guanine nucleotide exchange factor); they are kept because the session used them.
BEE_BAD_DESC = r"receptor|recepto|-R\b|GPCR|kinase|reductase|peroxidase|nexin|channel|ligase|Brahma|pleckstrin|achaete"
BEE_PEPTIDE_LOC = [("Akh", "LOC102656552"), ("AstA", "LOC724880"), ("AstC", "LOC725616"), ("AstCC", "LOC100578004"),
                   ("Burs", "LOC413045"), ("CCAP", "LOC724113"), ("CCHa1", "LOC551717"), ("Crz", "LOC503862"),
                   ("Dh31", "LOC113218809"), ("Dh44", "LOC100576130"), ("Dsk", "LOC102654729"), ("ETH", "LOC100216489"),
                   ("Eh", "LOC409554"), ("ITP", "LOC724270"), ("Ilp2", "LOC726057"), ("Mip", "LOC412354"),
                   ("NPF", "LOC726526"), ("Nplp1", "LOC100577694"), ("Orcokinin", "LOC726294"), ("Pburs", "LOC413045"),
                   ("SIFa", "LOC100578023"), ("Tk", "LOC406083"), ("spab", "LOC726472")]
BEE_MACHINERY_LOC = [("amon", "LOC408835"), ("Phm", "LOC412898"), ("svr", "LOC724816"), ("7B2", "LOC408614")]


def bee_check_picks(handoff):
    """If the session's NCBI result (gitignored handoff/apis_panel_ids.json) is present, re-derive the picks from it."""
    import re
    f = os.path.join(handoff, "apis_panel_ids.json")
    if not os.path.exists(f):
        return
    bad, picks = re.compile(BEE_BAD_DESC, re.I), []
    for g, v in json.load(open(f)).items():
        hit = next((h["loc"] for h in (v.get("hits") or []) if not bad.search(h.get("desc") or "")), None)
        if hit:
            picks.append((g, hit))
    same = picks == BEE_PEPTIDE_LOC + BEE_MACHINERY_LOC
    print("bee LOC picks equal those re-derived from handoff/apis_panel_ids.json:", same)
    if not same:
        print("WARNING: bee LOC picks differ from handoff/apis_panel_ids.json:", picks)


def bee_counts(raw_dir, cache_dir):
    """The honeybee brain arm (Li et al. 2022): figshare 16616353 Amel.rds, pool = the fixed LOC picks, R set.seed(88)."""
    rows = [loc for _, loc in BEE_PEPTIDE_LOC + BEE_MACHINERY_LOC]
    return seurat_arm_counts(os.path.join(raw_dir, BEE_RDS), cache_dir, BEE_SEED, "bee",
                             "honeybee brain (fetch Amel.rds from figshare 16616353)", "the a710af922 pmf table",
                             rows=rows, n_pep=len(BEE_PEPTIDE_LOC))


SPIDER_SEED = 99                      # the session's R seed for this arm (cell 2598): set.seed(99), one rbinom draw
SPIDER_GZ = "Jin_etal2023_Spider_scRNA_Seurat.harmony.rds.gz"   # 689,533,174 bytes, md5 9b5f5664d9152019a958a966afe2c3ef
SPIDER_INNER_BYTES = 690934361        # the inner gzipped rds that the outer layer holds
SPIDER_XLSX_URL = "https://ndownloader.figshare.com/files/42310044"   # figshare 22303228, Supplmentary_Data_1_19.xlsx
SPIDER_XLSX_MD5 = "23ad3d37bde6aee3aa3f950c4a3f11e7"
# The pool, as session cells 2417 (extract) + 2598 (draw) built it (2026-09-30): the 71 curated neuropeptide genes of the
# authors' annotation (sheet 1 of the public xlsx: column 1 the gene id, column 21 `neuropeptide`; a row counts if that
# column is not blank/0/NA/None/nan/- and does not mention "receptor"), unique, in sheet order (the session read them from
# data/single_cell/spider_fly_gene_map.csv, pruned from the repo; same ids, same order), then the machinery genes' 1:1
# reciprocal best hits to the fly (column 15) in the session's order: amon, Pal1, 7B2, svr, Phm (Pal2 has no hit), 76 in
# all. Fixed here so a public checkout needs no xlsx; --spider-xlsx re-derives them and checks.
SPIDER_PEPTIDE_IDS = [
    "evm.TU.CTG-1051.1", "evm.TU.CTG-1075.4", "evm.TU.CTG-1084.3", "evm.TU.CTG-1026.2", "evm.TU.CTG-1085.8",
    "evm.TU.CTG-1028.5", "evm.TU.CTG-1122.36", "evm.TU.CTG-1137.20", "evm.TU.CTG-1140.24", "evm.TU.CTG-1152.6",
    "evm.TU.CTG-1183.3", "evm.TU.CTG-160.10", "evm.TU.CTG-160.9", "evm.TU.CTG-1268.15", "evm.TU.CTG-1293.44",
    "evm.TU.CTG-1337.38", "evm.TU.CTG-1364.61", "evm.TU.CTG-453.33", "evm.TU.CTG-1396.9", "evm.TU.CTG-556.25",
    "evm.TU.CTG-63.18", "evm.TU.CTG-147.17", "evm.TU.CTG-1474.1", "evm.TU.CTG-1474.2", "evm.TU.CTG-149.25",
    "evm.TU.CTG-149.28", "evm.TU.CTG-804.8", "evm.TU.CTG-150.5", "evm.TU.CTG-813.23", "evm.TU.CTG-1553.3",
    "evm.TU.CTG-173.7", "evm.TU.CTG-216.1", "evm.TU.CTG-1292.11", "evm.TU.CTG-33.21", "evm.TU.CTG-343.2",
    "evm.TU.CTG-283.22", "evm.TU.CTG-283.23", "evm.TU.CTG-40.4", "evm.TU.CTG-40.5", "evm.TU.CTG-40.6",
    "evm.TU.CTG-408.33", "evm.TU.CTG-422.1", "evm.TU.CTG-451.79", "evm.TU.CTG-47.16", "evm.TU.CTG-508.11",
    "evm.TU.CTG-1051.3", "evm.TU.CTG-11.16-evm.TU.CTG-11.17", "evm.TU.CTG-569.27", "evm.TU.CTG-571.10",
    "evm.TU.CTG-571.11", "evm.TU.CTG-578.1", "evm.TU.CTG-1394.2", "evm.TU.CTG-640.2", "evm.TU.CTG-674.29",
    "evm.TU.CTG-208.1", "evm.TU.CTG-246.26", "evm.TU.CTG-308.2", "evm.TU.CTG-314.4", "evm.TU.CTG-314.6",
    "evm.TU.CTG-466.10", "evm.TU.CTG-466.9", "evm.TU.CTG-823.19", "evm.TU.CTG-823.6", "evm.TU.CTG-539.1",
    "evm.TU.CTG-578.5", "evm.TU.CTG-879.3", "evm.TU.CTG-884.1", "evm.TU.CTG-674.24", "evm.TU.CTG-732.35",
    "evm.TU.CTG-813.39", "evm.TU.CTG-974.6"]
SPIDER_MACHINERY_IDS = [("amon", "evm.TU.CTG-783.15-evm.TU.CTG-783.10"), ("Pal1", "evm.TU.CTG-1495.11"),
                        ("7B2", "evm.TU.CTG-937.22"), ("svr", "evm.TU.CTG-1031.27"), ("Phm", "evm.TU.CTG-467.18")]


def spider_check_ids(xlsx):
    """Re-derive the spider pool from the authors' public annotation xlsx (figshare 22303228 file 42310044) and check it
    equals SPIDER_PEPTIDE_IDS + SPIDER_MACHINERY_IDS, order included."""
    import hashlib
    md5 = hashlib.md5(open(xlsx, "rb").read()).hexdigest()
    if md5 != SPIDER_XLSX_MD5:
        print("WARNING: spider xlsx md5 is", md5, "not", SPIDER_XLSX_MD5, ": the authors' annotation may have changed")
    x = pd.read_excel(xlsx, sheet_name=0, header=None, skiprows=2, dtype=str)
    x = x[x[0].notna()]
    spider, rbhs, np_col = (x[c].fillna("").str.strip() for c in (0, 14, 20))
    pep = list(dict.fromkeys(spider[~np_col.isin({"", "0", "NA", "None", "nan", "-"})
                                    & ~np_col.str.contains("receptor", case=False)]))
    mach = [(g, list(spider[rbhs == g])) for g in ("amon", "Pal1", "Pal2", "7B2", "svr", "Phm")]   # session cell 2417's order
    mach = [(g, h[0]) for g, h in mach if len(h) == 1]
    same = pep == SPIDER_PEPTIDE_IDS and mach == SPIDER_MACHINERY_IDS
    print("spider pool equals the one re-derived from the public xlsx (%d rows, md5 %s): %s (%d peptides + %d machinery)"
          % (len(x), md5, same, len(pep), len(mach)))
    if not same:
        print("WARNING: spider pool differs from the xlsx re-derivation:", pep, mach)


def spider_counts(raw_dir, cache_dir):
    """The spider brain arm (Jin et al. 2023, Hylyphantes graminicola): the authors' Seurat object, gzip inside gzip.
    The outer layer is stripped to a temporary file (690 MB) that the ALLEN_R step reads (prefix "spider", explicit pool,
    R set.seed(99)); it is deleted afterwards."""
    import tempfile, gzip, shutil
    gz = os.path.join(raw_dir, SPIDER_GZ)
    rows = SPIDER_PEPTIDE_IDS + [i for _, i in SPIDER_MACHINERY_IDS]
    label = "spider brain (the authors' object; GEO GSE241696 holds only per-sample 10x matrices)"
    names = ["spider" + x for x in ("_counts.i32", "_numi.f64", "_pool_r.i32", "_genes.txt", "_dims.txt")]
    if cache_dir and all(os.path.isfile(os.path.join(cache_dir, n)) for n in names) or \
            not (os.path.isfile(gz) and os.path.getsize(gz) > 0):
        # cached outputs, or no usable object: seurat_arm_counts reuses the cache or warns and returns None
        return seurat_arm_counts(gz, cache_dir, SPIDER_SEED, "spider", label, "the a710af922 pmf table",
                                 rows=rows, n_pep=len(SPIDER_PEPTIDE_IDS))
    need = SPIDER_INNER_BYTES + (1 << 30)     # the decompressed object plus 1 GiB for the R step and headroom
    free = shutil.disk_usage(tempfile.gettempdir()).free
    if free < need:   # a full disk truncates output silently: refuse before writing anything
        print("WARNING: spider brain not rebuilt: %.2f GiB free in %s, %.2f GiB needed to decompress %s; set TMPDIR to a"
              " disk with room. Falling back to the a710af922 pmf table" % (free / 2**30, tempfile.gettempdir(),
                                                                           need / 2**30, SPIDER_GZ)); return None
    tmp = tempfile.mkdtemp(prefix="s3f_spider_rds_")
    try:
        inner = os.path.join(tmp, "spider.rds")
        with gzip.open(gz, "rb") as src, open(inner, "wb") as dst:
            shutil.copyfileobj(src, dst, 1 << 24)
        return seurat_arm_counts(inner, cache_dir, SPIDER_SEED, "spider", label, "the a710af922 pmf table",
                                 rows=rows, n_pep=len(SPIDER_PEPTIDE_IDS))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def allen_pool(counts, n_umi, seed):
    """Pooled detections per cell at TARGET UMI with a numpy Generator (used for the noise tolerance of the Seurat-object
    arms, central brain, ant and bee; each arm's own vector is the R replay, which uses R's RNG)."""
    p = np.minimum(TARGET / n_umi, 1.0)
    rng = np.random.default_rng(seed)
    return (rng.binomial(counts, np.repeat(p[:, None], counts.shape[1], axis=1)) > 0).sum(1)


def noise_tolerance(lab, pool_fn, committed):
    """TV tolerance = 95th pct of pairwise TV between fresh-seed pmfs; also prints committed-vs-fresh TV."""
    noise = [pmf_of(pool_fn(s)) for s in OPTIC_NOISE_SEEDS]
    tv = np.array([0.5 * np.abs(noise[i] - noise[j]).sum() for i in range(len(noise)) for j in range(i)])
    old_pmf = committed[committed.arm == lab].pmf.values
    tv_c = np.array([0.5 * np.abs(q - old_pmf).sum() for q in noise])
    print("%s noise: TV between %d fresh seeds (%d pairs): median %.3g, mean %.3g, 95th pct %.3g = tolerance; "
          "committed vs fresh seeds: median %.3g, mean %.3g"
          % (lab, len(noise), len(tv), np.median(tv), tv.mean(), np.percentile(tv, 95), np.median(tv_c), tv_c.mean()))
    return float(np.percentile(tv, 95))


def pmf_of(v):
    return np.array([float((v == t).mean()) for t in KS])


MOSQ_SEED = 91                        # the session's Generator for this arm (cell 2623): ONE default_rng(91), one draw per column
MOSQ_URL = "https://mosquito.cells.ucsc.edu/mosquito/t010/t010.h5ad"   # UCSC Cell Browser, Goldman et al. 2025, brain
MOSQ_SIZE = 30698193370               # bytes (Content-Length; Last-Modified 2025-09-30, ETag "725c141da-64009d5390305")
MOSQ_H5AD = "t010.h5ad"
# The pool, as session cell 2621 laid it out (2026-09-30, wrote handoff/t010_pool_layout.json): pooled label and the AAEL
# gene id (h5ad var index) of each column, in the session's order. The labels and ids came from NCBI Gene searches for
# Aedes aegypti (cell 2543: fly cord peptide repertoire -> handoff/aedes_peptide_repertoire.json; cell 2346: machinery ->
# handoff/aedes_aael_ids.json), kept only where the id is a row of t010; when two labels share an id the first (the
# peptide repertoire) wins, so AAEL012640 is pep_Nplp1, AAEL013722 is pep_Burs (not Pburs) and AAEL004399 is pep_Gpb5
# (not Gpa2). Fixed here because NCBI ranking drifts. 16 peptide labels (20 ids) + 6 machinery = 22 pooled genes; a label
# with two ids counts once if either is detected. Cell 2621 also read two elav columns (AAEL010567, AAEL006675), which
# come last and are not pooled, so leaving them out does not move the Generator.
MOSQ_POOL = [("pep_Capa", "AAEL005444"), ("pep_Trissin", "AAEL004732"), ("pep_Trissin", "AAEL008756"),
             ("pep_AstA", "AAEL006077"), ("pep_CCAP", "AAEL000630"), ("pep_Burs", "AAEL013722"),
             ("pep_natalisin", "AAEL003260"), ("pep_NPF", "AAEL002733"), ("pep_Mip", "AAEL004741"),
             ("pep_Mip", "AAEL012139"), ("pep_SP", "AAEL006744"), ("pep_ETH", "AAEL001762"), ("pep_FMRFa", "AAEL013645"),
             ("pep_Nplp1", "AAEL012640"), ("pep_SIFa", "AAEL009858"), ("pep_Dh31", "AAEL008070"),
             ("pep_Dh31", "AAEL010043"), ("pep_Gpb5", "AAEL001474"), ("pep_Gpb5", "AAEL004399"), ("pep_sNPF", "AAEL013505"),
             ("amon", "AAEL014523"), ("Pal2", "AAEL014450"), ("Pal1", "AAEL001565"), ("7B2", "AAEL002055"),
             ("svr", "AAEL017499"), ("Phm", "AAEL001394")]


class _HTTPRange(io.RawIOBase):
    """Read-only, seekable file object over HTTP byte ranges (enough for h5py to read the h5ad's metadata)."""
    def __init__(self, url, size):
        self.url, self.size, self.pos = url, size, 0
    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos
    def seek(self, o, w=0):
        self.pos = o if w == 0 else (self.pos + o if w == 1 else self.size + o); return self.pos
    def readinto(self, b):
        n = min(len(b), self.size - self.pos)
        if n <= 0:
            return 0
        d = _range_get(self.url, self.pos, self.pos + n - 1, timeout=180)
        b[:len(d)] = d; self.pos += len(d); return len(d)


def _range_get(url, a, b, timeout=900):
    """Bytes a..b (inclusive) of url, with 4 tries; a short read is an error."""
    import urllib.request, time
    for att in range(4):
        try:
            d = urllib.request.urlopen(urllib.request.Request(url, headers={"Range": "bytes=%d-%d" % (a, b)}),
                                       timeout=timeout).read()
            if len(d) != b - a + 1:
                raise IOError("short range read: %d of %d bytes" % (len(d), b - a + 1))
            return d
        except Exception as ex:
            if att == 3:
                raise
            print("WARNING: range %d-%d failed (%s); retry %d" % (a, b, type(ex).__name__, att + 1), flush=True)
            time.sleep(10 * (att + 1))


def mosquito_brain_counts(src, cache_dir):
    """Raw counts of the MOSQ_POOL columns for ALL 68,898 cells of t010 (cells x 26), and obs total_counts, from the
    public UCSC Cell Browser h5ad: its `layers/raw_data` (integer counts stored as float64, uncompressed and contiguous;
    X and the browser's matrix.mtx.gz are normalised). src is a local
    t010.h5ad or the URL (MOSQ_URL): the layer is read row-block by row-block (7.55 GB, ~13 min over HTTP) and only the
    pooled columns are kept, so nothing large is written. The sha256 of the layer's bytes is printed. cache_dir keeps
    the 14 MB extract for reuse."""
    import hashlib, time, h5py
    names = ("t010_pool_counts.npy", "t010_total_counts.npy", "t010_pool_meta.json")
    if cache_dir and all(os.path.isfile(os.path.join(cache_dir, n)) for n in names):
        meta = json.load(open(os.path.join(cache_dir, names[2])))
        assert meta["pool"] == [list(x) for x in MOSQ_POOL], "cached extract was made with a different pool"
        print("mosquito brain: reusing the extract in", cache_dir, "(raw_data sha256 %s)" % meta["raw_sha256"])
        return np.load(os.path.join(cache_dir, names[0])), np.load(os.path.join(cache_dir, names[1]))
    remote = src.startswith("https://")
    if not remote and not (os.path.isfile(src) and os.path.getsize(src) > 0):
        print("WARNING: mosquito brain not rebuilt:", src, "missing or 0-byte (a 0-byte Dropbox placeholder does not",
              "count); pass --mosquito-h5ad", MOSQ_URL, "to stream the public file (~13 min, nothing large stored);",
              "falling back to the handoff/ replay if present"); return None
    fo = io.BufferedReader(_HTTPRange(src, MOSQ_SIZE), buffer_size=1 << 20) if remote else open(src, "rb")
    try:
        with h5py.File(fo, "r") as f:     # closed explicitly: h5py over a python file object can segfault at exit
            var = f["var"]
            genes = [g.decode() if isinstance(g, bytes) else str(g) for g in var[var.attrs.get("_index", "_index")][:]]
            tot = f["obs"]["total_counts"][:].astype(float)
            L = f["layers"]["raw_data"]
            assert L.chunks is None and L.compression is None, "raw_data is not contiguous: cannot read it by offset"
            off, (n_cells, n_genes), dtype = L.id.get_offset(), L.shape, L.dtype
    finally:
        fo.close()
    pos = {g: i for i, g in enumerate(genes)}
    missing = [a for _, a in MOSQ_POOL if a not in pos]
    assert not missing, ("pool ids not in t010", missing)
    assert n_genes == len(genes) and n_cells == len(tot), ("shape", n_cells, n_genes, len(tot), len(genes))
    cols = [pos[a] for _, a in MOSQ_POOL]
    row, blk = n_genes * dtype.itemsize, 3000
    out = np.zeros((n_cells, len(cols)), dtype=np.int64)
    row_sum = np.zeros(n_cells)
    sha, t0 = hashlib.sha256(), time.time()
    fh = None if remote else open(src, "rb")
    try:
        for s in range(0, n_cells, blk):
            e = min(s + blk, n_cells)
            if remote:
                raw = _range_get(src, off + s * row, off + e * row - 1)
            else:
                fh.seek(off + s * row); raw = fh.read((e - s) * row)
                assert len(raw) == (e - s) * row, "truncated h5ad"
            sha.update(raw)
            arr = np.frombuffer(raw, dtype=dtype).reshape(e - s, n_genes)
            x = arr[:, cols]
            assert np.all(x == np.round(x)) and np.all(x >= 0), "raw_data is not integer counts"
            out[s:e] = x.astype(np.int64); row_sum[s:e] = arr.sum(1)
            print("  mosquito brain rows %6d-%6d  %.0fs" % (s, e, time.time() - t0), flush=True)
    finally:
        if fh is not None:
            fh.close()
    digest = sha.hexdigest()
    print("mosquito brain: raw_data %d x %d %s at offset %d, sha256 %s; obs total_counts equals the raw_data row sum "
          "in %d of %d cells (max |diff| %.3g)" % (n_cells, n_genes, dtype, off, digest,
                                                   int((np.abs(row_sum - tot) < 0.5).sum()), n_cells,
                                                   float(np.abs(row_sum - tot).max())))
    if cache_dir:
        os.makedirs(cache_dir, exist_ok=True)
        np.save(os.path.join(cache_dir, names[0]), out); np.save(os.path.join(cache_dir, names[1]), tot)
        json.dump(dict(src=src, raw_sha256=digest, offset=int(off), shape=[int(n_cells), int(n_genes)],
                       pool=[list(x) for x in MOSQ_POOL]), open(os.path.join(cache_dir, names[2]), "w"))
    return out, tot


def mosquito_brain_from_counts(counts, tot, seed):
    """Pooled detections per cell at TARGET UMI, replaying session cell 2623: p = min(TARGET / total_counts, 1) with
    obs total_counts as the depth; ONE default_rng(seed) draws a binomial over ALL 68,898 cells for each column, label by
    label in MOSQ_POOL order (a label counts once if any of its ids keeps >= 1 UMI); then the cells with total_counts >=
    TARGET are kept, in obs order (no neuron or feeding filter: the s3f arm takes every cell)."""
    rng = np.random.default_rng(seed)
    p = np.minimum(TARGET / np.maximum(tot, 1), 1.0)
    labels = list(dict.fromkeys(lab for lab, _ in MOSQ_POOL))
    detected = np.vstack([np.any([rng.binomial(counts[:, j], p) > 0 for j, (l, _) in enumerate(MOSQ_POOL) if l == lab],
                                 axis=0) for lab in labels])
    return detected.sum(0)[tot >= TARGET]


def mosquito_brain_pool(handoff):
    """Fallback: the same replay from the session's gitignored handoff/ intermediates (not in a public checkout)."""
    cols_f, layout_f, tot_f = (os.path.join(handoff, x) for x in ("t010_pool_cols.npy", "t010_pool_layout.json", "aedes_tot.json"))
    if not all(os.path.exists(x) for x in (cols_f, layout_f, tot_f)):
        print("WARNING: mosquito brain not replayed: handoff intermediates missing in", handoff); return None
    counts = np.load(cols_f)
    layout = json.load(open(layout_f))
    cols_of_gene = {}
    for cstr, name in layout["gene_of_col"].items():
        cols_of_gene.setdefault(name, []).append(layout["cols"].index(int(cstr)))
    total = np.array(json.load(open(tot_f))["tot"], float)
    rng = np.random.default_rng(91)
    p = np.minimum(TARGET / np.maximum(total, 1), 1.0)
    used = [k for k in cols_of_gene if k.startswith("pep_") or k in MACHINERY]
    detected = np.vstack([np.any([rng.binomial(counts[:, c].astype(np.int64), p) > 0 for c in cols_of_gene[k]], axis=0)
                          for k in used])
    return detected.sum(0)[total >= TARGET]


T011_SEED = 23                        # the session's Generator for this arm (cell 2559): ONE default_rng(23), five draw rounds
T011_URL = "https://mosquito.cells.ucsc.edu/mosquito/t011/t011.h5ad"   # UCSC Cell Browser, Goldman et al. 2025, thoracic ganglia
T011_SIZE = 3985508384                # bytes (Content-Length; Last-Modified 2025-03-01, ETag "ed8e0820-62f3cf44519c4")
T011_H5AD = "t011.h5ad"
# The session's peptide labels and AAEL ids (h5ad var index), in the order its `gcol` dict held them (cell 2559 built gcol
# from handoff/t011_cols_meta.json, written by cell 2555 from the same NCBI picks as MOSQ_POOL). Unlike the t010 arm, a
# shared id was NOT de-duplicated here: pep_Burs and pep_Pburs both map to AAEL013722, and pep_Gpb5 and pep_Gpa2 both
# hold AAEL004399, and each label is drawn and counted on its own. 17 peptide labels + 6 machinery = 23 = pool_genes.
T011_PEP = [("pep_Nplp1", ["AAEL012640"]), ("pep_Capa", ["AAEL005444"]), ("pep_Trissin", ["AAEL004732", "AAEL008756"]),
            ("pep_AstA", ["AAEL006077"]), ("pep_CCAP", ["AAEL000630"]), ("pep_Burs", ["AAEL013722"]),
            ("pep_Pburs", ["AAEL013722"]), ("pep_natalisin", ["AAEL003260"]), ("pep_NPF", ["AAEL002733"]),
            ("pep_Mip", ["AAEL004741", "AAEL012139"]), ("pep_SP", ["AAEL006744"]), ("pep_FMRFa", ["AAEL013645"]),
            ("pep_SIFa", ["AAEL009858"]), ("pep_Dh31", ["AAEL008070", "AAEL010043"]),
            ("pep_Gpb5", ["AAEL001474", "AAEL004399"]), ("pep_Gpa2", ["AAEL004399"]), ("pep_sNPF", ["AAEL013505"])]
T011_MACH = [("amon", ["AAEL014523"]), ("Pal1", ["AAEL001565"]), ("Pal2", ["AAEL014450"]), ("7B2", ["AAEL002055"]),
             ("svr", ["AAEL017499"]), ("Phm", ["AAEL001394"])]
T011_MOTOR = {"futsch": ["AAEL009847"], "VGlut": ["AAEL001867"]}   # drawn in cell 2572 only to advance the Generator
T011_IDS = list(dict.fromkeys(a for _, ids in T011_PEP + T011_MACH + list(T011_MOTOR.items()) for a in ids))


def _h5_obs_column(obs, key):
    """One obs column of an h5ad: a categorical group (categories + codes) or a plain dataset."""
    import h5py
    d = obs[key]
    if isinstance(d, h5py.Group):
        cats = [c.decode() if isinstance(c, bytes) else str(c) for c in d["categories"][:]]
        return np.array([cats[i] if i >= 0 else "" for i in d["codes"][:]], dtype=object)
    cats = d.attrs.get("categories")
    if cats is not None:             # older anndata: codes in obs, categories by reference
        cats = [c.decode() if isinstance(c, bytes) else str(c) for c in obs.file[cats][:]]
        return np.array([cats[i] if i >= 0 else "" for i in d[:]], dtype=object)
    v = d[:]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object)


def mosquito_cord_counts(src, cache_dir):
    """Raw counts of the T011_IDS columns for ALL 17,610 cells of t011 (cells x 24), obs total_counts and obs annotation,
    from the public UCSC Cell Browser h5ad: `layers/raw_data` is uint32 integer counts, uncompressed and contiguous (X,
    log_norm and norm_counts are not counts). src is a local t011.h5ad or the URL (T011_URL): the layer (0.94 GB) is read
    in row blocks by byte range and only the needed columns are kept, so nothing large is written. The sha256 of the
    layer's bytes is printed. cache_dir keeps the small extract for reuse."""
    import hashlib, time, h5py
    names = ("t011_counts.npy", "t011_total_counts.npy", "t011_annotation.json", "t011_meta.json")
    if cache_dir and all(os.path.isfile(os.path.join(cache_dir, n)) for n in names):
        meta = json.load(open(os.path.join(cache_dir, names[3])))
        assert meta["ids"] == T011_IDS, "cached extract was made with a different id list"
        print("mosquito cord: reusing the extract in", cache_dir, "(raw_data sha256 %s)" % meta["raw_sha256"])
        return (np.load(os.path.join(cache_dir, names[0])), np.load(os.path.join(cache_dir, names[1])),
                np.array(json.load(open(os.path.join(cache_dir, names[2]))), dtype=object))
    remote = src.startswith("https://")
    if not remote and not (os.path.isfile(src) and os.path.getsize(src) > 0):
        print("WARNING: mosquito cord not rebuilt:", src, "missing or 0-byte (a 0-byte Dropbox placeholder does not",
              "count); pass --mosquito-cord-h5ad", T011_URL, "to stream the public file (~2 min, nothing large stored);",
              "falling back to the handoff/ replay if present"); return None
    fo = io.BufferedReader(_HTTPRange(src, T011_SIZE), buffer_size=1 << 20) if remote else open(src, "rb")
    try:
        with h5py.File(fo, "r") as f:     # closed explicitly: h5py over a python file object can segfault at exit
            var = f["var"]
            genes = [g.decode() if isinstance(g, bytes) else str(g) for g in var[var.attrs.get("_index", "_index")][:]]
            tot = f["obs"]["total_counts"][:].astype(float)
            ann = _h5_obs_column(f["obs"], "annotation")
            L = f["layers"]["raw_data"]
            assert L.chunks is None and L.compression is None, "raw_data is not contiguous: cannot read it by offset"
            off, (n_cells, n_genes), dtype = L.id.get_offset(), L.shape, L.dtype
    finally:
        fo.close()
    pos = {g: i for i, g in enumerate(genes)}
    missing = [a for a in T011_IDS if a not in pos]
    assert not missing, ("ids not in t011", missing)
    assert n_genes == len(genes) and n_cells == len(tot) == len(ann), ("shape", n_cells, n_genes, len(tot), len(ann))
    cols = [pos[a] for a in T011_IDS]
    row, blk = n_genes * dtype.itemsize, 2500
    out = np.zeros((n_cells, len(cols)), dtype=np.int64)
    row_sum = np.zeros(n_cells)
    sha, t0 = hashlib.sha256(), time.time()
    fh = None if remote else open(src, "rb")
    try:
        for s in range(0, n_cells, blk):
            e = min(s + blk, n_cells)
            if remote:
                raw = _range_get(src, off + s * row, off + e * row - 1)
            else:
                fh.seek(off + s * row); raw = fh.read((e - s) * row)
                assert len(raw) == (e - s) * row, "truncated h5ad"
            sha.update(raw)
            arr = np.frombuffer(raw, dtype=dtype).reshape(e - s, n_genes)
            x = arr[:, cols]
            assert np.all(x == np.round(x)) and np.all(x >= 0), "raw_data is not integer counts"
            out[s:e] = x.astype(np.int64); row_sum[s:e] = arr.sum(1, dtype=np.float64)
            print("  mosquito cord rows %6d-%6d  %.0fs" % (s, e, time.time() - t0), flush=True)
    finally:
        if fh is not None:
            fh.close()
    digest = sha.hexdigest()
    print("mosquito cord: raw_data %d x %d %s at offset %d, sha256 %s; obs total_counts equals the raw_data row sum "
          "in %d of %d cells (max |diff| %.3g)" % (n_cells, n_genes, dtype, off, digest,
                                                   int((np.abs(row_sum - tot) < 0.5).sum()), n_cells,
                                                   float(np.abs(row_sum - tot).max())))
    if cache_dir:
        os.makedirs(cache_dir, exist_ok=True)
        np.save(os.path.join(cache_dir, names[0]), out); np.save(os.path.join(cache_dir, names[1]), tot)
        json.dump([str(x) for x in ann], open(os.path.join(cache_dir, names[2]), "w"))
        json.dump(dict(src=src, raw_sha256=digest, offset=int(off), shape=[int(n_cells), int(n_genes)], ids=T011_IDS),
                  open(os.path.join(cache_dir, names[3]), "w"))
    return out, tot, ann


def mosquito_cord_from_counts(counts, tot, ann, seed):
    """Pooled detections per cell at TARGET UMI, replaying session cells 2559, 2572, 2597 and 2599 (frame 3679e900,
    2026-09-30) on ONE default_rng(seed). Depth p = min(TARGET / obs total_counts, 1); every draw is a binomial over ALL
    17,610 cells; a label counts once if any of its ids keeps >= 1 UMI. Draw order: (1) each T011_PEP label, sorted by
    python's sort, id by id (the peptide detections); (2) each T011_MACH label (cell 2559's `any machinery`, discarded);
    (3) futsch, VGlut three times over (cell 2572, discarded); (4) every T011_PEP id in T011_PEP order (cell 2597's
    peptide UMI, discarded); (5) each T011_MACH label (cell 2599: the machinery detections). Pooled = (1) + (5), kept for
    cells that are neurons (obs annotation starts with "Neuron") with total_counts >= TARGET, in obs order."""
    col = {a: j for j, a in enumerate(T011_IDS)}
    rng = np.random.default_rng(seed)
    p = np.minimum(TARGET / np.maximum(tot, 1), 1.0)

    def det(ids):
        m = np.zeros(len(tot), bool)
        for a in ids:
            m |= rng.binomial(counts[:, col[a]], p) > 0
        return m
    pep = dict(T011_PEP)
    pep_det = np.vstack([det(pep[k]) for k in sorted(pep)])                     # (1)
    for _, ids in T011_MACH:                                                    # (2)
        det(ids)
    for _ in range(3):                                                          # (3)
        det(T011_MOTOR["futsch"]); det(T011_MOTOR["VGlut"])
    for _, ids in T011_PEP:                                                     # (4)
        for a in ids:
            rng.binomial(counts[:, col[a]], p)
    mach_det = np.vstack([det(ids) for _, ids in T011_MACH])                    # (5)
    keep = (tot >= TARGET) & np.array([str(x).startswith("Neuron") for x in ann])
    return (pep_det.sum(0) + mach_det.sum(0))[keep]


def mosquito_cord_handoff(handoff):
    """Fallback: the same replay from the session's gitignored handoff/ intermediates (not in a public checkout)."""
    fs = [os.path.join(handoff, x) for x in ("t011_cols.npy", "t011_cols_meta.json", "t011_obs.json", "t011_layout.json")]
    if not all(os.path.exists(x) for x in fs):
        print("WARNING: mosquito cord not replayed: handoff intermediates missing in", handoff); return None
    T = np.load(fs[0]); meta = json.load(open(fs[1])); obs = json.load(open(fs[2])); genes = json.load(open(fs[3]))["genes"]
    ids = [genes[c] for c in meta["cols"]]
    counts = np.zeros((T.shape[0], len(T011_IDS)), dtype=np.int64)
    for j, a in enumerate(T011_IDS):
        counts[:, j] = T[:, ids.index(a)]
    return counts, np.array(obs["total_counts"], float), np.array(obs["annotation"], dtype=object)


def pre_prune_table(path):
    r = subprocess.run(["git", "-C", REPO, "show", f"{PRE_PRUNE}:{path}"], capture_output=True, text=True)
    if r.returncode != 0:
        print(f"WARNING: {path} not readable from {PRE_PRUNE} ({r.stderr.strip()[:120]})"); return None
    return pd.read_csv(io.StringIO(r.stdout))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--handoff", default=os.path.join(REPO, "handoff"))
    ap.add_argument("--cord-raw-dir", default=dcv_path("cachero_root", os.path.join(dcv_path("singlecell_root", ""),
                                                                                   "cachero_2026_et_al")),
                    help="dir holding VNC.neurons.loom (Zenodo 19051788); default: cachero_root, else "
                         "<singlecell_root>/cachero_2026_et_al, the folder fetch_single_cell_atlases.py writes")
    ap.add_argument("--optic-raw-dir", default=os.path.join(dcv_path("singlecell_root", ""),
                                                            "GSE156455_kurmangaliyev_2020_et_al"))
    ap.add_argument("--embryo-raw-dir", default=os.path.join(dcv_path("singlecell_root", ""),
                                                             "GSE202987_seroka_2022_et_al"))
    ap.add_argument("--larva-raw-dir", default=os.path.join(dcv_path("singlecell_root", ""),
                                                            "GSE135810_cocanougher_2020_et_al"))
    ap.add_argument("--allen-raw-dir", default=dcv_path("allen_root", os.path.join(dcv_path("singlecell_root", ""),
                                                                                  "GSE296540_allen_2026_et_al")))
    ap.add_argument("--ant-raw-dir", default=os.path.join(dcv_path("singlecell_root", ""), "Ant_bee_single_cell_RNA"))
    ap.add_argument("--bee-raw-dir", default=None, help="dir holding Amel.rds; default: --ant-raw-dir (same deposit)")
    ap.add_argument("--bee-cache", default=None,
                    help="keep (and reuse) the bee R step's small outputs here; default: a temp dir, deleted")
    ap.add_argument("--ant-cache", default=None,
                    help="keep (and reuse) the ant R step's small outputs here; default: a temp dir, deleted")
    ap.add_argument("--allen-cache", default=None,
                    help="keep (and reuse) the Allen R step's small outputs here; default: a temp dir, deleted")
    ap.add_argument("--spider-raw-dir", default=os.path.join(dcv_path("singlecell_root", ""), "GSE241696_Jin_et_al_2023"),
                    help="dir holding %s (the authors' Seurat object)" % SPIDER_GZ)
    ap.add_argument("--spider-cache", default=None,
                    help="keep (and reuse) the spider R step's small outputs here; default: a temp dir, deleted")
    ap.add_argument("--spider-xlsx", default=None,
                    help="the authors' public annotation (%s); if given, re-derive the spider pool and check it" % SPIDER_XLSX_URL)
    ap.add_argument("--mosquito-h5ad", default=None,
                    help="local t010.h5ad, or its public URL %s to stream the raw_data layer (~13 min); default: "
                         "<singlecell_root>/Goldman_etal_2025_aedes_scRNA/t010.h5ad if it is a real file, else the URL "
                         "(unless --no-stream)" % MOSQ_URL)
    ap.add_argument("--mosquito-cache", default=None,
                    help="keep (and reuse) the mosquito brain extract (14 MB) here; default: not kept")
    ap.add_argument("--mosquito-cord-h5ad", default=None,
                    help="local t011.h5ad, or its public URL %s to stream the raw_data layer (~2 min); default as "
                         "--mosquito-h5ad" % T011_URL)
    ap.add_argument("--no-stream", action="store_true",
                    help="never stream the mosquito h5ads from UCSC when no local copy exists (the arms then fall back)")
    ap.add_argument("--mosquito-cord-cache", default=None,
                    help="keep (and reuse) the mosquito cord extract (3 MB) here; default: not kept")
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--allow-partial", action="store_true",
                    help="exit 0 even when some arms are assembly-only or carried over (they still print a WARNING)")
    a = ap.parse_args()
    committed = pd.read_csv(OUT)
    for opt, fname, url in (("mosquito_h5ad", MOSQ_H5AD, MOSQ_URL), ("mosquito_cord_h5ad", T011_H5AD, T011_URL)):
        if getattr(a, opt) is None:
            local = os.path.join(dcv_path("singlecell_root", ""), "Goldman_etal_2025_aedes_scRNA", fname)
            real = os.path.isfile(local) and os.path.getsize(local) > 0
            setattr(a, opt, local if real or a.no_stream else url)
            if not real and not a.no_stream:
                print("NOTE: no local %s at %s; streaming the public file %s by byte range" % (fname, local, url))

    vectors, pmfs, how = {}, {}, {}
    pooled = {}   # arm -> number of genes the rebuild actually pooled (checked against ARMS below, not copied from it)
    cv = cord_pool(a.cord_raw_dir)
    if cv is not None:
        lab = "fly nerve cord (Cachero)"
        vectors[lab], pooled[lab] = cv; how[lab] = "rebuilt from public loom (Zenodo 19051788)"
    tolerance, seed_of = {}, {}   # arm -> TV tolerance from sampling noise; arms absent here must match to 1e-12
    oc = optic_counts(a.optic_raw_dir)
    if oc is not None:
        lab = "fly optic, pupal (Kurm.)"
        pooled[lab] = oc[0].shape[1]
        vectors[lab] = optic_pool(*oc, seed=OPTIC_SEED); how[lab] = "rebuilt from public GEO GSE156455 (seed %d)" % OPTIC_SEED
        tolerance[lab] = noise_tolerance(lab, lambda s: optic_pool(*oc, seed=s), committed); seed_of[lab] = OPTIC_SEED
    ec = embryo_counts(a.embryo_raw_dir)
    if ec is not None:
        lab = "fly embryo (Seroka)"
        sizes = {c.shape[0] for c, _ in ec}
        pooled[lab] = sizes.pop() if len(sizes) == 1 else -1    # -1: the stages pooled different gene sets
        vectors[lab] = embryo_pool(ec, EMBRYO_SEED)
        how[lab] = "rebuilt from public GEO GSE202987 (seed %d per stage)" % EMBRYO_SEED
        tolerance[lab] = noise_tolerance(lab, lambda s: embryo_pool(ec, s), committed); seed_of[lab] = EMBRYO_SEED
        f = os.path.join(a.handoff, "pool_embryo.npy")
        if os.path.exists(f):
            print("embryo rebuild equals handoff/pool_embryo.npy element for element:", np.array_equal(vectors[lab], np.load(f)))
    lc = larva_counts(a.larva_raw_dir)
    if lc is not None:
        lab = "fly larva (Cocanougher)"
        sizes = {c.shape[0] for c, _ in lc}
        pooled[lab] = sizes.pop() if len(sizes) == 1 else -1    # -1: the samples pooled different gene sets
        vectors[lab] = embryo_pool(lc, LARVA_SEED)   # same rule: a fresh default_rng(seed) per sample, concatenated
        how[lab] = "rebuilt from public GEO GSE135810 (seed %d per sample)" % LARVA_SEED
        tolerance[lab] = noise_tolerance(lab, lambda s: embryo_pool(lc, s), committed); seed_of[lab] = LARVA_SEED
        f = os.path.join(a.handoff, "pool_larva.npy")
        if os.path.exists(f):
            print("larva rebuild equals handoff/pool_larva.npy element for element:", np.array_equal(vectors[lab], np.load(f)))
    ac = allen_counts(a.allen_raw_dir, a.allen_cache)
    if ac is not None:
        lab = "fly central brain (Allen 26)"
        counts, n_umi, pool_r = ac
        pooled[lab] = counts.shape[1]
        vectors[lab] = pool_r
        how[lab] = "rebuilt from the authors' Seurat object %s (R set.seed(%d))" % (ALLEN_RDS, ALLEN_SEED)
        tolerance[lab] = noise_tolerance(lab, lambda s: allen_pool(counts, n_umi, s), committed); seed_of[lab] = ALLEN_SEED
        old_pmf = committed[committed.arm == lab].pmf.values
        print("%s numpy check: default_rng(%d) instead of R's RNG gives TV %.3g against the committed pmf"
              % (lab, ALLEN_SEED, 0.5 * np.abs(pmf_of(allen_pool(counts, n_umi, ALLEN_SEED)) - old_pmf).sum()))
    nc = ant_counts(a.ant_raw_dir, a.ant_cache)
    if nc is not None:
        lab = "ant brain (Li)"
        counts, n_umi, pool_r = nc
        pooled[lab] = counts.shape[1]
        vectors[lab] = pool_r; how[lab] = "rebuilt from public figshare 16616353 Mpha.rds (R set.seed(%d))" % ANT_SEED
        tolerance[lab] = noise_tolerance(lab, lambda s: allen_pool(counts, n_umi, s), committed); seed_of[lab] = ANT_SEED
        old_pmf = committed[committed.arm == lab].pmf.values
        print("%s numpy check: default_rng(%d) instead of R's RNG gives TV %.3g against the committed pmf"
              % (lab, ANT_SEED, 0.5 * np.abs(pmf_of(allen_pool(counts, n_umi, ANT_SEED)) - old_pmf).sum()))
    bee_check_picks(a.handoff)
    bc = bee_counts(a.bee_raw_dir or a.ant_raw_dir, a.bee_cache)
    if bc is not None:
        lab = "honeybee brain (Li)"
        counts, n_umi, pool_r = bc
        pooled[lab] = counts.shape[1]
        vectors[lab] = pool_r; how[lab] = "rebuilt from public figshare 16616353 Amel.rds (R set.seed(%d))" % BEE_SEED
        tolerance[lab] = noise_tolerance(lab, lambda s: allen_pool(counts, n_umi, s), committed); seed_of[lab] = BEE_SEED
        old_pmf = committed[committed.arm == lab].pmf.values
        print("%s numpy check: default_rng(%d) instead of R's RNG gives TV %.3g against the committed pmf"
              % (lab, BEE_SEED, 0.5 * np.abs(pmf_of(allen_pool(counts, n_umi, BEE_SEED)) - old_pmf).sum()))
    if a.spider_xlsx:
        spider_check_ids(a.spider_xlsx)
    sc = spider_counts(a.spider_raw_dir, a.spider_cache)
    if sc is not None:
        lab = "spider brain (Jin)"
        counts, n_umi, pool_r = sc
        pooled[lab] = counts.shape[1]
        vectors[lab] = pool_r; how[lab] = "rebuilt from the authors' Seurat object %s (R set.seed(%d))" % (SPIDER_GZ, SPIDER_SEED)
        tolerance[lab] = noise_tolerance(lab, lambda s: allen_pool(counts, n_umi, s), committed); seed_of[lab] = SPIDER_SEED
        old_pmf = committed[committed.arm == lab].pmf.values
        print("%s numpy check: default_rng(%d) instead of R's RNG gives TV %.3g against the committed pmf"
              % (lab, SPIDER_SEED, 0.5 * np.abs(pmf_of(allen_pool(counts, n_umi, SPIDER_SEED)) - old_pmf).sum()))
    mc = mosquito_brain_counts(a.mosquito_h5ad, a.mosquito_cache)
    if mc is not None:
        lab = "mosquito brain (t010)"
        pooled[lab] = len(dict.fromkeys(l for l, _ in MOSQ_POOL))   # every id is asserted present in t010 by the extract
        vectors[lab] = mosquito_brain_from_counts(*mc, MOSQ_SEED)
        how[lab] = "rebuilt from public UCSC Cell Browser mosquito t010.h5ad (seed %d)" % MOSQ_SEED
        tolerance[lab] = noise_tolerance(lab, lambda s: mosquito_brain_from_counts(*mc, s), committed); seed_of[lab] = MOSQ_SEED
        f = os.path.join(a.handoff, "t010_pool_cols.npy")
        if os.path.exists(f):
            v = mosquito_brain_pool(a.handoff)
            print("mosquito brain rebuild equals the handoff/ replay element for element:", np.array_equal(vectors[lab], v))
    else:
        v = mosquito_brain_pool(a.handoff)
        if v is not None: vectors["mosquito brain (t010)"] = v; how["mosquito brain (t010)"] = "replayed from handoff/"
    tc = mosquito_cord_counts(a.mosquito_cord_h5ad, a.mosquito_cord_cache)
    lab = "mosquito cord (t011)"
    if tc is not None:
        pooled[lab] = len(T011_PEP) + len(T011_MACH)              # every id is asserted present in t011 by the extract
        vectors[lab] = mosquito_cord_from_counts(*tc, T011_SEED)
        how[lab] = "rebuilt from public UCSC Cell Browser mosquito t011.h5ad (seed %d)" % T011_SEED
        tolerance[lab] = noise_tolerance(lab, lambda s: mosquito_cord_from_counts(*tc, s), committed); seed_of[lab] = T011_SEED
        hc = mosquito_cord_handoff(a.handoff) if os.path.exists(os.path.join(a.handoff, "t011_cols.npy")) else None
        if hc is not None:
            print("mosquito cord extract equals handoff/t011_cols.npy:", np.array_equal(tc[0], hc[0]),
                  "| total_counts:", np.array_equal(tc[1], hc[1]), "| annotation:", np.array_equal(tc[2], hc[2]))
    else:
        hc = mosquito_cord_handoff(a.handoff)
        if hc is not None: vectors[lab] = mosquito_cord_from_counts(*hc, T011_SEED); how[lab] = "replayed from handoff/"
    for lab, fn in [("fly embryo (Seroka)", "pool_embryo.npy"), ("fly larva (Cocanougher)", "pool_larva.npy")]:
        f = os.path.join(a.handoff, fn)
        if lab not in vectors and os.path.exists(f): vectors[lab] = np.load(f); how[lab] = "assembled from handoff/" + fn
    for lab, path in PMF_TABLES.items():
        if lab in vectors:
            continue
        t = pre_prune_table(path)
        if t is not None:
            # n_cells comes from the table itself, so the n check below is a real comparison, not the
            # committed file against itself (review 2026-11-19). These tables are same-vintage session
            # intermediates with no producer: an agreement here checks reshaping only, not the atlas.
            pmfs[lab] = (t.pmf.values, int(t.n_cells.iloc[0])); how[lab] = f"assembled from {PRE_PRUNE}:{path}"

    rows, differs, not_raw = [], [], []
    independent = {lab for lab, h in how.items() if h.startswith("rebuilt from public")}  # arms rebuilt from a public raw input
    for lab, group, pool in ARMS:
        old = committed[committed.arm == lab]
        if lab in vectors:
            v = vectors[lab]; pmf = pmf_of(v)
            n, med, mean = len(v), float(np.median(v)), round(float(np.mean(v)), 2)
        elif lab in pmfs:
            pmf, n = pmfs[lab]; med = float(np.searchsorted(np.cumsum(pmf), 0.5)); mean = np.nan
        else:
            print(f"WARNING: {lab:30s} NOT REBUILT: committed rows carried over")
            rows.append(old); not_raw.append(lab); continue
        n_pool = pooled.get(lab)   # None: assembled from a session table or handoff/, the pool cannot be counted
        new = pd.DataFrame(dict(arm=lab, group=group, pool_genes=pool if n_pool is None else n_pool, n_cells=n, k=KS,
                                pmf=pmf, median=med, mean=mean if not np.isnan(mean) else old["mean"].iloc[0],
                                depth_umi=TARGET))
        d = float(np.abs(new.pmf.values - old.pmf.values).max())
        tv = 0.5 * float(np.abs(new.pmf.values - old.pmf.values).sum())
        exact = d < 1e-12 and med == float(old["median"].iloc[0])
        pool_ok = n_pool is None or n_pool == pool
        if not pool_ok:
            print(f"WARNING: {lab}: the rebuild pooled {n_pool} genes, the arm's pool is {pool} (ARMS); "
                  "the panel or an atlas changed: this arm FAILS whatever its TV")
        same = (n == int(old.n_cells.iloc[0])) and pool_ok
        if lab in tolerance:   # primary check: exact replay; fallback (another numpy/R RNG stream): TV inside seed noise
            same = same and (exact or tv < tolerance[lab])
            verdict = ("EXACT REPLAY" if exact else
                       f"NOT EXACT, TV {tv:.3g} {'inside' if tv < tolerance[lab] else 'OUTSIDE'} the seed-noise "
                       f"tolerance {tolerance[lab]:.3g} (the tolerance cannot see a missing rare gene; the pool check does)")
            print(f"{lab:30s} seed {seed_of[lab]}: {verdict}")
        else:
            same = same and exact
        if not same:
            differs.append(lab)
        if lab not in independent:
            not_raw.append(lab)
        print(f"{lab:30s} {how[lab]}: n_cells {n} (committed {int(old.n_cells.iloc[0])}), pooled genes "
              f"{'not counted' if n_pool is None else n_pool} (ARMS {pool}), median {med:g} "
              f"(committed {float(old['median'].iloc[0]):g}), max |diff| pmf {d:.2g}, mean {mean} "
              f"(committed {old['mean'].iloc[0]}) -> {'MATCH' if same else 'DIFFERS'}"
              f"{'' if lab in independent else ' [REBUILT FROM THE AUTHORS OBJECT: not a public file]' if how[lab].startswith('rebuilt from the authors') else ' [ASSEMBLY ONLY: input is a session intermediate, not a public atlas]'}")
        rows.append(new)
    out = pd.concat(rows, ignore_index=True)
    print("arms rebuilt from a PUBLIC raw input:", sorted(independent & set(vectors)))
    if not_raw:
        print("WARNING: %d of %d arms were NOT rebuilt from a public raw input (assembly-only, the authors' non-public "
              "object, or committed rows carried over): %s. --write keeps those values without regenerating them."
              % (len(not_raw), len(ARMS), "; ".join(not_raw)))
    if differs:
        print("WARNING: %d arm(s) DIFFER from the committed rows: %s" % (len(differs), "; ".join(differs)))
    if a.write:
        out.to_csv(OUT, index=False); print("overwrote", OUT, "(carried-over arms keep their committed rows)")
    else:
        print("not written (pass --write)")
    # exit status (a fallback must fail loudly): 1 = an arm differs, 2 = an arm not rebuilt from a public
    # raw input (unless --allow-partial), 0 = every arm rebuilt from a public input and matching
    return 1 if differs else 2 if (not_raw and not a.allow_partial) else 0


if __name__ == "__main__":
    sys.exit(main())
