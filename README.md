# Lab: Single-Cell Case Studies, Student Worksheet

# Case 1: Single-Cell vs. Single-Nucleus RNA-seq

## Overview

Single-cell RNA-seq starts by breaking a tissue into individual cells.
Single-nucleus RNA-seq instead isolates nuclei, often from frozen tissue,
without dissociating whole cells. Single-nucleus protocols are often said to
have several advantages over single-cell protocols, especially for solid
tissues such as kidney or brain.

In this case, you will test those claims yourself. You are given four datasets
from adult mouse kidney. One was generated with a single-cell protocol and
three with single-nucleus protocols. The datasets are labelled only as
**Dataset A, B, C and D**.

You are given a processed Seurat object with all four datasets, quality
metrics and cell-type labels. Your job is to make figures that show whether
each claim holds in this data.

## What you are given

- `case1/kidney_sc_sn.rds`: a Seurat object containing all four datasets
  - `orig.ident`: the dataset (A, B, C or D)
  - `cell_type`: cell-type labels from the original study
  - QC metrics: `nCount_RNA`, `nFeature_RNA`, `percent.mt`
  - Normalized data, PCA, clusters and UMAP
- `case1/seurat_analysis.Rmd`: code to load the object, with sections for each
  claim

Cell-type labels in `cell_type`:

- CD-PC, collecting duct principal cell
- CNT, connecting tubule
- DCT, distal convoluted tubule
- EC, endothelial cell
- IC-A, intercalated cell type A
- IC-B, intercalated cell type B
- LH(AL), loop of Henle, ascending limb
- LH(DL), loop of Henle, descending limb
- MØ, macrophage
- MC, mesangial cell
- Pod, podocyte
- PT(S1-S2) and PT(S3), proximal tubule segments

You can use any code you like. These functions will cover almost everything:
`VlnPlot()`, `FeatureScatter()`, `FeaturePlot()`, `DotPlot()`,
`AddModuleScore()`, `table()` and `prop.table()`.

## The claims

Single-nucleus RNA-seq is often said to:

1. **Detect a comparable number of genes** to single-cell RNA-seq, once intronic
   reads are counted.
2. **Contain fewer mitochondrial transcripts.**
3. **Avoid the stress response caused by dissociating tissue into single cells.**
4. **Recover cell types that are hard to dissociate,** which single-cell
   protocols under-sample.

## What to do

Work through the claims in order. For each one, **make at least one plot that
backs up your answer**, and write one or two sentences on what it shows.

### Claim 1: Genes detected

**Make a plot** comparing genes detected and total counts across the four
datasets.

- Do all the datasets show a comparable number of genes detected? Are there
  any noticeable differences between any of the four?

Generally most datasets have comparable amounts of both genes and counts
detected per barcode / cell. We did not remove the mitochondrial genes
or their counts from the scRNAseq dataset so its counts may not be
exactly comparable to the snRNAseq datasets. 

### Claim 2: Mitochondrial transcripts

**Make a plot** comparing the mitochondrial percentage across the four
datasets.

- Which dataset do you think is the single-cell dataset?

Anecdotally, it's B just due to the range of mitochondrial gene expression
across the cells. snRNAseq datasets show much lower rates of mitochondrial
gene expression.

- What would a 20% mitochondrial cutoff do to each dataset? Use your plot to
  answer.

Based on the plot, no cells would be removed from the single nucleus experiments.
This could be calculated exactly, but a mito filter of 20% would remove a large
fraction (40-50%) of the cells / barcodes from the scRNAseq experiment.
  
- What would a high mitochondrial percentage mean in a single-nucleus
  experiment? How does this change how we approach QC for snRNA-seq datasets?

snRNAseq experiments should not have high expression of mitochondrial genes
in barcodes / nuclei. Elevated levels may indicate that mitochondria were not
stripped off the nuclear membrane or potentially ambient contamination. Levels
of mitochondrial gene expression per cell / barcode should be filtered fairly
aggressively in snRNAseq experiments (<5%, based off the distribution, etc.)

### Claim 3: Dissociation stress

These are a sampling of stress genes for you to use.

```r
stress_genes <- c("Fos", "Fosb", "Jun", "Junb", "Egr1", "Atf3", "Ier2", "Ier3",
                  "Dusp1", "Zfp36", "Nr4a1", "Socs3", "Hspa1a", "Hspa1b", "Hspa8")
```

**Make a plot** comparing stress across the different datasets.

- Is the stress signal higher in the single-cell dataset?

Yes, in particular, Fos activation is much higher in the scRNAseq. There does
appear to be some expression of the other cell stress markers but it's expression
is much more pronounced and on average higher for the scRNAseq dataset. 



- Is it spread across all cell types, or concentrated in some?

A few cells show very specific stimulus (Junb in LH(DL) cells), but most show
at least some expreession of at least 1-2 of the core markers. IC-A cells also show
a large amount of expression of Fos. 

### Claim 4: Cell-type recovery

**Make a plot** comparing the proportion of each cell type across the four
datasets.

- Which cell types differ most between the single-cell and single-nucleus
  datasets? Point to your plot.

Podocytes. 

- Choose one cell type that differs drastically between snRNA-seq and
  scRNA-seq. Find one published paper that explains why that cell type might
  be recovered differently by the two approaches. In one or two sentences,
  describe the mechanism, and say whether it fits what you see in your plot.

https://pmc.ncbi.nlm.nih.gov/articles/PMC6317600/

Podocytes are difficult to dissociate due to their unique structure, and the 
large amount of extracellular matrix surrounding them, which often requires
very harsh conditions that often also break the cells.

# Case 2: Whole Blood Leukocytes

## Overview

You will look at a single-cell RNA-seq sample of white blood cells from a
healthy donor. The cells were prepared by lysing the red blood cells in whole
blood, so the sample should contain all of the donor's circulating leukocytes.

The sample was processed twice with Cell Ranger, and you are given a complete
Seurat analysis of each run. You can run the code or use the HTML report, and
you may change or add any code you think is appropriate.

You will receive:

- The Cell Ranger command and web summary for each run
- `case2/default/seurat_analysis.Rmd`: the analysis of the run with default settings
- `case2/re-run/seurat_analysis.Rmd`: the analysis of the run with changed settings

## Decision log

Record the choices made in each run, from the Cell Ranger commands and the two
analyses.

## Decision log

Record the choices made in each run, from the Cell Ranger commands and the two
analyses.

| Choice | Default run | Re-run | Where the value came from |
| --- | --- | --- | --- |
| Cell calling (Cell Ranger) | Cell Ranger's default cell caller | `--force-cells 8000` | Default; re-run: reasoning (the default appeared to miss low-UMI cells) |
| Intronic reads counted? | No | Yes (`--include-introns`) | Reasoning |
| Minimum genes per cell | > 100 | > 100 | Reasoning (permissive, to keep low-RNA cells such as neutrophils) |
| Maximum counts per cell | < 40,000 | < 40,000 | Reasoning (permissive) |
| Mitochondrial cutoff | < 25% | None | Default run: reasoning (permissive); re-run: removed |
| Normalization | LogNormalize, scale factor 10,000; 2,000 variable genes | Same | Default (Seurat tutorial) |
| Number of PCs | 50 | 50 | Reasoning (from the elbow plot) |
| Clustering resolution | Seurat default (0.8) | Same | Default |
| Annotation method and reference | SingleR, MonacoImmuneData, broad labels (`label.main`) | Same, plus fine labels (`label.fine`) | Reference chosen for immune cells |

After Part 3: which choice had the largest effect on the cell types you found? Why?

## Part 1: The default run

Read through `case2/default/seurat_analysis.Rmd`.

1. What should this sample contain?

Neutrophils, T cells, Monocytes, Dendritic Cells, B cells, basophils

2. Which population is missing or badly depleted in the default run?

Neutrophils

3. List what you think is the most likely step to have caused this population
   to be missing or depleted, and how you would prove it.

Cell calling is the only step changed between the two runs. 

## Part 2: Test your candidates

Use the evidence you have: the two Cell Ranger commands and web summaries, the
QC plots and filter in the default run, and the labels available in the
SingleR reference.

1. Compare the two Cell Ranger `web_summary.html` files. What differs between
   the runs?

The force-cells command which forces the caller to produce X amount of cells.
Without this call, the cell caller uses its algorithm to decide what is an
empty barcode and removes them automatically. 

2. Look at the barcode rank ("knee") plot in each web summary. Where did each
   run draw the line between cells and background?

The force cells is much "farther" down the plot so it is accepting more cells
that have less UMI counts. 

## Part 3: The re-run

Read through `case2/re-run/seurat_analysis.Rmd`.

Fill in the composition of each run, using the SingleR labels:

| Cell type | Default run | Re-run |
| --- | --- | --- |
| Neutrophils | 210 | 3587 |
| T cells | ~300  | ~300  |
| B cells | 37 | 37 |
| NK cells | 32 | 33  |
| Monocytes | 248 | 247 |
| Other |  |  |

1. Is the missing population back? How does the composition compare with what
   you expected?

Neutrophils now dominate the population of cells in terms of proportion. This is
much more in line with biological expectations.


2. **Why are there more cells with high or variable mitochondrial percentage in
   the re-run than in the default run?**

We forced the caller to include barcodes / cells that had potentially lower UMI
counts. 

3. What changed in the processing to cause this?

We likely did two things: recovered some neutrophils, and also included some broken
cell events / barcodes that have high MT percentage. 

## Part 4: The neutrophil subclusters

The neutrophils form more than one cluster. Use the marker table, the marker
heatmap, QC plots, and the singleR labels to decide what each cluster is.

A recent study reports that neutrophils can be split into mature (high
*FCGR3B*, *CXCR1*, *CXCR2* and *MME*) and immature subsets, and that *CEACAM8*
(CD66b), despite being widely used as a general neutrophil marker, is expressed
only by immature neutrophils.
(https://www.nature.com/articles/s41590-026-02671-8)

1. What do you think each neutrophil cluster represents? Besides marker genes,
  how else could you attempt to distinguish between the separate neutrophil clusters?

0 is potentially an artifact due to high mt% along with low unique numbers of genes.
It does express one of the classical neutrophil markers FCGR3B, but lacks expression
of the others. 

1, 2, 3 seem to be neutrophils in different stages (could do pseudotime or RNA velocity)
Could also comb much more thoroughly through marker genes of distinct stages. They
all express the canonical markers of neutrophils. 

6 represent immature neutrophils (CEACAM8). We could probably also look for
mki67 and stmn1 expression to see if they are profilerating. 


2. Which clusters reflect biology, and which reflect cell quality? What is your
   evidence for each?
   
0 may be an artifact. I'm confidenct in 1,2,3, and 6. 

3. Does this sample contain immature neutrophils? Show the evidence. If it
   does, roughly how many are there, and are they a separate cluster or
   scattered within others?

Yes based on very strong expression of CEACAM8 in cluster 6. It is a very
small amount of cells (<100). They cluster together with the other neutrophil
populations. 

## Part 5: How much should you trust the labels?

In the last section of `case2/re-run/seurat_analysis.Rmd`, SingleR is run
again with the reference's fine labels.

1. What does SingleR call most of the neutrophils? How many labels does it use
   in total?

~30 total labels and it calls all the neutrophils (low-density neutrophils)


2. **Do you trust the fine labels?** Support your answer with one plot or table.
   Consider how the reference cells were collected, and how this sample was
   prepared.

Given the size of our dataset, we probably would not trust these fine labels
without individually inspecting each one. If we wanted to build confidence in them,
we'd need to find some of their unique marker genes, visualize them, and show that
our populations also have these differences. 

Many of the fine labels only contain less than 10 cells and so while it's possible
these finer labels are accurate, we would really need to inspect these cells closely. In general, we may not have the most confidence just due to the small size
of the dataset. We expect many of these more specific subtypes to likely be present
at low levels and if we only profiled a few thousand cells, just by intuition, we
probably don't expect to have enough sampling to see some of these. 

## If you finish early

- Run SingleR with a different reference, such as
  `celldex::HumanPrimaryCellAtlasData()`. Do the neutrophil labels change?
- Apply a standard 200-gene minimum to the re-run. How many of the recovered
  neutrophils would it remove?
- Use `plotScoreHeatmap()` and `pruned.labels`. Which cells did SingleR label
  with the least confidence?
