# Literature marker panels across the human eye atlas

Each dataset was tested with a panel chosen for its tissue and subset from primary human ocular studies and atlas preprints. The 28 per-file queries used 95 different genes. Two assay-matched pairs share their biological controls, giving 26 distinct panels. Every gene–phenotype assignment, source publication, evidence note, dataset version and observed group-level measurement is available in the [149-row evidence table](eye-markers.tsv). Runtime and numerical controls for the common 47-marker panel are in the [cross-atlas benchmark](human-eye-atlas.md).

Among the 137 gene–phenotype assignments with an exact atlas label and multiple groups in the ranking, 112 ranked first by pooled CP10k and had detectable raw counts. Some markers identify a lineage shared by multiple subtypes. A marker already used to name a cluster is a positive control, and rank one in a single-class file cannot establish specificity. Several source studies overlap the mirror. These are descriptive checks of a published annotation. The linked evidence notes identify preprints and cases where the published group is broader than the available labels.

All 28 datasets passed independent count and normalization checks for 72,897,413 marker–cell values. The largest absolute log-normalization difference was 0. A separate group calculation reproduced all reported detection, rank and donor fields for 4,954 marker–group combinations.

The 149 literature marker–phenotype associations include 141 exact atlas-label comparisons and 8 shared lineage controls. The expected group contained positive counts for 141 exact comparisons. It shared the highest pooled pseudobulk expression among two or more groups for 112 comparisons with detectable expression. The lineage controls span melanocyte states, RPE states, fibroblast states and two nonpigmented ciliary epithelial states. Single-lineage subsets can establish within-lineage expression but provide no cross-lineage rank.

## By anatomical region

| Region | Files | Exact / requested gene queries | Exact labels | Lineage controls | Matched with detection | Rank 1 with detection | Example marker and group | Cells positive | Median full workflow |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| RPE_choroid | 9 | 44/44 | 38 | 6 | 38 | 32 | BEST1 · RPE | 96.4% | 87.1 s |
| ocular_surface | 4 | 20/20 | 20 | 0 | 20 | 13 | KERA · Corneal Stromal Keratocytes | 87.5% | 180.4 s |
| optic_nerve | 5 | 25/25 | 25 | 0 | 25 | 20 | GFAP · Astrocyte | 80.5% | 81.8 s |
| retina | 8 | 49/49 | 49 | 0 | 49 | 41 | RHO · Rod | 93.0% | 132.2 s |
| trabecular_meshwork_ciliary_body | 2 | 11/11 | 9 | 2 | 9 | 6 | ANGPTL7 · JCT | 49.5% | 97.8 s |

In the Schwann-cell subset, MPZ was detected in 70.8% of myelinating cells across 19 eligible donors and ranked first of five groups by pooled CP10k. NGFR ranked second in the expected nonmyelinating group and first in the repair-like group. [Human choroid study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10162434/)

In the ocular-surface epithelial subset, KRT15 was detected in 96.7% of cells annotated as basal limbal stem/progenitor cells and ranked first among ten epithelial annotations. [Human corneal epithelial study](https://www.nature.com/articles/s41467-023-44471-w)

## By dataset

The tissue example comes from the largest file in that region. The dataset representative is the first cited marker with an exact matching annotation in the panel’s input order. Where the source phenotype lacks an exact atlas label, the table identifies the highest observed cell type separately. Ranks compare pooled pseudobulk counts per 10,000 within the matched grouping level. Donor support counts donors contributing at least ten cells to the group.

| Dataset | Source cohort | Marker panel | Exact / requested | Exact labels / lineage controls | Representative marker and group | Cells positive | Eligible donors | Rank | Validation |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [5ed90bc0](https://cellxgene.cziscience.com/e/5ed90bc0-12f3-4354-b314-0ce0dbb96458.cxg/) | RPE_choroid, scRNA-seq, collection-wide | RPE65, TYR, CA4, TAGLN, CD79A | 5/5 | 5/0 | RPE65 · RPE | 98.2% | 19 | 2/27 | Passed |
| [d45130d1](https://cellxgene.cziscience.com/e/d45130d1-5588-40f0-90f4-2a7f69312b97.cxg/) | RPE_choroid, snRNA-seq, Immune cells | BANK1, F13A1, KIT, CD79A, CD247 | 5/5 | 5/0 | BANK1 · B cells | 78.5% | 36 | 1/20 | Passed |
| [d994a2ce](https://cellxgene.cziscience.com/e/d994a2ce-e270-43ba-b9db-323a8fbed058.cxg/) | RPE_choroid, snRNA-seq, Melanocytes | TYR, MLANA, PAX3, PMEL | 4/4 | 0/4 | TYR · Melanocytes PDGFD+ (observed top) | 95.5% | 47 | — | Passed |
| [ea2943a9](https://cellxgene.cziscience.com/e/ea2943a9-f722-40ff-9189-2cfc23e9f36a.cxg/) | RPE_choroid, snRNA-seq, Schwann cells | MPZ, PRX, MBP, SCN7A, NGFR | 5/5 | 5/0 | MPZ · Schwann cells myelinating | 70.8% | 19 | 1/5 | Passed |
| [53d9dafe](https://cellxgene.cziscience.com/e/53d9dafe-deb9-40b2-8bb4-38774fc8fc02.cxg/) | RPE_choroid, snRNA-seq, all cells | F13A1, BANK1, HEY1, PLVAP, MPZ | 5/5 | 5/0 | F13A1 · Macrophages | 85.1% | 51 | 1/50 | Passed |
| [647f6028](https://cellxgene.cziscience.com/e/647f6028-4173-4188-9db6-f94e0a65e967.cxg/) | RPE_choroid, snRNA-seq, endothelial cells | CA4, PLVAP, HEY1, SEMA3G, ACKR1, MMRN1 | 6/6 | 6/0 | CA4 · Fenestrated capillary | 54.8% | 51 | 1/5 | Passed |
| [f28376c8](https://cellxgene.cziscience.com/e/f28376c8-2ca0-419f-8e22-543f71457eb3.cxg/) | RPE_choroid, snRNA-seq, retinal pigment epithelial cells | LGI1, TENM4, CST3, RPE65 | 4/4 | 3/1 | LGI1 · RPE_LGI1+ | 67.6% | 41 | 1/5 | Passed |
| [46f6fd9d](https://cellxgene.cziscience.com/e/46f6fd9d-1bef-4ac7-a26a-b074e105b475.cxg/) | RPE_choroid, snRNA-seq, stromal cells | PI16, ADAMTS2, CPM, TAGLN, FBLN1 | 5/5 | 4/1 | PI16 · Fibroblasts PI16+ | 43.3% | 44 | 1/15 | Passed |
| [1a9f3b38](https://cellxgene.cziscience.com/e/1a9f3b38-b86d-416d-bbdc-9058ad3ff42d.cxg/) | RPE_choroid, snRNA-seq, v1 | BEST1, MLANA, SCN7A, ACTA2, GJA5 | 5/5 | 5/0 | BEST1 · RPE | 96.4% | 50 | 2/36 | Passed |
| [61adb974](https://cellxgene.cziscience.com/e/61adb974-beea-432e-9b4f-677d9cb22ece.cxg/) | ocular_surface, scRNA-seq, all cells | KERA, KRT24, KRT12, SLC4A11, PROX1 | 5/5 | 5/0 | KERA · Corneal Stromal Keratocytes | 91.3% | 42 | 1/31 | Passed |
| [22875b17](https://cellxgene.cziscience.com/e/22875b17-dc4a-4870-8ca7-477a088ab898.cxg/) | ocular_surface, scRNA-seq, epithelial cells | KRT15, TP63, KRT24, KRT12, BCAS1 | 5/5 | 5/0 | KRT15 · Limbus_basal_LSC/LPC | 96.7% | 40 | 1/10 | Passed |
| [8ef06ea4](https://cellxgene.cziscience.com/e/8ef06ea4-8d0f-4303-a652-7d4604402b1f.cxg/) | ocular_surface, scRNA-seq, fetal data included | KERA, LUM, KRT13, KRT7, FLT4 | 5/5 | 5/0 | KERA · Corneal Stromal Keratocytes | 87.5% | 58 | 1/31 | Passed |
| [8058d760](https://cellxgene.cziscience.com/e/8058d760-09e6-4bdd-86a1-36917ffca3ef.cxg/) | ocular_surface, snRNA-seq, collection-wide | KERA, MUC5AC, SPDEF, KRT24, LYVE1 | 5/5 | 5/0 | KERA · Corneal Stromal Keratocytes | 21.3% | 27 | 1/26 | Passed |
| [3c364ffe](https://cellxgene.cziscience.com/e/3c364ffe-d599-44d5-a77f-6c5fd7038cf6.cxg/) | optic_nerve, snRNA-seq, all cells | GFAP, ALDH1L1, COL1A1, SEMA3G, PLVAP, RNF220 | 6/6 | 6/0 | GFAP · Astrocyte | 80.5% | 83 | 1/25 | Passed |
| [f628a4aa](https://cellxgene.cziscience.com/e/f628a4aa-d935-46cb-872d-454a7d133acf.cxg/) | optic_nerve, snRNA-seq, astrocytes | GFAP, ALDH1L1, AFF3, DMGDH | 4/4 | 4/0 | GFAP · Astrocyte | 80.5% | 83 | 1/1 | Passed |
| [374edd6c](https://cellxgene.cziscience.com/e/374edd6c-e163-461d-a036-d0dbbca7e8db.cxg/) | optic_nerve, snRNA-seq, endothelial cells | SEMA3G, HEY1, PLVAP, CA4, PKHD1L1, POSTN | 6/6 | 6/0 | SEMA3G · Artery/Arteriole | 32.9% | 73 | 1/7 | Passed |
| [62527b1a](https://cellxgene.cziscience.com/e/62527b1a-826c-423d-b123-e495846979a9.cxg/) | optic_nerve, snRNA-seq, fibroblasts | DCN, SLC47A1, CLDN11, TRPM3, ABCA10 | 5/5 | 5/0 | DCN · Fibroblast | 49.4% | 83 | 1/1 | Passed |
| [cc47b200](https://cellxgene.cziscience.com/e/cc47b200-9c67-452f-990c-f84d3b33b990.cxg/) | optic_nerve, snRNA-seq, oligodendrocytes | LRRC7, RBFOX1, SVEP1, RNF220 | 4/4 | 4/0 | LRRC7 · OLIGO_LRRC7-hi | 57.2% | 78 | 1/5 | Passed |
| [be41a86a](https://cellxgene.cziscience.com/e/be41a86a-b606-4b1c-8055-32f334898775.cxg/) | retina, scRNA-seq, all cells | RHO, RLBP1, GFAP, HLA-DRA, PRKCA, SLC18A3, TBR1 | 7/7 | 7/0 | RHO · Rod | 89.8% | 20 | 1/22 | Passed |
| [459dc9de](https://cellxgene.cziscience.com/e/459dc9de-9ab8-4e4d-ac44-182595b1c18b.cxg/) | retina, scRNA-seq, bipolar cell subclass | PRKCA, SCG2, ODF2L, SORCS3, AGBL1, NELL2, TTR, FEZF1 | 8/8 | 8/0 | PRKCA · RB | 98.2% | 16 | 1/14 | Passed |
| [d6505c89](https://cellxgene.cziscience.com/e/d6505c89-c43d-4c28-8c4f-7351a5fd5528.cxg/) | retina, snRNA-seq, all cells | RHO, RLBP1, GFAP, HLA-DRA, PRKCA, SLC18A3, TBR1 | 7/7 | 7/0 | RHO · Rod | 93.0% | 103 | 1/123 | Passed |
| [8c0a3574](https://cellxgene.cziscience.com/e/8c0a3574-b0ad-4e4f-b5d3-d1a743b00d4a.cxg/) | retina, snRNA-seq, amacrine cell subset | GJD2, SLC17A8, TH, MEGF10, TENM3 | 5/5 | 5/0 | GJD2 · AII | 51.8% | 97 | 1/89 | Passed |
| [975fd2d3](https://cellxgene.cziscience.com/e/975fd2d3-1982-47a1-9ef7-8cde3345f219.cxg/) | retina, snRNA-seq, bipolar cell subset | PRKCA, SCG2, ODF2L, SORCS3, AGBL1, NELL2, TTR, FEZF1 | 8/8 | 8/0 | PRKCA · RB | 99.8% | 95 | 1/14 | Passed |
| [95ce06a0](https://cellxgene.cziscience.com/e/95ce06a0-7de9-4ab2-bcd1-a6625f55e7e3.cxg/) | retina, snRNA-seq, retinal ganglion cell subset | TBR1, TPBG, CHRNA2, BNC2, FABP4, OPN4 | 6/6 | 6/0 | TBR1 · MG_OFF | 21.3% | 101 | 1/24 | Passed |
| [e404d417](https://cellxgene.cziscience.com/e/e404d417-56e4-40a5-b3c6-69e9f92d8cbd.cxg/) | retina, snRNA-seq, retinal ganglion cell subset - excluding midget cells | CHRNA2, BNC2, FABP4, OPN4 | 4/4 | 4/0 | CHRNA2 · PG_ON | 58.8% | 46 | 2/22 | Passed |
| [547b47fa](https://cellxgene.cziscience.com/e/547b47fa-d4e4-439e-bace-5b3b0f45fa23.cxg/) | retina, snRNA-seq, retinal ganglion cell subset - refined clustering | TBR1, TPBG, CHRNA2, BNC2 | 4/4 | 4/0 | TBR1 · MG_OFF | 20.5% | 98 | 1/21 | Passed |
| [8560f809](https://cellxgene.cziscience.com/e/8560f809-5794-484e-9152-b63efa91d134.cxg/) | trabecular_meshwork_ciliary_body, scRNA-seq, collection-wide | FABP4, TMEFF2, CHI3L1, CCL21, CHRM3 | 5/5 | 5/0 | FABP4 · BeamA | 33.3% | 24 | 3/19 | Passed |
| [978a566a](https://cellxgene.cziscience.com/e/978a566a-dc27-478d-b306-26daba116c1f.cxg/) | trabecular_meshwork_ciliary_body, snRNA-seq, collection-wide | ANGPTL7, BMP5, TMEFF2, BEST2, OPTC, SMOC2 | 6/6 | 4/2 | ANGPTL7 · JCT | 49.5% | 40 | 1/18 | Passed |

[Detailed marker associations](marker_associations.tsv) · [Per-dataset metrics](per_dataset.tsv) · [Per-tissue metrics](per_tissue.tsv)

The detailed association table includes each publication, evidence description, full dataset and version UUIDs, expected label, group size, expression, tied-rank count, pooled pseudobulk expression and eligible-donor statistics. It also gives the highest observed cell type, selected by pseudobulk expression. Exact label matching ignores capitalization and whitespace and prioritizes author cell-type labels over matching major classes. Each fresh full-query timing includes server startup, raw-count extraction, UMAP, violin and dot plots, the selected marker’s UMAP, and the report. Each literature panel began with a full query. During this array the shared environment returned intermittent missing-module errors; filesystem cache and concurrent storage traffic were uncontrolled. The per-dataset table identifies retries that unpacked the same NumPy and pandas versions onto node-local disk after intermittent shared-environment import failures.
