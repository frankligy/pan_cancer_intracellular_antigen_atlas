# Instructions on released raw MS results

We released the [raw MS results (directly from searching algorithms)](https://genome.med.nyu.edu/public/yarmarkovichlab/ImmunoVerse/raw_MS_result/) to the community to enable reanalysis. Since diverse analytical procedures are often employed, including but not limited to FDR stringency, FDR calculation methods, etc, and their performances are often situation-dependent, we believe releasing the raw results would be the most proper and trasparent way to advance the field. **Note: You may hit "page not found" or something similar when clicking the link, NYU Langone has a limited number of calls external users can make in a period of time, when that limit hits, it needs 15 mins to reset, so please check back in a bit.**

Specially, since we employed three procedures, namely `maxquant`, `MS2rescore` and `tesorai`, we explained the directory structure as below.

## Tesorai
Each cancer has one single tsv file. Most of the columns are self-explainable, `qval` is the FDR corrected q-value used to control FDR stringency.

## MaxQuant
We ran MaxQuant by batches for parallelization which are more scalable. All the batches information are available in our `Table S3`. Each batch has one dedicated subfolder, two main tables, namely `msms.txt`, `msmsScans.txt` and `evidence.txt` are included for each run. We refer readers to the [offical website](https://cox-labs.github.io/coxdocs/output_tables.html) on each column in the table. This also constitute the comprehensive spectral libraries to search immunopeptidome DIA data.

## MS2Rescore
We ran MS2Rescore on top of each MaxQuant batch, `ms2rescore.mokapot.psms.txt` file was included in each rescore run. `mokapot q-value` was used for FDR estimation as confirmed by the author (https://github.com/CompOmics/ms2rescore/discussions/196).

## Consolidated Table
We also provided consolidated table meaning how we consolidated three sets of results for all MS/MS scans. Each cancer has one table, the most important columns are as below:

1. `Identified`: `+` is the identified hit
2. `Reverse`: `+` is reversed decoy, can filter out
3. `Precursor intensity`: This is the raw intensity/abundance we use throughout the paper
4. `Proteins`: This is the full source annotations
5. `final_identity`: class of molecular aberrations

