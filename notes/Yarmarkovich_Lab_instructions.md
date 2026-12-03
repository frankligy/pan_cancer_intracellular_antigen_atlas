# Instructions of running ImmunoVerse for yarmarkovich lab members

## Before you start

This tutorial assumes you already have a bigpurple account, and have permission to access yarmarkovich lab drive, and have some basic understanding on how to run linux command and submit jobs through slurm scheduler. If you are not familiar with this, please carefully read through [yarmarkovich lab HPC tutorial](https://docs.google.com/document/d/14PZOJr-cr6z3JhHkEptWw5fPAztqVsmYXn3FvTKL4Zs/edit?usp=sharing).

This tutorial also assumes you have basic understanding of RNA-Seq data, immunopeptidome data, for instance, what is FASTQ file, what is read alignment step. Although following the steps should be straightford, I'd recommend you to use `chatGPT` for all any inquiry you may have as you go through this tutorial.

You should have some tumor RNA-Seq and some tumor immunopeptidome data at hand when you are reading this tutorial. 

There are optional preprocessing steps that might be necessary, please refer to [disambiguation](#appendix-ii-disambiguation) and infer_strandedness for more.

## Step 1: Organize your input data, codes, and outputs

I recommend you to have a folder structure like following:

```bash
/path/to/RNA_raw_data
    sample1_R1.fastq.gz
    sample1_R2.fastq.gz
    sample2_R1.fastq.gz
    sample2_R2.fastq.gz
/path/to/immunopeptidome_raw_data
    ./sample1
        sample1_rep1.raw
        sample1_rep2.raw
        sample1_rep3.raw
    ./sample2
        sample2_rep1.d
        sample2_rep2.d
        sample2_rep3.d
```

Besides the inputs, I also recommend you have the following folder, I will explain some of the files in a bit:

```bash
/path/to/codes
    template.json
    sub_all.sbatch
/path/to/result
    ./immunoverse_result
    samples.txt
```

The `template.json` and `sub_all.sbatch` are the keys for running the program, `json` file is an organized plain text file that specifity your input/output path, parameters for the program, this tutorial will primarily focus on how to modify this file. `sbatch` file contains the script to run the program and submit to the background.

I have created two template files, please copy them to your `codes` directory:

```bash
cp /gpfs/data/yarmarkovichlab/softwares/NeoVerse/template.json /path/to/codes
cp /gpfs/data/yarmarkovichlab/softwares/NeoVerse/sub_all.sbatch /path/to/codes
```

The `result` folder will be the place where the output will go into, within which there will be another subfolder called `immunoverse_result` which will contain more summarizied data, normally, all the results you care about should be in `immunoverse_result` folder. You don't have to manually create these two folders, but I want to illustrate in this way so you won't get too confused as you continue reading this tutorials. Another thing is to manually create a `samples.txt` file, it should be as following in this dummy case:

```bash
# samples.txt
sample1
sample2
```

## Step 2: Modify json file and run NeoVerse.sh

Simply put, this step involves running `NeoVerse.sh` script like this, these code block should be in your `sbatch` file, you just need to make them active and submit the job:

```bash
/gpfs/data/yarmarkovichlab/softwares/NeoVerse/NeoVerse.sh template.json
```

But you need to modify your `template.json` file to tell the program where your inputs are, where to generate your output, and how to run the program. Please locate to `shell_script` and `tunable_parameters` part, and change accordingly:

```json
    "intdir":"/path/to/RNA_raw_data",
    "rootdir":"/path/to/result",
    "sample":"sample1",
    "strand":"no",
    "mode":"normal_run",
    "modality":"rna"
```

One thing you may notice is here I set `sample` as `sample1`, that's because every single time you can only run one sample, so here you should submit one job for each sample, you should have 2 jobs running in parallel. 

For this step, please set `--cpus-per-task=3` and `--time=1-00:00:00` and `--mem=150Gb`.

After this step, You should have a few folders generated under your `result` folder correspoinding to the number of total samples.

## Step 3: Modify json file and run NeoVerse.py 

Again, simply put, this step involves running `NeoVerse.py` script like below:

```bash
module load samtools
module load htslib/1.3
module load singularity/3.9.8
export LD_LIBRARY_PATH=/gpfs/data/yarmarkovichlab/Frank/immunopeptidome_project/engine/SNV/snv_env/lib:$LD_LIBRARY_PATH
/gpfs/data/yarmarkovichlab/Frank/immunopeptidome_project/engine/SNV/snv_env/bin/python3.7 /gpfs/data/yarmarkovichlab/softwares/NeoVerse/NeoVerse.py --config template.json --running_mode non_interactive
```

And again you need to modify your `json` file, please locate to `python_script` and `tunable_parameters`:

```json
    "min_pep_len":8,
    "max_pep_len":15,
    "outdir":"/path/to/result/immunoverse_result",
    "rootdir":"/path/to/result",
    "sample_file":"/path/to/result/samples.txt",
    "library":"no",
    "home_dir":"/path/to/your/homedir",
    "db_fasta_dir":"db_fasta",
    "image_format":"pdf",
    "kallisto_rootdir":"na",
    "kallisto_sample":"na"
```

After this step, you should have a folder called `db_fasta` in your `immunoverse_result`, which contains sample-specific search space. Should you use these fasta files for your tesorai search, you shall combine all fasta file into a big one, as tesorai only accept one fasta file per search.

---
---
---

From here, we will talk about validating using immunopeptidomic data, You can choose workflow from below.

- [Using Tesorai](#step-41-generate-final-tabular-output-from-tesorai-result)
- [Using MaxQuant](#step-42-generate-final-tabular-output-from-maxquant)

## Step 4.1: Generate final tabular output from Tesorai result

Again, the actual code you need to run is as easy as:

```bash
/gpfs/data/yarmarkovichlab/Frank/immunopeptidome_project/engine/SNV/snv_env/bin/python3.7 /gpfs/data/yarmarkovichlab/softwares/NeoVerse/post_maxquant.py --config template.json
```

Hard part is to modify the `json` file, please locate `maxquant` and `tunable_parameter` section, it's going to be intimating at first glance, but most of the parameters can be left untouched. We will be using the tesorai `quantified_psm` file, you shall (1) remove the file extension (so tesorai will report file.zip or file.raw, please remove the file extension using excel or writing code) under the column `filename` (no underscore), (2) remove any row that is labelled as decoy (is_decoy column must be FALSE), (3) and rename this processed file as `other_alg.txt` and put as `/path/to/immunopeptidome_raw_data/sample_x/combined/txt/other_alg.txt` (new parental folders need to be made first), my program will particularly look for this path to pick up the result file.

```json
    # technology should be keyed on rna sample name
    "outdir":"/path/to/result/immunoverse_result",
    "db_fasta":"db_fasta",
    "immunopeptidome_dir":"/path/to/immunopeptidome_raw_data",
    "technology":{
        "rna_sample1":"orbitrap",
        "rna_sample2":"bruker"
    },
    "rna2immuno":{
        "rna_sample1":"immuno_sample1",
        "rna_sample2":"immuno_sample2"
    },
    "peptide_fdr":1, # if you aim to just run maxquant, then use whichever fdr you prefer, but normally we run rescore later so we need whole list
    "hla_class":1,
    "dia_dir":null,
    "tmt_info":null,

    "current_maxquant_run_mqpar":"na",


    "rederive_mzml_dir":"na",
    "rederive_vanilla_fdr":"na",
    "rederive_mode":"na",
    "rederive_train_cutoff":"na",
    "rederive_rescore_fdr":"na",
    "rederive_samples":"na",

    "mode":"other_alg",
    "hla_mapping":{
        "rna_type_sample1":"immuno_sample1",
        "rna_type_sample2":"immuno_sample2"
    },
    "overwrite_hla_dic":null, # see scenario 1 below
    "overwrite_hla_nested":false, # see scenario 2 below
    "overwrite_additional_hla":false, # you can set to true and then additional_hla will be used instead
    "additional_hla":[], # use format like this HLA-A01:01
    "cores":20,
    "inquiry_mode":"i",
    "added_genes":[],
    "use_genes_lfc":true, # if no matched rna sample, use false
    "use_bayesTS":true, # if no matched rna sample, use false
    "filter_non_binder":true,
    "intensity_as":"pert+scalar", # determine how the detailed_intensity column will be reported, first half (before +) controls whether to show intensity as percentile (pert), raw unitless intensity (raw) or show both of them (both), second half (after +) controls whether to only show intensity value (scalar) or show sample-intensity pair as a tuple (tuple).
    "other_alg_mapping":{
        "filename":"Raw file",
        "clean_sequence":"Sequence",
        "scan_id":"Scan number",
        "possible_protein_ids":"Proteins",
        "intensity":"Precursor intensity",
        "score":"Score",
        "qval":"PEP",
        "precursor_charge":"Charge",
        "precursor_mz":"m/z",
        "retention_time":"Retention time"
    }, # fixed for tesorai, no need to change
    "other_alg_impute":{
        "plot_logic":"mzml",
        "Mass analyzer":"Bruker_TIMS_TOF"
    }, # fixed for tesorai, no need to change
    "protein_delimiter":";"

```

In certain cases, the correspondance between your RNA and immunopeptidome is not exactly one-to-one or even more complexed. You may have noticed `overwrite_hla_dic` and `overwrite_hla_nested` parameters to allow you to specify HLA types for each immunopeptidome samples instead of reading from your RNA-Seq based pipeline. You should set `hla_mapping` to `null` as you don't need this mapping anymore.

* Scenario 1:

```json
# [] means no HLA annotaiton for that immunopeptidome sample
# optionally, you can create an text file with columns study, batch, sample, biology, HLA, if the HLA column is empty, make sure it is truly empty. immuno_sample will be in biology in this case.
"overwrite_hla_dic":{
    "immuno_sample1":["A*32:01","B*40:01","C*03:04"],
    "immuno_sample2":[]
}
```

* Scenario 2:

```json
# Sometimes, we group multiple samples in one study
"overwrite_hla_dic":{
    "immuno_sample1@actual_sample1":["A*32:01","B*40:01","C*03:04"],
    "immuno_sample1@actual_sample2":["A*31:01","A*32:01","B*14:01","B*27:05","C*02:02","C*08:02"],
    "immuno_sample2@actual_sample1":[]
},
"overwrite_hla_nested":true,
```

You may now go to [Visualization section](#step-5-visualization).

## Step 4.2: Generate final tabular output from MaxQuant

**Note: This section is more for myself, only if you know what you are doing, otherwise, use tesorai**

You need (1) configure maxquant, (2) run maxquant, (3) generate mzml file, (4) optionally run rescore to boost the identification, (5) run post_maxquant to get summary, let's talk about them one by one.

### Step 4.2.1: Configure MaxQuant

```bash
/gpfs/data/yarmarkovichlab/Frank/immunopeptidome_project/engine/SNV/snv_env/bin/python3.7 /gpfs/data/yarmarkovichlab/softwares/NeoVerse/configure_maxquant.py --config template.json 
```

And your json shall look like as below for configuring maxquant, you should have `mqpar.xml` within each immunopeptidome sample folder alongside the raw files.

```json
    "outdir":"/path/to/result/immunoverse_result",
    "db_fasta":"db_fasta",
    "immunopeptidome_dir":"/path/to/immunopeptidome_raw_data",
    "technology":{
        "rna_sample1":"orbitrap",
        "rna_sample2":"bruker"
    },
    "rna2immuno":{
        "rna_sample1":"immuno_sample1",
        "rna_sample2":"immuno_sample2"
    },
    "peptide_fdr":0.01,
    "hla_class":1,
    "dia_dir":null,
    "tmt_info":null,
```

### Step 4.2.2: Run MaxQuant
```bash
# 1-2 days, 20 cores
/gpfs/data/yarmarkovichlab/softwares/NeoVerse/run_maxquant.sh template.json
```

And your json shall look like as below for running maxquant, one mqpar.xml a time

```json
    "current_maxquant_run_mqpar":"/path/immunopeptidome_dir/immuno_sample1/mqpar.xml",
```

### Step 4.2.3: Generate mzml
Then you need to generate the mzml from the raw fils:

```bash
module load singularity/3.1
# if bruker, directly use set_up_rescue, if orbitrap, use set_up first and only do set_up_rescue to check and rescue
/gpfs/data/yarmarkovichlab/Frank/pan_cancer/antigen_portal/spectrum_env/bin/python3.8 /gpfs/data/yarmarkovichlab/softwares/NeoVerse/launch_portal.py --config template.json --running_mode set_up_rescue
```

And your json shall look like as below for generating mzml:

```json
    "raw_dir":"/path/to/immunopeptidome_raw_data",
    "mzml_dir":"/path/toimmunopeptidome_raw_data/mzml_dir",
    "technology_setup":"bruker", # just use bruker or orbitrap, no need for these detailed technology such as orbitrap_simple
    "bruker_format":"hdf", # if no bruker, then baiscally not used, you can set to na
    "cores":20,

    "cancer":"cancer_alias",
    "antigen_dir":"/path/to/result/immunoverse_result/antigen/fdr",
    "assets_dir":"/path/to/result/immunoverse_result/assets",

    "template_json":"/path/to/codes/template.json",
    "draw_diff":true,
    "draw_psm":true
```

### Step 4.2.4: Run Rescore
To optionally run rescore:

```bash
/gpfs/data/yarmarkovichlab/Frank/pan_cancer/rescore/ms2rescore_new_env/bin/python3.9 /gpfs/data/yarmarkovichlab/softwares/NeoVerse/rederive.py --config template.json
```

With json as:

```json
    "rederive_mzml_dir":"/path/toimmunopeptidome_raw_data/mzml_dir",
    "rederive_vanilla_fdr":0.05,
    "rederive_mode":"rescore", # first run rescore, then run rewrite, if don't run rescore, then run rewrite_vanilla
    "rederive_train_cutoff":0.05, # might need to increase if training fail
    "rederive_rescore_fdr":0.05,
    "rederive_samples":["rna_sample1","rna_sample2"],
```

### Step 4.2.5: Run post_maxquant
Finally, to run post_maxquant:

```bash
/gpfs/data/yarmarkovichlab/Frank/immunopeptidome_project/engine/SNV/snv_env/bin/python3.7 /gpfs/data/yarmarkovichlab/softwares/NeoVerse/post_maxquant.py --config template.json
```

And your json looks like this, refer to tesorai section for some detailed explanation:

```json
    "mode":"fdr",
    "hla_mapping":{
        "rna_type_sample1":"immuno_sample1",
        "rna_type_sample2":"immuno_sample2"
    },
    "overwrite_hla_dic":null, # see scenario 1 above in tesorai section 
    "overwrite_hla_nested":false, # see scenario 2 above in tesorai section
    "overwrite_additional_hla":false, # you can set to true and then additional_hla will be used instead
    "additional_hla":[], # use format like this HLA-A01:01
    "cores":20,
    "inquiry_mode":"i",
    "added_genes":[],
    "use_genes_lfc":true, # if no matched rna sample, use false
    "use_bayesTS":true, # if no matched rna sample, use false
    "filter_non_binder":true,
    "intensity_as":"pert+scalar", # determine how the detailed_intensity column will be reported, first half (before +) controls whether to show intensity as percentile (pert), raw unitless intensity (raw) or show both of them (both), second half (after +) controls whether to only show intensity value (scalar) or show sample-intensity pair as a tuple (tuple).
    "other_alg_mapping":{
        "filename":"Raw file",
        "clean_sequence":"Sequence",
        "scan_id":"Scan number",
        "possible_protein_ids":"Proteins",
        "intensity":"Precursor intensity",
        "score":"Score",
        "qval":"PEP",
        "charge":"Charge",
        "precursor_mz":"m/z",
        "retention_time":"Retention time"
    }, # not used for maxquant, so just keep it as is
    "other_alg_impute":{
        "plot_logic":"mzml",
        "Mass analyzer":"Bruker_TIMS_TOF"
    }, # not used for maxquant, so just keep it as is
    "protein_delimiter":";"
```


## Step 5: Visualization

Again, the actual code you need to run is as easy as:

```bash
/gpfs/data/yarmarkovichlab/Frank/pan_cancer/antigen_portal/spectrum_env/bin/python3.8 /gpfs/data/yarmarkovichlab/softwares/NeoVerse/launch_portal.py --config template.json --running_mode generate_figures
```

Make sure you requested mzml from tesorai, and put them into `/path/to/tesorai_mzml` (or if using maxquant, the `mzml_dir`), folder structure should match immunopeptidome raw data folder, file extension should be `mzML`, then modify the json file as follow.

```json
    "raw_dir":"/path/to/immunopeptidome_raw_data",
    "mzml_dir":"/path/to/tesorai_mzml",
    "technology_setup":"bruker",
    "bruker_format":"na", # only used when generating mzml from bruker .d, not for plotting
    "cores":20,

    "cancer":"cancer_alias",
    "antigen_dir":"/path/to/result/immunoverse_result/antigen/other_alg", # or antigen/fdr, change accordingly
    "assets_dir":"/path/to/result/immunoverse_result/assets",

    "template_json":"/path/to/codes/template.json", # put the path of this very json file you are editing right now
    "draw_diff":true, 
    "draw_psm":true

```

And remember, you have to modify the `python_interact/nuorf` part down the bottom, you can leave others unchanged, but the `raw2bio`.

```json
    "nuorf":{
        "obj":"na",

        "immuno_dir":"na",
        "col":"na",

        "raw2bio":{
            "each_raw_file1(no_file_extension)":"immuno_sample1",
            "each_d_file2(no_file_extension)":"immuno_sample2"
        }, # or path to the metadata file that were explained in Scenerio 1 of Step 4.1

        "final_path":"na"

    }
```

You can make sure all figures are generated by running below, it should output `done` and exit, if not, let it rescue these ones:

```bash
/gpfs/data/yarmarkovichlab/Frank/pan_cancer/antigen_portal/spectrum_env/bin/python3.8 /gpfs/data/yarmarkovichlab/softwares/NeoVerse/launch_portal.py --config template.json --running_mode generate_figures_rescue
```

Lastly, you may overwrite `all_peps` and `png` in the `launch_portal.py` code temporarily, but also revert changes once you are done.

Now, you can launch the portal, **please contact Aman to get instructions on how to privately host your data on ImmunoVerse**, for the latter, you shall have three things at hand: `(1) assets folder`, `(2) final_enhanced.txt`, `(3) metadata.txt`.

```bash
/gpfs/data/yarmarkovichlab/Frank/pan_cancer/antigen_portal/spectrum_env/bin/python3.8 /gpfs/data/yarmarkovichlab/softwares/NeoVerse/launch_portal.py --config template.json --running_mode launch_portal
```


## Appendix I: How to interpret the source aberration name?

- Self gene

```bash
# ENSG|ENST|gene_symbol|TPM in this sample
ENSG00000138182|ENST00000371728|KIF20B|tpm:29.147336
```

- Splicing, TE chimeric transcript, self translated TE, circular RNA

```bash
# splicing junction (format 1): Junction coordinate (hs1 reference)|strand|Supporting RNA read count|phase|splicing site 1/2 gene symbols|nth discontinous peptide fragment from this junction
chr9:33946622-33951162|-|14|0|None,UBAP2|1

# splicing junction (format 2): Junction coordinate (hs1 reference)|strand|Supporting RNA read count|This junction is in a documented isoform ENST ID|splicing site 1/2 gene symbols
chr1:9774594-9775848|+|12|ENST00000377083|KIF1B,KIF1B

# TE chimeric transcript: Junction coordinate (hs1 reference)|strand|Supporting RNA read count|phase|TE element contributing to exonization (TE gene ID, TE transcript ID, TE family ID, TE class ID, server as splicing donor or acceptor, strand, coordinates)|splicing site 1/2 gene symbols|nth discontinous peptide
chr12:96898675-96908677|+|7|1|TE_info:L1ME2,L1ME2_dup1895,L1,LINE,donor,-,96897569,96898675|None,NEDD1|29

# self trasnlated TE: TE transcript ID|tumor read count in this sample|coordiante (hg38) and strand|median tumor read count in tumor cohort|mean normal read count in gtex|fold change|# samples having this TE in tumor cohort|nth discontinous peptide fragment from this TE|phase|sense or anti-sense translation for TE
HERVH-int_dup2802|349.44|chr7:26026526-26029368:-|3.75|0.04|7781.16|4|71|3|sense

# circular rna: Junction coordinate (hg38)|strand|phase|rna_count|nth discontinous peptide|circRNA
chr11:65499306-65500372|+|0|1|seq:2|circRNA
```

To explain `phase` in the context of splicing and circular RNA, `,` means junction, it should be consistent with [Ensembl exon start phase](https://www.biostars.org/p/63864/) and GTF phase:

```bash
# phase 0
* * * * * *, * * * * * *
----- -----  ----- -----
# phase 1
* * * * * *, * * * * * *
        ------
# phase 2
* * * * * *, * * * * * *
          ------
```

To explain `phase` in self translated TE:

```bash
# phase 1, starting from first nt
* * * * * *
-----
# phase 2, starting from second nt
* * * * * *
  -----
# phase 3, starting from third nt
* * * * * *
    -----
```

- nuORF

```bash
# we adopted nuORF database convention, hg19 coordinate and the ENST transcript which carries this cryptic ORF
ENST00000534336.1_1_11:65268195-65268336:+|nuORF
```

- variant 

```bash
# ENSG ID|ENST ID|gene symbol|TPM expresion|mutation|type of mutation|likely RNA edit event or not|variant allele frequency or clonalities
ENSG00000206503|ENST00000376809|HLA-A|tpm:294.778174|L10V|missense_variant|possible_rna_edit_False|0.987297554779295
```


## Appendix II: Disambiguation

In the case of PDX RNA-Seq data, it is important to get rid of the mouse reads. We provide disambiguation function, due to the heavy resource this function needs, practically please just follow my instructions. Imagine you have 16 samples:

```bash
sample1_R1.fastq.gz
sample1_R2.fastq.gz
...
...
sample16_R1.fastq.gz
sample16_R2.fastq.gz
```

You create a sample file (`samples.txt`) with all sample names:

```
sample1
sample2
...
sample16
```

And then split into multiple files in which each only contain 4 samples, you will get a bunch of xaa, xab, etc in the folder:

```bash
split -l samples.txt
```

Now everything single time, use `template.json` and `sub_all.sbatch` to submit 4 samples to run. For `template.json`, locate `preprocess`:

```json
    "tunable_parameters":{
        "mode":"disambiguate",
        "PDX_DIR":"/path/to/your/rna",
        "TMP_DIR":"/gpfs/scratch/kid",
        "sample_file":"/path/to/xaa",
        "cores":4,
        "strand_sample_include_dir":"na"
    },
```

Then `sub_all.sbatch`, make sure 150GB and 4 cores with 2 days. Then repeatedly submit xab, xac, xad, etc.










