# GenErode execution on Arrhenius (NAISS)

On Arrhenius, Apptainer, tmux and screen are pre-installed 
and do not have to be loaded with module load.

1) After cloning the repository, change permissions for the 
Snakefile (located in `workflow/` since GenErode version 0.7.0):

```
chmod 755 workflow/Snakefile
```

2) Install Miniconda in your home directory if you haven't 
done so yet. 

Create the GenErode conda environment, or update an earlier 
version. Note that since GenErode version 0.7.1, this 
environment only contains Snakemake and the slurm plugin, 
so it is much smaller than the conda environment from 
earlier pipeline versions.

```
conda env create -f environment.yml -n generode
```

> Conda environments and packages take a lot of storage space 
> in your home directory. You can specify a storage location 
> for the GenErode conda environment when creating it using 
> the command
> `conda env create -f environment.yml --prefix /nobackup/proj/disk/.../conda-envs/generode` 
> instead of the command above. In that case, you need to 
> provide the full path to the conda environment when activating 
> it (see below). 

> A `pixi.toml` file is provided in the repository so that pixi 
> can be used as an alternative to conda. With pixi, Snakemake 
> and the slurm plugin are installed the first time you run 
> GenErode with `pixi run snakemake ...` (e.g. 
> `pixi run snakemake --profile profiles/arrhenius -n`), and 
> no environment has to be activated. 

3) Choose one of the slurm profiles for Arrhenius and adjust it 
according to your compute resource needs. The following profiles 
are available as starting points:

- `profiles/arrhenius/config.yaml`: general template for 
Arrhenius. 
- `profiles/arrhenius_large/config.yaml`: more threads (and 
thereby more memory) per job and longer run times than 
`profiles/arrhenius`, e.g. for larger datasets (larger 
genomes, more samples or higher sequencing depth). 
- `profiles/arrhenius_small/config.yaml`: fewer threads (and 
thereby less memory) per job and shorter run times than 
`profiles/arrhenius`, e.g. for smaller datasets. 
- `profiles/arrhenius_test/config.yaml`: for the small test 
dataset (see below). 

The slurm profile configuration files specify Snakemake and 
apptainer parameters that are used to run the pipeline, as 
well as compute resources for each job to be run on Arrhenius. 
When you start the pipeline on the command line with e.g. 
`--profile profiles/arrhenius` (as described below), it 
expects the file `config.yaml` in the folder 
`profiles/arrhenius`. 

The instructions below use `profiles/arrhenius` as an example. 
If you use one of the other profiles, replace `arrhenius` with 
the name of the profile directory (e.g. `arrhenius_large`). 

The following parameters need to be updated in 
`profiles/arrhenius/config.yaml` before the first run: 

- Add your slurm compute project ID to `slurm_account`. 
On Arrhenius, the account name must end with `-cpu` 
(e.g. `naissXXXX-X-XX-cpu`). 
- Specify a directory in your storage project in which to 
store container `*.simg` image files using the parameter 
`apptainer-prefix`. 
- Mount your project directory and the local scratch to 
the containers using the parameter `apptainer-args` (e.g. 
`"-B /scratch/local -B /nobackup/proj/disk/..."`), so that 
the tools run inside the containers can access input and 
output files. 

> Note that `/tmp`, `/var/tmp` and `/dev/shm` are limited 
> in size on Arrhenius, so `scratch/local` has to be used. 

Compute resources are defined as follows in 
`profiles/arrhenius/config.yaml`: 

- All jobs use `default-resources`, unless more threads 
(corresponding to cpus-per-task) are specified per job 
under `set-threads`, or longer run times or more memory 
are specified under `set-resources`. 
- Memory is calculated automatically from the number of 
threads, with 2700 MB per thread (the amount of memory per 
core on Arrhenius). If a job fails due to too little memory, 
increase its number of threads under `set-threads`. A few 
jobs (e.g. `rmdup_modern_bams`) have their memory set 
explicitly with `mem_mb` under `set-resources` instead. 
- Compute resources under `set-threads` and `set-resources` 
are specified per rule name. Several rules have been merged 
or renamed in GenErode version 0.7.1. Resources for rule 
names that do not exist in the pipeline are not applied, so 
profiles created for earlier GenErode versions have to be 
updated according to the provided templates. 
- If a job fails due to too little run time, increase its 
`runtime` (in minutes) under `set-resources`. The maximum 
run time on the Arrhenius `cpu` partition is 4320 minutes 
(3 days). 
- Do not set `nodes` (`-N`) unless you need a full node. 
- Temporary files are written to `/scratch/local` (`tmpdir`). 

> Note that Java tools like `Picard` can be optimized by providing a 
> small number of threads and a large amount of memory, but this will 
> bill the number of CPU hours corresponding to the requested amount 
> of memory.

> To run GenErode on the small test dataset (in `.test/data`), 
> use the profile `profiles/arrhenius_test` instead, which uses 
> shorter run times. The same parameters need to be updated in 
> `profiles/arrhenius_test/config.yaml` as described above. 

4) Configure the pipeline run by preparing the metadata files 
and editing `config/config.yaml`, as described on the 
[GenErode wiki](https://github.com/NBISweden/GenErode/wiki/2.-Requirements-&-pipeline-configuration#configure-the-pipeline). 

> Since storage allocations on Arrhenius are limited, one 
> way to optimize storage size is to run GenErode first only 
> including the BAM processing step. After inspecting the 
> processed BAM files, intermediate files can be backed up 
> elsewhere or deleted, and GenErode can be started a second 
> time using the processed BAM files as input for variant calling 
> and downstream analyses. 

5) Once the setup is complete, start GenErode the following:

- Open a tmux session (alternatively, you can use screen)

- Activate the GenErode conda environment:

```
conda activate generode
```

- Start the dry run:

```
snakemake --profile profiles/arrhenius -n &> YYMMDD_dry.out
```

> If you notice that jobs would be run that were already 
> complete and should not be re-run, try to add the flag 
> `--rerun-triggers mtime`.

- Start the main run:

```
snakemake --profile profiles/arrhenius &> YYMMDD_main.out
```

> Useful flags for running the pipeline: `--ri` to re-run 
> incomplete jobs and `-k` to keep going in case a job fails. 

6) Since GenErode version 0.7.1, the pipeline report is not 
created automatically at the end of a pipeline run. After the 
pipeline run has finished successfully, create the report 
(`GenErode_pipeline_report.html` in the pipeline directory) 
with:

```
snakemake --report GenErode_pipeline_report.html --profile profiles/arrhenius_test --cores 1
```
