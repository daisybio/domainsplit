# daisybio/domainsplit: Usage

## Running the pipeline

This pipeline takes no sample sheet. All inputs are public database URLs configured via `params.url_*` in `nextflow.config`. Override them on the command line or with a params file.

Typical run:

```bash
nextflow run daisybio/domainsplit --outdir ./results -profile docker
```

The pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
```

### Overriding source URLs

Pass URL overrides directly or via a params file:

```bash
nextflow run daisybio/domainsplit --outdir ./results -profile docker -params-file params.yaml
```

Example `params.yaml`:

```yaml
outdir: "./results"
url_3did: "https://3did.irbbarcelona.org/download/2022_01/3did.sql.gz"
instance_tier: "human_reviewed"
cache_dir: "/nfs/scratch/domainsplit_cache"
```

### Choosing the protein universe: `--instance_tier`

`instance_tier` is the only protein-universe knob you have to set. Everything else
follows from it — which UniProt flat files are downloaded (`uniprot_dat_urls`),
which taxa survive parsing (`swissprot_taxon_ids`) and which strata ppi-splitting
may sample instances from.

| `--instance_tier`               | universe                         | entries | UniProt download |
| ------------------------------- | -------------------------------- | ------- | ---------------- |
| `human_reviewed` (default)      | human Swiss-Prot                 | ~20 k   | 114 MB           |
| `all_species_reviewed`          | + non-human Swiss-Prot           | ~573 k  | 667 MB           |
| `human_any_review_status`       | + human TrEMBL                   | ~200 k  | 114 MB + 231 MB  |
| `all_species_any_review_status` | + all TrEMBL — **unimplemented** | ~250 M  | 110 GB           |

The four are alternatives, not a ladder: exactly one applies per run.
`all_species_any_review_status` fails before any task is submitted — it needs the
full TrEMBL flat file, which `FETCH_DOMAIN_META` parses into an in-memory dict
(see [issue #4](https://github.com/daisybio/domainsplit/issues/4)).

A family with no eligible instance keeps none, and every DDI touching it is
dropped by `PRUNE_UNREPRESENTED_DDIS`. Widening the universe is how you stop
discarding those — `reports/ddi_tier_breakdown.tsv` counts the surviving DDIs per
stratum, and every DDI above `human_reviewed` there is one a narrower universe
would have pruned.

Two things to know before comparing runs:

- Strata fill in the order `human_reviewed → other_reviewed → human_unreviewed →
other_unreviewed`. **Reviewed outranks human**: a family with no human
  Swiss-Prot member takes a curated non-human sequence before an auto-annotated
  human one.
- Lower strata fill **freely**, not as a top-up. A family with 3 human Swiss-Prot
  regions under `all_species_reviewed` keeps those 3 and fills the rest of its
  pool from non-human reviewed proteins. So widening the universe changes the
  instance pool of families that were never dropped, and only `human_reviewed`
  reproduces a previous run's numbers.

Narrowing an `all_species_*` tier to a taxon list (a human+mouse run, say, via
`swissprot_taxon_ids: "9606,10090"`) is **not supported yet** and is rejected at
startup: ppi-splitting's `FETCH_DOMAIN_META` derives its taxon filter from the
tier names alone, so it would sample instances from every species and
`INGEST_INSTANCES` would abort on them.

The retired values are `human_only` (now `human_reviewed`) and `any` (now
`all_species_reviewed` — **not** `all_species_any_review_status`, which adds
TrEMBL). Both are rejected with that mapping rather than silently aliased.

### STRING enrichment

With `url_string` unset (the default), `FETCH_STRING_LINKS` derives the taxon list
from the STRING ids of the proteins in the database and downloads STRING's
per-organism links file for each, so every species the universe admits is
enriched. `reports/string_taxa_report.tsv` records, per taxon, how many proteins
it contributed, whether STRING had a file for it, and how many edges survived.
Taxa STRING does not cover are reported, not fatal.

Set `url_string` to pin one explicit links file and skip the fetch entirely.

TrEMBL proteins receive no interactions and no links file changes that: UniProt
does not cross-reference STRING for unreviewed entries. Both parsers count and
report those proteins rather than leaving the gap to be re-investigated.

### Caching downloads

`cache_dir` is one directory for the downloads the pipeline caches: the
per-organism STRING files under `string/`, AlphaFold DB models under
`afdb-v<version>/` and InterPro metadata under `interpro-<release>/`. It does not
cover Pfam: ppi-splitting no longer caches its Pfam downloads, so pass
`--pfam_regions` and `--pfam_clans` as local files to skip them. It **must be an
absolute path on a filesystem every compute node shares**; node-local scratch
gives each task its own cold cache. It is a convenience only: a cold run produces
identical output.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull daisybio/domainsplit
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [daisybio/domainsplit releases page](https://github.com/daisybio/domainsplit/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow ` 24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
